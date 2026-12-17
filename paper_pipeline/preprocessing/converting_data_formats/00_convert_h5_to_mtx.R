# ============================================================================
# Step 00: Convert GEO-deposited 10x Multiome .h5 to MTX triplet
# ============================================================================
# GEO uploaders sometimes deposit the cellranger-arc `filtered_feature_bc_matrix.h5`
# instead of the raw MTX/features/barcodes files. Step_031 (01_quality_control.R)
# expects INPUT_MTX / INPUT_FEATURES / INPUT_BARCODES as an MTX triplet, so this
# script splits the h5's "Gene Expression" + "Peaks" matrices back out and writes
# them in that exact shape. Step_031 itself is NOT modified.
#
# The ATAC fragments file (atac_fragments.tsv.gz) needs NO conversion - point
# INPUT_FRAGMENTS at it directly. This script also checks/fixes a common GEO
# upload issue: a doubly-gzipped tabix index (*.tbi.gz instead of *.tbi).
#
# TWO MODES:
#   1) Single dataset (original usage, unchanged):
#        Rscript 00_convert_geo_h5_to_mtx.R \
#            --h5 GSM7134771_MSC_filtered_feature_bc_matrix.h5 \
#            --fragments GSM7134772_MSC_atac_fragments.tsv.gz \
#            --fragments-index GSM7134772_MSC_atac_fragments.tsv.gz.tbi.gz \
#            --outdir /path/to/MSC/mtx_input
#
#   2) Manifest (batch/SLURM-array), paths differ per dataset so they're
#      looked up by row instead of guessed from a pattern:
#        Rscript 00_convert_h5_to_mtx.R --manifest manifest.csv          # all rows, sequential
#        Rscript 00_convert_h5_to_mtx.R --manifest manifest.csv --row 3  # just row 3 (1-indexed)
#
#      manifest.csv columns (header required):
#        sample_name,h5,fragments,fragments_index,outdir
#      fragments and fragments_index may be left blank if not applicable.
#
# Then in each dataset's config.R, point:
#   INPUT_MTX       <- "<outdir>/matrix.mtx.gz"
#   INPUT_FEATURES  <- "<outdir>/features.tsv.gz"
#   INPUT_BARCODES  <- "<outdir>/barcodes.tsv.gz"
#   INPUT_FRAGMENTS <- "<outdir>/<original fragments filename>"
# ============================================================================

suppressPackageStartupMessages({
  library(optparse)
  library(Seurat)
  library(Matrix)
})

# ----------------------------------------------------------------------------
# CLI
# ----------------------------------------------------------------------------
# Options of the single-dataset and manifest modes
option_list <- list(
  make_option("--h5", type = "character", default = NULL,
              help = "Path to filtered_feature_bc_matrix.h5 (single-dataset mode)"),
  make_option("--fragments", type = "character", default = NULL,
              help = "Path to atac_fragments.tsv.gz (single-dataset mode, optional)"),
  make_option("--fragments-index", type = "character", default = NULL, dest = "fragments_index",
              help = "Path to the fragments tabix index, .tbi or .tbi.gz (single-dataset mode, optional)"),
  make_option("--outdir", type = "character", default = NULL,
              help = "Output directory for the MTX triplet (single-dataset mode)"),
  make_option("--manifest", type = "character", default = NULL,
              help = "CSV with columns: sample_name,h5,fragments,fragments_index,outdir"),
  make_option("--row", type = "integer", default = NULL,
              help = "1-indexed row of --manifest to process (omit to process all rows)")
)
# Read the options
opt <- parse_args(OptionParser(option_list = option_list))

# Exactly one mode; single-dataset mode also needs --outdir
single_mode_given <- !is.null(opt$h5)
manifest_mode_given <- !is.null(opt$manifest)

if (single_mode_given == manifest_mode_given) {
  stop("Provide exactly one of: --h5 (single-dataset mode) OR --manifest (batch mode).")
}
if (single_mode_given && is.null(opt$outdir)) {
  stop("--outdir is required in single-dataset mode.")
}

# ----------------------------------------------------------------------------
# CORE CONVERSION (one dataset in, MTX triplet out)
# ----------------------------------------------------------------------------
# Convert one h5 to an MTX triplet and stage its fragments and index in outdir
convert_one_dataset <- function(sample_name, h5, fragments = NA, fragments_index = NA, outdir) {

  # Create the output folder and print the sample
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

  cat("\n")
  cat("=", rep("=", 70), "\n", sep = "")
  cat(sprintf("Converting: %s\n", sample_name))
  cat("=", rep("=", 70), "\n\n", sep = "")

  # -- VALIDATE INPUT PATHS UP FRONT -------------------------------------------
  # Fail fast with the exact path that's wrong, instead of a bare "cannot open
  # the connection" partway through (which gives no clue which file it was or
  # why - relative-path-vs-cwd issues are the usual cause on SLURM, since the
  # job runs from wherever it was submitted from, not the script's directory).
  if (!file.exists(h5)) {
    stop(sprintf("[%s] --h5 path does not exist: %s", sample_name, h5))
  }
  if (!is.na(fragments) && nzchar(fragments) && !file.exists(fragments)) {
    stop(sprintf("[%s] fragments path does not exist: %s", sample_name, fragments))
  }
  if (!is.na(fragments_index) && nzchar(fragments_index) && !file.exists(fragments_index)) {
    stop(sprintf("[%s] fragments_index path does not exist: %s", sample_name, fragments_index))
  }

  # -- LOAD H5 ----------------------------------------------------------------
  cat(sprintf("Reading h5: %s\n", h5))

  # use.names = TRUE -> gene rows keyed by symbol (matches ReadMtx()'s default
  # feature.column = 2 behavior in Step_031, so downstream naming is consistent).
  # ATAC peak rows are keyed by "chr:start-end" either way, which is what
  # Signac's CreateChromatinAssay(sep = c(":", "-")) expects.
  h5_data <- Read10X_h5(h5, use.names = TRUE)

  # Stop unless the h5 holds separate matrices per feature type
  if (!is.list(h5_data)) {
    stop(sprintf(
      "[%s] h5 file only contains a single matrix (no feature-type split found). ",
      sample_name),
      "This does not look like a joint cellranger-arc multiome h5 - check the file.")
  }

  # Feature types in the h5
  feature_types <- names(h5_data)
  cat(sprintf("Feature types found in h5: %s\n", paste(feature_types, collapse = ", ")))

  # Stop unless there is exactly one Gene Expression and one Peaks matrix
  rna_key <- feature_types[grepl("^Gene Expression$", feature_types, ignore.case = TRUE)]
  atac_key <- feature_types[grepl("^Peaks$", feature_types, ignore.case = TRUE)]

  if (length(rna_key) != 1 || length(atac_key) != 1) {
    stop(sprintf(
      "[%s] Expected exactly one 'Gene Expression' and one 'Peaks' matrix in the h5, found: %s",
      sample_name, paste(feature_types, collapse = ", ")))
  }

  # RNA and ATAC counts
  rna_counts <- h5_data[[rna_key]]
  atac_counts <- h5_data[[atac_key]]

  cat(sprintf("  Gene Expression: %d genes x %d cells\n", nrow(rna_counts), ncol(rna_counts)))
  cat(sprintf("  Peaks:           %d peaks x %d cells\n", nrow(atac_counts), ncol(atac_counts)))

  # -- VALIDATE SHARED BARCODES ------------------------------------------------
  if (!identical(colnames(rna_counts), colnames(atac_counts))) {
    stop(sprintf(
      "[%s] Gene Expression and Peaks matrices have different/misordered barcodes - ",
      sample_name),
      "this should not happen for a joint cellranger-arc h5. Inspect the file directly.")
  }
  cat(sprintf("  Shared barcodes confirmed: %d cells\n", ncol(rna_counts)))

  # -- BUILD COMBINED MATRIX + FEATURES TABLE ----------------------------------
  cat("\nAssembling combined matrix + features table...\n")

  # Genes then peaks in one matrix
  combined_counts <- rbind(rna_counts, atac_counts)

  # Features table: ID, name and feature type of each row
  features_df <- data.frame(
    id   = rownames(combined_counts),
    name = rownames(combined_counts),
    type = c(rep("Gene Expression", nrow(rna_counts)),
             rep("Peaks", nrow(atac_counts))),
    stringsAsFactors = FALSE
  )

  cat(sprintf("Combined matrix: %d features x %d cells (%d RNA + %d ATAC)\n",
              nrow(combined_counts), ncol(combined_counts), nrow(rna_counts), nrow(atac_counts)))

  # -- WRITE MTX TRIPLET (gzipped - Seurat::ReadMtx() reads .gz natively) -----
  cat("\nWriting MTX triplet...\n")

  # Output paths
  barcodes_path <- file.path(outdir, "barcodes.tsv.gz")
  features_path <- file.path(outdir, "features.tsv.gz")
  matrix_path   <- file.path(outdir, "matrix.mtx.gz")

  # Write the barcodes and the features table
  write.table(colnames(combined_counts), gzfile(barcodes_path),
              sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)
  cat(sprintf("  Saved: %s\n", barcodes_path))

  write.table(features_df, gzfile(features_path),
              sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)
  cat(sprintf("  Saved: %s\n", features_path))

  # writeMM() can't write directly to a gzfile connection reliably across
  # platforms, so write uncompressed then gzip.
  mtx_tmp <- sub("\\.gz$", "", matrix_path)
  writeMM(as(combined_counts, "CsparseMatrix"), mtx_tmp)
  if (file.exists(matrix_path)) file.remove(matrix_path)
  system2("gzip", args = c("-f", shQuote(mtx_tmp)))
  cat(sprintf("  Saved: %s\n", matrix_path))

  # -- FRAGMENTS: NO CONVERSION NEEDED -----------------------------------------
  # Link the fragments file into outdir and copy its index as <fragments>.tbi
  if (!is.na(fragments) && nzchar(fragments)) {
    cat("\nStaging fragments file (no format conversion required)...\n")

    frag_dest <- file.path(outdir, basename(fragments))
    if (!file.exists(frag_dest)) {
      file.symlink(normalizePath(fragments), frag_dest)
    }
    cat(sprintf("  Fragments: %s\n", frag_dest))

    if (!is.na(fragments_index) && nzchar(fragments_index)) {
      idx_src <- fragments_index
      # NOTE: tabix .tbi files are internally BGZF-compressed by design, so a
      # VALID .tbi legitimately starts with gzip magic bytes (0x1f 0x8b) -
      # that is not a signal it needs decompressing. GEO's "*.tbi.gz" naming
      # is almost always just a misleading extra .gz suffix on an already-
      # correct .tbi, not real double compression. Never run gunzip on this -
      # doing so strips the BGZF framing htslib/Rsamtools require and produces
      # a file that LOOKS present but is no longer a valid tabix index.
      # Just copy/rename it, dropping a trailing .gz from the filename if present.
      idx_dest <- file.path(outdir, paste0(basename(fragments), ".tbi"))
      if (normalizePath(idx_src, mustWork = FALSE) == normalizePath(idx_dest, mustWork = FALSE)) {
        cat(sprintf("  Index already staged in place: %s\n", idx_dest))
      } else {
        file.copy(idx_src, idx_dest, overwrite = TRUE)
        cat(sprintf("  Index staged (copied as-is, not decompressed): %s\n", idx_dest))
      }
    } else {
      cat("  No fragments_index given - Signac will try to build one with `tabix`\n",
          "  on first use (must be on PATH), which is slower. Recommended: supply one.\n")
    }
  } else {
    cat("\nNo fragments file given for this dataset - remember to point\n",
        "INPUT_FRAGMENTS directly at the original atac_fragments.tsv.gz if needed.\n")
  }

  # Print the config.R lines that point at the outputs
  cat(sprintf("\n[%s] DONE\n", sample_name))
  cat("Set in this dataset's config.R:\n")
  cat(sprintf('  INPUT_MTX       <- "%s"\n', matrix_path))
  cat(sprintf('  INPUT_FEATURES  <- "%s"\n', features_path))
  cat(sprintf('  INPUT_BARCODES  <- "%s"\n', barcodes_path))
  if (!is.na(fragments) && nzchar(fragments)) {
    cat(sprintf('  INPUT_FRAGMENTS <- "%s"\n', file.path(outdir, basename(fragments))))
  }

  invisible(TRUE)
}

# ----------------------------------------------------------------------------
# DISPATCH
# ----------------------------------------------------------------------------
cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("STEP 000: Convert GEO h5 -> MTX triplet\n")
cat("=", rep("=", 70), "\n\n", sep = "")

# Single-dataset mode: one conversion with the sample named after outdir
if (single_mode_given) {

  convert_one_dataset(
    sample_name     = basename(opt$outdir),
    h5              = opt$h5,
    fragments       = ifelse(is.null(opt$fragments), NA, opt$fragments),
    fragments_index = ifelse(is.null(opt$fragments_index), NA, opt$fragments_index),
    outdir          = opt$outdir
  )

} else {

  # Manifest mode: stop if a required column is missing
  manifest <- read.csv(opt$manifest, stringsAsFactors = FALSE)
  required_cols <- c("sample_name", "h5", "outdir")
  missing_cols <- setdiff(required_cols, colnames(manifest))
  if (length(missing_cols) > 0) {
    stop("Manifest is missing required column(s): ", paste(missing_cols, collapse = ", "))
  }
  # Optional columns - fill in as NA if absent so downstream code is uniform
  for (opt_col in c("fragments", "fragments_index")) {
    if (!opt_col %in% colnames(manifest)) manifest[[opt_col]] <- NA
  }

  # Rows to process: the --row row (stop if out of range), else all rows
  if (!is.null(opt$row)) {
    if (opt$row < 1 || opt$row > nrow(manifest)) {
      stop(sprintf("--row %d is out of range (manifest has %d rows)", opt$row, nrow(manifest)))
    }
    rows_to_run <- opt$row
  } else {
    rows_to_run <- seq_len(nrow(manifest))
  }

  cat(sprintf("Manifest: %s (%d row(s) to process)\n", opt$manifest, length(rows_to_run)))

  # Convert each row; record the failures and continue
  failures <- character(0)
  for (i in rows_to_run) {
    r <- manifest[i, ]
    result <- tryCatch({
      convert_one_dataset(
        sample_name     = r$sample_name,
        h5              = r$h5,
        fragments       = r$fragments,
        fragments_index = r$fragments_index,
        outdir          = r$outdir
      )
      TRUE
    }, error = function(e) {
      cat(sprintf("\n[%s] FAILED: %s\n", r$sample_name, conditionMessage(e)))
      FALSE
    })
    if (!isTRUE(result)) failures <- c(failures, r$sample_name)
  }

  # Exit with status 1 when a row failed
  if (length(failures) > 0) {
    cat(sprintf("\n%d of %d dataset(s) failed: %s\n",
                length(failures), length(rows_to_run), paste(failures, collapse = ", ")))
    quit(status = 1)
  }
}

cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("STEP 000 COMPLETE\n")
cat("=", rep("=", 70), "\n\n", sep = "")