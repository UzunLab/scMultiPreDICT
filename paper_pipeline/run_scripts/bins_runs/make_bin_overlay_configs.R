# Writes a permanent bin-approach config for each dataset and arm (combined, atac_only), so XGBoost, the PyTorch export,
# MLP and ResNet can run on the 500 bp bin features through submit_new_models.sh. Each config is the overlay that
# <arm>/run_pipeline_bins_dense.R builds for the bin linear/RF runs: it sources the dataset's normal config and switches
# the ATAC feature label, feature folder and model folders to bins_500bp_genomewide.
# Output: <configs root>/<arm folder>/configs_bins/<dataset>/config.R
# Usage: Rscript make_bin_overlay_configs.R dataset1,dataset2,... [configs root, default Peak_Approach]

# Folder variables (scmp_path) from dataset_preparation/paths.R
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "..", "..", "dataset_preparation", "paths.R"))
# Code checkout and arguments
REPO <- scmp_path("SCMP_REPO")
args <- commandArgs(trailingOnly = TRUE)
# Folder holding <arm folder>/configs (e.g. $SCMP_RUNS_ROOT/TARGETS1000)
PEAK <- if (length(args) >= 2) args[2] else scmp_path("SCMP_RUNS_ROOT")
# Arm folders and samples
ARMS <- c(combined = "scRNA_scATAC", atac_only = "scATAC_only")
datasets <- strsplit(args[1], ",")[[1]]

for (arm in names(ARMS)) {
  # create_bin_overlay_config() from this arm's bin runner, evaluated on its own
  runner <- parse(file.path(REPO, arm, "run_pipeline_bins_dense.R"))
  is_def <- vapply(runner, function(e) is.call(e) && identical(e[[1]], as.name("<-")) &&
                     identical(e[[2]], as.name("create_bin_overlay_config")), logical(1))
  overlay_env <- new.env()
  eval(runner[[which(is_def)[1]]], envir = overlay_env)
  for (ds in datasets) {
    base_config <- file.path(PEAK, ARMS[[arm]], "configs", ds, "config.R")
    if (!file.exists(base_config)) { message("No ", arm, " config for ", ds, "; skipped"); next }
    # Overlay written to a temporary file by the runner's function, then kept in configs_bins
    tmp <- overlay_env$create_bin_overlay_config(base_config)
    # Output path; create its folder and read the overlay
    out <- file.path(PEAK, ARMS[[arm]], "configs_bins", ds, "config.R")
    dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
    overlay <- readLines(tmp)
    unlink(tmp)
    # Base config sourced into the caller's environment, so loaders that use their own environment see it
    overlay <- sub('^source\\((".*")\\)$', "source(\\1, local = TRUE)", overlay)
    writeLines(overlay, out)
    message("Wrote ", out)
  }
}
