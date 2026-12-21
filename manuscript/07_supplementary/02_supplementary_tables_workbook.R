# Supplementary Tables S1-S6 in one Excel workbook for the journal (one labelled worksheet per table or sheet, plus a
# Contents sheet with the table titles), read from the final CSV files; each worksheet is read back and checked
# against its CSV.
# Inputs: tables/supplementary/final/Supplementary_Table_S*.csv
# Output: tables/supplementary/final/Supplementary_Tables_S1-S6.xlsx
# Usage: Rscript 07_supplementary/02_supplementary_tables_workbook.R   (needs the openxlsx package)

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "paths.R"))
suppressPackageStartupMessages(library(openxlsx))

# Final tables folder; workbook path
DIR <- file.path(FIGURES_ROOT, "tables", "supplementary", "final")
OUT <- file.path(DIR, "Supplementary_Tables_S1-S6.xlsx")

# Worksheet name, CSV file and table title of each sheet, in table order
SHEETS <- data.frame(
  sheet = c("S1 Samples", "S1 Populations", "S2 Model settings", "S3 Per population", "S4 Mixed models",
            "S5 Models", "S5 Pipeline", "S6 Predictors", "S6 All genes"),
  file = c("S1_samples", "S1_populations", "S2_model_settings", "S3_per_population", "S4_mixed_models",
           "S5_models", "S5_pipeline", "S6_cancer_deg_predictors", "S6_cancer_deg_all_genes"),
  title = c("Supplementary Table S1. Samples and cell populations (samples)",
            "Supplementary Table S1. Samples and cell populations (cell populations)",
            "Supplementary Table S2. Regression models and settings",
            "Supplementary Table S3. Feature set comparisons per cell population",
            "Supplementary Table S4. Feature set comparisons with linear mixed models",
            "Supplementary Table S5. Compute cost of the main analysis (gene models)",
            "Supplementary Table S5. Compute cost of the main analysis (pipeline steps)",
            "Supplementary Table S6. Pseudobulk differential expression between sinonasal tumors and normal mucosa (predictors in Figure 8C and 8D)",
            "Supplementary Table S6. Pseudobulk differential expression between sinonasal tumors and normal mucosa (all tested genes)"),
  stringsAsFactors = FALSE)
# Full CSV paths; all files present and sheet names within the Excel limit of 31 characters
SHEETS$file <- file.path(DIR, paste0("Supplementary_Table_", SHEETS$file, ".csv"))
stopifnot(all(file.exists(SHEETS$file)), all(nchar(SHEETS$sheet) <= 31))

# Reads a CSV with column names and text kept as written
read_table <- function(f) utils::read.csv(f, check.names = FALSE, stringsAsFactors = FALSE, na.strings = "")

# Empty workbook; bold header style
wb <- createWorkbook()
header <- createStyle(textDecoration = "bold")
# Contents sheet: worksheet name and table title
addWorksheet(wb, "Contents")
writeData(wb, "Contents", data.frame(Worksheet = SHEETS$sheet, Table = SHEETS$title), headerStyle = header)
setColWidths(wb, "Contents", cols = 1:2, widths = c(20, 120))
# One worksheet per table: bold header row, frozen at the top
for (i in seq_len(nrow(SHEETS))) {
  addWorksheet(wb, SHEETS$sheet[i])
  writeData(wb, SHEETS$sheet[i], read_table(SHEETS$file[i]), headerStyle = header, keepNA = FALSE)
  freezePane(wb, SHEETS$sheet[i], firstRow = TRUE)
}
# Workbook saved
saveWorkbook(wb, OUT, overwrite = TRUE)

# Check: every worksheet has the rows, columns, names and values of its CSV
for (i in seq_len(nrow(SHEETS))) {
  csv <- read_table(SHEETS$file[i])
  xl <- read.xlsx(OUT, sheet = SHEETS$sheet[i], check.names = FALSE, sep.names = " ", na.strings = "")
  same <- identical(dim(csv), dim(xl)) && identical(names(csv), names(xl)) &&
    isTRUE(all.equal(csv, xl, check.attributes = FALSE, tolerance = 1e-12))
  cat(sprintf("%-18s %6d rows x %3d columns  %s\n", SHEETS$sheet[i], nrow(csv), ncol(csv), if (same) "matches CSV" else "DIFFERS"))
}
# Workbook size
cat(sprintf("%s: %.2f MB\n", basename(OUT), file.size(OUT) / 1048576))
