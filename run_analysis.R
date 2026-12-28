# Run the within-mouse cognitive-physical analysis from the repository root.
# Usage: Rscript scripts/run_analysis.R [path/to/workbook.xlsx]
args <- commandArgs(trailingOnly = TRUE)
if (!file.exists("scripts/01_data_preparation.R")) {
  stop("Set the working directory to the repository root before running.")
}
if (length(args) > 1L) stop("Supply at most one workbook path.")
input_file <- if (length(args)) args[1] else "data/cognitive_physical_data.xlsx"
if (!file.exists(input_file)) stop("Workbook not found: ", input_file)
required <- c("readxl", "lme4", "lmerTest", "pbkrtest", "clubSandwich", "ggplot2", "patchwork")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install missing packages: ", paste(missing, collapse = ", "))
options(contrasts = c("contr.treatment", "contr.poly"))
for (p in c("outputs/tables", "outputs/figures")) dir.create(p, recursive = TRUE, showWarnings = FALSE)
write_table <- function(x, filename) {
  utils::write.csv(x, file.path("outputs/tables", filename), row.names = FALSE, na = "")
}
for (script in c("01_data_preparation.R", "02_primary_regression.R", "03_sensitivity_analyses.R", "04_figures.R")) {
  message("Running ", script)
  source(file.path("scripts", script), encoding = "UTF-8")
}
writeLines(capture.output(sessionInfo()), "outputs/session_info.txt")
message("Analysis complete. Review the validation tables and model warnings before using the results.")
