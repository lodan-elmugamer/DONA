# ============================================================
# Script: 07_adult_aml_run.R
#
# Purpose:
# This script runs DONA on every adult AML comparison built by
# 06_adult_aml_prepare.R.
#
# Run it from the paper folder in Terminal so it keeps going
# (caffeinate stops the Mac from sleeping):
#   caffeinate -i Rscript 07_adult_aml_run.R
#
# Comparisons that already finished are skipped, so the script
# can be stopped and started again.
#
# Output:
# One DONA results folder per comparison, inside the adult AML
# folder set in paper_config.R
# ============================================================

# load paper settings
source("paper_config.R")

# dataset settings
celltype_column <- "cell_group"
condition_column <- "condition"
comparisons <- list(healthy = c("Healthy", "AML"), treatment = c("Diagnosis", "OnTreatment"))

data_folder <- path.expand(adult_aml_folder)

# turn an R vector into text for config.R
as_config_text <- function(x) paste0("c(", paste0('"', x, '"', collapse = ", "), ")")

for (name in names(comparisons)) {
  object_file <- file.path(data_folder, paste0("adult_", name, ".rds"))
  results_folder <- file.path(data_folder, paste0("results_", name))
  project_folder <- file.path(data_folder, paste0("analysis_", name))

  if (!file.exists(object_file)) {
    cat("\nNo object for", name, "- skipping\n")
    next
  }
  if (file.exists(file.path(results_folder, "comparison", "all_tools_classified_interactions.csv"))) {
    cat("\nAlready done:", name, "\n")
    next
  }

  cat("\n============================================================\n")
  cat("Running:", name, paste(comparisons[[name]], collapse = " vs "), "\n")
  cat("============================================================\n")
  groups <- unique(readRDS(object_file)@meta.data[[celltype_column]])
  cat("Cell groups:", paste(sort(groups), collapse = ", "), "\n")

  # copy the pipeline and point its config.R to this comparison
  dona_copy_pipeline(project_folder, overwrite = TRUE)
  config_file <- file.path(project_folder, "config.R")
  config <- readLines(config_file)
  config <- sub("^seurat_file <- .*", paste0('seurat_file <- "', object_file, '"'), config)
  config <- sub("^results_folder <- .*", paste0('results_folder <- "', results_folder, '"'), config)
  config <- sub("^celltype_column <- .*", paste0('celltype_column <- "', celltype_column, '"'), config)
  config <- sub("^condition_column <- .*", paste0('condition_column <- "', condition_column, '"'), config)
  config <- sub("^condition_names <- .*", paste0("condition_names <- ", as_config_text(comparisons[[name]])), config)
  writeLines(config, config_file)

  # CellPhoneDB results are kept, so a second run does not repeat it
  already_ran_cellphonedb <- dir.exists(file.path(results_folder, "cellphonedb")) && length(list.files(file.path(results_folder, "cellphonedb"), recursive = TRUE)) > 0
  result <- tryCatch({
    dona_run_all(project_folder, venv = path.expand(cellphonedb_venv), skip_cellphonedb = already_ran_cellphonedb)
    "done"
  }, error = function(err) conditionMessage(err))
  if (!identical(result, "done")) cat("Failed:", name, "-", result, "\n")
  invisible(gc())
}

cat("\nDone. Now run 08_change_benchmark.R\n")
