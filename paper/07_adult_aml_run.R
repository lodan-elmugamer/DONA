# ============================================================
# Script: 07_adult_aml_run.R
#
# Purpose:
# This script runs DONA once on the adult AML object built by
# 06_adult_aml_prepare.R, comparing diagnosis with on-treatment.
#
# Run it from the paper folder in Terminal so it keeps going
# (caffeinate stops the Mac from sleeping):
#   caffeinate -i Rscript 07_adult_aml_run.R
#
# It can be stopped and started again, and picks up where it
# left off.
#
# Output:
# A DONA results folder inside the adult AML folder set in
# paper_config.R
# ============================================================

# load paper settings
source("paper_config.R")

# dataset settings
celltype_column <- "cell_group"
condition_column <- "condition"
conditions <- c("Diagnosis", "OnTreatment")
malignant_pattern <- "-like$|^Malignant$"

# set folders
data_folder <- path.expand(adult_aml_folder)
object_file <- file.path(data_folder, "adult_aml.rds")
project_folder <- file.path(data_folder, "analysis")
results_folder <- file.path(data_folder, "results")
if (!file.exists(object_file)) stop("Could not find ", object_file, ". Run 06_adult_aml_prepare.R first.")

groups <- unique(readRDS(object_file)@meta.data[[celltype_column]])
cat("Cell groups:", paste(groups, collapse = ", "), "\n")

# turn an R vector into text for config.R
as_config_text <- function(x) paste0("c(", paste0('"', x, '"', collapse = ", "), ")")

# copy the pipeline and point its config.R to this dataset
dona_copy_pipeline(project_folder, overwrite = TRUE)
config_file <- file.path(project_folder, "config.R")
config <- readLines(config_file)
config <- sub("^seurat_file <- .*", paste0('seurat_file <- "', object_file, '"'), config)
config <- sub("^results_folder <- .*", paste0('results_folder <- "', results_folder, '"'), config)
config <- sub("^celltype_column <- .*", paste0('celltype_column <- "', celltype_column, '"'), config)
config <- sub("^condition_column <- .*", paste0('condition_column <- "', condition_column, '"'), config)
config <- sub("^condition_names <- .*", paste0("condition_names <- ", as_config_text(conditions)), config)
config <- sub("^focus_senders <- .*", paste0("focus_senders <- ", as_config_text(grep(malignant_pattern, groups, value = TRUE))), config)
config <- sub("^focus_receivers <- .*", paste0("focus_receivers <- ", as_config_text(grep(malignant_pattern, groups, value = TRUE, invert = TRUE))), config)
writeLines(config, config_file)

# CellPhoneDB results are kept, so a second run does not repeat it
already_ran_cellphonedb <- dir.exists(file.path(results_folder, "cellphonedb")) && length(list.files(file.path(results_folder, "cellphonedb"), recursive = TRUE)) > 0
dona_run_all(project_folder, venv = path.expand(cellphonedb_venv), skip_cellphonedb = already_ran_cellphonedb)

cat("\nDone. Now run 08_change_benchmark.R\n")
