# ============================================================
# Script: 08_paml_pooled_run.R
#
# Purpose:
# This script runs DONA once on the whole paediatric AML cohort,
# diagnosis against relapse. Script 05 runs the same patients
# one at a time instead.
#
# It builds the pooled object from the per-patient objects that
# script 05 saved, because the full cohort does not fit in
# memory. Each cell group is cut down to the same number of
# cells in both conditions and capped.
#
# Output:
# A DONA results folder inside the pAML folder set in
# paper_config.R
# ============================================================

# load paper settings
source("paper_config.R")
library(Seurat)

# dataset settings
celltype_column <- "analysis_group_fixed"
conditions <- c("Diagnosis", "Relapse")
malignant_groups <- c("Malignant_HSC", "Malignant_Progenitor")
normal_groups <- c("Normal_CD4_Naive", "Normal_CD8_Memory", "Normal_NK_fixed", "Normal_B_Cell")
max_cells <- 2000     # cells kept per group and condition
balance_seed <- 123

# set folders
data_folder <- dirname(path.expand(paml_file))
object_file <- file.path(data_folder, "paml_pooled.rds")
project_folder <- file.path(data_folder, "analysis")
results_folder <- path.expand(paml_results)

patient_files <- Sys.glob(file.path(paper_output, "paml_patient_runs", "*", "patient.rds"))
if (length(patient_files) == 0 && !file.exists(object_file)) stop("No per-patient objects found. Run 05_paml_patients.R first.")

# build the pooled object
if (file.exists(object_file)) {
  cat("Reading the object built earlier\n")
  pooled <- readRDS(object_file)
} else {
  # first pass: read the cell groups and conditions of every patient, one at a time
  cat("Reading the cells of", length(patient_files), "patients\n")
  cells <- bind_rows(lapply(patient_files, function(file) {
    patient_object <- readRDS(file)
    out <- data.frame(cell = colnames(patient_object),
                      group = patient_object@meta.data[[celltype_column]],
                      condition = patient_object$condition,
                      file = file, stringsAsFactors = FALSE)
    rm(patient_object); invisible(gc())
    out[out$group %in% c(malignant_groups, normal_groups) & out$condition %in% conditions, , drop = FALSE]
  }))

  # same number of cells per group in both conditions, up to the cap
  set.seed(balance_seed)
  keep <- unlist(lapply(split(cells, cells$group), function(group_cells) {
    per_condition <- split(group_cells$cell, group_cells$condition)
    if (length(per_condition) < 2) return(NULL)
    n <- min(min(lengths(per_condition)), max_cells)
    unlist(lapply(per_condition, function(x) sample(x, n)))
  }), use.names = FALSE)
  cells <- cells[cells$cell %in% keep, , drop = FALSE]

  # second pass: read each patient again and keep only the chosen cells
  cat("Keeping", nrow(cells), "cells\n")
  objects <- lapply(unique(cells$file), function(file) {
    patient_object <- readRDS(file)
    subset(patient_object, cells = cells$cell[cells$file == file])
  })
  pooled <- JoinLayers(merge(objects[[1]], objects[-1]))
  rm(objects); invisible(gc())
  saveRDS(pooled, object_file)
}

cell_counts <- pooled@meta.data %>% count(group = .data[[celltype_column]], condition)
save_table(cell_counts, "08_paml_pooled_cell_counts")
cat("\nCells per group and condition:\n")
print(cell_counts %>% tidyr::pivot_wider(names_from = condition, values_from = n, values_fill = 0), n = 20)
cat("\nTotal:", ncol(pooled), "cells from", length(unique(pooled$patient)), "patients\n")

# turn an R vector into text for config.R
as_config_text <- function(x) paste0("c(", paste0('"', x, '"', collapse = ", "), ")")

# copy the pipeline and point its config.R to the pooled object
dona_copy_pipeline(project_folder, overwrite = TRUE)
config_file <- file.path(project_folder, "config.R")
config <- readLines(config_file)
config <- sub("^seurat_file <- .*", paste0('seurat_file <- "', object_file, '"'), config)
config <- sub("^results_folder <- .*", paste0('results_folder <- "', results_folder, '"'), config)
config <- sub("^celltype_column <- .*", paste0('celltype_column <- "', celltype_column, '"'), config)
config <- sub("^condition_column <- .*", 'condition_column <- "condition"', config)
config <- sub("^condition_names <- .*", paste0("condition_names <- ", as_config_text(conditions)), config)
config <- sub("^focus_senders <- .*", paste0("focus_senders <- ", as_config_text(malignant_groups)), config)
config <- sub("^focus_receivers <- .*", paste0("focus_receivers <- ", as_config_text(normal_groups)), config)
config <- sub("^label_remove_patterns <- .*", 'label_remove_patterns <- c("^Normal_", "^Malignant_")', config)
writeLines(config, config_file)

# CellPhoneDB results are kept, so a second run does not repeat it
already_ran_cellphonedb <- dir.exists(file.path(results_folder, "cellphonedb")) && length(list.files(file.path(results_folder, "cellphonedb"), recursive = TRUE)) > 0
dona_run_all(project_folder, venv = path.expand(cellphonedb_venv), skip_cellphonedb = already_ran_cellphonedb)

cat("\nDone. Now run 09_change_benchmark.R and 02_complex_matching.R\n")
