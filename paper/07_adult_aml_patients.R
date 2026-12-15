# ============================================================
# Script: 07_adult_aml_patients.R
#
# Purpose:
# This script runs DONA on each adult AML patient prepared by
# 06_adult_aml_prepare.R.
#
# Each patient is a single diagnosis sample, so there are no
# conditions to compare here. The runs are a second, independent
# cohort for the method benchmark in
# 08_cross_patient_reproducibility.R.
#
# Patients that already finished are skipped, so the script can
# be stopped and started again. A patient that fails is logged
# and the script moves on to the next one.
#
# Run it from the paper folder in Terminal so it keeps going
# overnight (caffeinate stops the Mac from sleeping):
#   caffeinate -i Rscript 07_adult_aml_patients.R
#
# Output:
# Patient runs, tables and figure saved to:
# the folder set in paper_config.R
# ============================================================

# load paper settings
source("paper_config.R")

# dataset settings
celltype_column <- "cell_group"
malignant_pattern <- "-like$|^Malignant$"  # pooled or per-subtype, as built by 06

# set folders
patients_folder <- file.path(path.expand(adult_aml_folder), "patients")
runs_folder <- file.path(paper_output, "adult_aml_patient_runs")
dir.create(runs_folder, recursive = TRUE, showWarnings = FALSE)
log_file <- file.path(runs_folder, "failed_patients.csv")

patients <- sub("\\.rds$", "", list.files(patients_folder, pattern = "\\.rds$"))
if (length(patients) == 0) stop("No patient objects found. Run 06_adult_aml_prepare.R first.")
cat("Patients to run:", length(patients), "\n")

# ------------------------------------------------------------
# Part 1: run DONA on each patient
# ------------------------------------------------------------

# this file is written whether a run has one condition or two
finished_file <- function(patient) file.path(runs_folder, patient, "results", "comparison", "all_tools_ranked_interactions_long.csv")
patient_file <- function(patient) file.path(patients_folder, paste0(patient, ".rds"))

# turn an R vector into text for config.R
as_config_text <- function(x) paste0("c(", paste0('"', x, '"', collapse = ", "), ")")

for (patient in patients) {
  if (file.exists(finished_file(patient))) {
    cat("Already done:", patient, "\n")
    next
  }
  cat("\nRunning:", patient, "(", which(patients == patient), "of", length(patients), ")\n")

  project_folder <- file.path(runs_folder, patient, "analysis")
  patient_results <- file.path(runs_folder, patient, "results")
  patient_groups <- unique(readRDS(patient_file(patient))@meta.data[[celltype_column]])

  # copy the pipeline and point its config.R to this patient
  dona_copy_pipeline(project_folder, overwrite = TRUE)
  config_file <- file.path(project_folder, "config.R")
  config <- readLines(config_file)
  config <- sub("^seurat_file <- .*", paste0('seurat_file <- "', patient_file(patient), '"'), config)
  config <- sub("^results_folder <- .*", paste0('results_folder <- "', patient_results, '"'), config)
  config <- sub("^celltype_column <- .*", paste0('celltype_column <- "', celltype_column, '"'), config)
  config <- sub("^condition_column <- .*", "condition_column <- NULL", config)
  config <- sub("^focus_senders <- .*", paste0("focus_senders <- ", as_config_text(grep(malignant_pattern, patient_groups, value = TRUE))), config)
  config <- sub("^focus_receivers <- .*", paste0("focus_receivers <- ", as_config_text(grep(malignant_pattern, patient_groups, value = TRUE, invert = TRUE))), config)
  writeLines(config, config_file)

  # run, and log the error instead of stopping if a patient fails
  result <- tryCatch({
    dona_run_all(project_folder, venv = path.expand(cellphonedb_venv))
    "done"
  }, error = function(err) conditionMessage(err))

  if (!identical(result, "done")) {
    cat("Failed:", patient, "-", result, "\n")
    write.table(data.frame(patient = patient, error = result, time = format(Sys.time())), log_file, sep = ",",
                append = file.exists(log_file), col.names = !file.exists(log_file), row.names = FALSE)
  }
  invisible(gc())
}

# ------------------------------------------------------------
# Part 2: short summary of the runs
# ------------------------------------------------------------

finished_patients <- patients[file.exists(finished_file(patients))]
cat("\nFinished patients:", length(finished_patients), "of", length(patients), "\n")

run_summary <- bind_rows(lapply(finished_patients, function(patient) {
  ranked <- read.csv(finished_file(patient), stringsAsFactors = FALSE)
  overlaps_file <- file.path(runs_folder, patient, "results", "comparison", "overlaps", "all_multi_tool_overlaps.csv")
  overlaps <- if (file.exists(overlaps_file)) read.csv(overlaps_file, stringsAsFactors = FALSE) else data.frame(eligible = logical())
  data.frame(patient = patient, interactions = nrow(ranked), tools = length(unique(ranked$method)),
             consensus_interactions = sum(overlaps$eligible), stringsAsFactors = FALSE)
}))
save_table(run_summary, "07_adult_aml_run_summary")
print(run_summary)
cat("\nNow run 08_cross_patient_reproducibility.R\n")
