# ============================================================
# Script: 07_adult_aml_patients.R
#
# Purpose:
# This script runs DONA on each adult AML patient prepared by
# 06_adult_aml_prepare.R, comparing diagnosis with the
# on-treatment sample, and checks whether the interactions that
# replicated in paediatric AML are also found here.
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
conditions <- c("Diagnosis", "OnTreatment")
malignant_pattern <- "-like$"
normal_groups <- c("T", "CTL", "NK", "B")

# interactions that replicated in the paediatric cohort
# receptors list every name the receptor can appear under
findings <- data.frame(
  finding = c("FLT3LG to FLT3", "HLA-E to NKG2A", "TNFSF13B to TNFRSF13C"),
  ligand = c("FLT3LG", "HLA-E", "TNFSF13B"),
  receptor = c("FLT3", "KLRC1|KLRC1_KLRD1|KLRD1", "TNFRSF13C"),
  stringsAsFactors = FALSE
)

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

finished_file <- function(patient) file.path(runs_folder, patient, "results", "comparison", "consensus_condition_changes.csv")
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
  config <- sub("^condition_column <- .*", 'condition_column <- "condition"', config)
  config <- sub("^condition_names <- .*", paste0("condition_names <- ", as_config_text(conditions)), config)
  config <- sub("^focus_senders <- .*", paste0("focus_senders <- ", as_config_text(grep(malignant_pattern, patient_groups, value = TRUE))), config)
  config <- sub("^focus_receivers <- .*", paste0("focus_receivers <- ", as_config_text(intersect(normal_groups, patient_groups))), config)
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
# Part 2: count patients supporting each finding
# ------------------------------------------------------------

finished_patients <- patients[file.exists(finished_file(patients))]
cat("\nFinished patients:", length(finished_patients), "of", length(patients), "\n")

# rows of a table that match one finding
matches_finding <- function(data, ligand, receptor) {
  data$ligand_key == ligand & grepl(paste0("^(", receptor, ")$"), data$receptor_key)
}

patient_results <- bind_rows(lapply(finished_patients, function(patient) {
  overlaps <- read.csv(file.path(runs_folder, patient, "results", "comparison", "overlaps", "all_multi_tool_overlaps.csv"), stringsAsFactors = FALSE)
  overlaps <- overlaps[overlaps$eligible, ]
  bind_rows(lapply(seq_len(nrow(findings)), function(i) {
    hits <- overlaps[matches_finding(overlaps, findings$ligand[i], findings$receptor[i]), ]
    data.frame(patient = patient, finding = findings$finding[i],
               in_diagnosis = any(hits$condition == conditions[1]),
               in_treated = any(hits$condition == conditions[2]),
               max_tools = if (nrow(hits) > 0) max(hits$method_count) else 0,
               cell_pairs = paste(unique(paste(hits$source, "to", hits$target)[seq_len(nrow(hits))]), collapse = "; "))
  }))
}))
save_table(patient_results, "07_adult_aml_patient_results")

finding_summary <- patient_results %>%
  group_by(finding) %>%
  summarise(patients = n(), supported = sum(in_diagnosis | in_treated),
            in_both_conditions = sum(in_diagnosis & in_treated), .groups = "drop") %>%
  mutate(finding = factor(finding, levels = findings$finding)) %>%
  arrange(finding)
save_table(finding_summary, "07_adult_aml_finding_summary")
print(finding_summary)

# ------------------------------------------------------------
# Part 3: changes between diagnosis and treatment
# ------------------------------------------------------------

all_changes <- bind_rows(lapply(finished_patients, function(patient) {
  changes <- read.csv(finished_file(patient), stringsAsFactors = FALSE)
  if (nrow(changes) == 0) return(NULL)
  changes %>% mutate(patient = patient)
}))

if (!is.null(all_changes) && nrow(all_changes) > 0) {
  recurring_changes <- all_changes %>%
    group_by(change_category, ligand_key, receptor_key) %>%
    summarise(patients = n_distinct(patient), cell_pairs = paste(unique(paste(source, "to", target)), collapse = "; "), .groups = "drop") %>%
    arrange(desc(patients))
  save_table(recurring_changes, "07_adult_aml_recurring_changes")

  # does a change go the same way in most patients?
  # (patients where it appears vs disappears, tested with a sign test)
  direction <- recurring_changes %>%
    group_by(ligand_key, receptor_key) %>%
    summarise(appears = sum(patients[change_category == "Appears"]),
              disappears = sum(patients[change_category == "Disappears"]), .groups = "drop") %>%
    filter(appears + disappears >= 3) %>%
    mutate(p_value = as.numeric(mapply(function(a, d) binom.test(a, a + d)$p.value, appears, disappears)),
           fdr = p.adjust(p_value, method = "BH")) %>%
    arrange(p_value)
  save_table(direction, "07_adult_aml_change_direction")
  cat("\nChanges that go the same way in most patients:\n")
  print(head(direction, 10))
}

# plot how many patients support each finding
plot_data <- finding_summary %>% mutate(label = paste0(supported, "/", patients))
finding_plot <- ggplot(plot_data, aes(x = finding, y = supported / patients)) + geom_col(width = 0.7, fill = "#55A868") + geom_text(aes(label = label), vjust = -0.4, size = 3.5) + coord_cartesian(ylim = c(0, 1.05)) + theme_classic() + theme(axis.text.x = element_text(angle = 30, hjust = 1)) + labs(title = "Paediatric AML findings checked in adult AML patients", x = NULL, y = "Share of patients")
save_plot(finding_plot, "07_adult_aml_patients", width = 7, height = 4.5)
