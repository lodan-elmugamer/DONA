# ============================================================
# Script: 05_paml_patients.R
#
# Purpose:
# This script checks the paediatric AML findings patient by
# patient. DONA is run separately for every patient who has both
# a diagnosis and a relapse sample, and the script counts how
# many patients show each cohort-level finding.
#
# This avoids pooling cells from different patients, so a finding
# driven by one patient can be spotted.
#
# Patients that already finished are skipped, so the script can
# be stopped and started again. A patient that fails is logged
# and the script moves on to the next one.
#
# Run it from the paper folder in Terminal so it keeps going
# overnight (caffeinate stops the Mac from sleeping):
#   caffeinate -i Rscript 05_paml_patients.R
#
# Output:
# Patient runs, tables and figure saved to:
# the folder set in paper_config.R
# ============================================================

# load paper settings
source("paper_config.R")

# dataset settings
celltype_column <- "analysis_group_fixed"
patient_column <- "Patient_ID"
condition_column <- "Patient_Sample" # holds Diagnosis or Relapse
conditions <- c("Diagnosis", "Relapse")
min_cells <- 10 # a cell group needs this many cells in both samples of a patient

# cell groups used in the thesis analysis
malignant_groups <- c("Malignant_HSC", "Malignant_Progenitor")
normal_groups <- c("Normal_CD4_Naive", "Normal_CD8_Memory", "Normal_NK_fixed", "Normal_B_Cell")

# cohort-level findings to check in each patient
# receptors list every name the receptor can appear under
findings <- data.frame(
  finding = c("FLT3LG to FLT3", "HLA-E to NKG2A", "TNFSF13B to TNFRSF13C",
              "NECTIN2 to TIGIT", "TNFSF9 to TNFRSF9", "TGFB1 to TGFBR3"),
  ligand = c("FLT3LG", "HLA-E", "TNFSF13B", "NECTIN2", "TNFSF9", "TGFB1"),
  receptor = c("FLT3", "KLRC1|KLRC1_KLRD1|KLRD1", "TNFRSF13C", "TIGIT", "TNFRSF9", "TGFBR3"),
  type = c("Overlap", "Overlap", "Overlap", "Appears", "Disappears", "Appears"),
  stringsAsFactors = FALSE
)

# set folders
runs_folder <- file.path(paper_output, "paml_patient_runs")
dir.create(runs_folder, recursive = TRUE, showWarnings = FALSE)
log_file <- file.path(runs_folder, "failed_patients.csv")

# ------------------------------------------------------------
# Part 1: make one Seurat object per patient
# ------------------------------------------------------------

# finished marker of a patient run
finished_file <- function(patient) file.path(runs_folder, patient, "results", "comparison", "consensus_condition_changes.csv")
patient_file <- function(patient) file.path(runs_folder, patient, "patient.rds")

# the full object is large, so the cell information is saved once
# and the object is only loaded when a patient file is still missing
metadata_file <- file.path(runs_folder, "metadata.rds")
seurat_object <- NULL
if (file.exists(metadata_file)) metadata <- readRDS(metadata_file)
if (!file.exists(metadata_file) || !patient_column %in% colnames(metadata)) {
  seurat_object <- readRDS(path.expand(paml_file))
  metadata <- seurat_object@meta.data[, c(patient_column, condition_column, celltype_column)]
  saveRDS(metadata, metadata_file)
}
metadata$patient <- gsub("[^A-Za-z0-9]+", "_", as.character(metadata[[patient_column]]))
metadata$condition <- as.character(metadata[[condition_column]])

# patients with both a diagnosis and a relapse sample
patient_conditions <- table(metadata$patient, metadata$condition)
paired_patients <- rownames(patient_conditions)[rowSums(patient_conditions[, conditions, drop = FALSE] > 0) == 2]
cat("Patients with diagnosis and relapse samples:", length(paired_patients), "\n")

# cell counts per patient, group and condition (also saved for the paper)
cell_counts <- metadata %>%
  filter(patient %in% paired_patients, .data[[celltype_column]] %in% c(malignant_groups, normal_groups)) %>%
  count(patient, group = .data[[celltype_column]], condition)
save_table(cell_counts, "05_paml_cell_counts")

# keep groups with enough cells in both samples of a patient
kept_groups <- cell_counts %>% group_by(patient, group) %>% summarise(n_conditions = sum(n >= min_cells), .groups = "drop") %>% filter(n_conditions == 2)
usable <- vapply(paired_patients, function(p) {
  groups <- kept_groups$group[kept_groups$patient == p]
  any(groups %in% malignant_groups) && any(groups %in% normal_groups)
}, logical(1))
if (any(!usable)) {
  cat("Skipped (not enough malignant or normal cells):", paste(paired_patients[!usable], collapse = ", "), "\n")
  save_table(data.frame(patient = paired_patients[!usable]), "05_paml_skipped_patients")
}
paired_patients <- paired_patients[usable]

# save one object per patient
missing_files <- paired_patients[!file.exists(patient_file(paired_patients)) & !file.exists(finished_file(paired_patients))]
if (length(missing_files) > 0) {
  if (is.null(seurat_object)) seurat_object <- readRDS(path.expand(paml_file))
  seurat_object$patient <- metadata[colnames(seurat_object), "patient"]
  seurat_object$condition <- metadata[colnames(seurat_object), "condition"]
  for (patient in missing_files) {
    groups <- kept_groups$group[kept_groups$patient == patient]
    kept_cells <- colnames(seurat_object)[seurat_object$patient == patient & seurat_object@meta.data[[celltype_column]] %in% groups]
    dir.create(file.path(runs_folder, patient), recursive = TRUE, showWarnings = FALSE)
    saveRDS(subset(seurat_object, cells = kept_cells), patient_file(patient))
    cat("Saved", patient, ":", length(kept_cells), "cells,", length(groups), "cell groups\n")
  }
}

# free memory before running the tools
rm(seurat_object)
invisible(gc())

# ------------------------------------------------------------
# Part 2: run DONA on each patient
# ------------------------------------------------------------

# turn an R vector into text for config.R
as_config_text <- function(x) paste0("c(", paste0('"', x, '"', collapse = ", "), ")")

for (patient in paired_patients) {
  if (file.exists(finished_file(patient))) {
    cat("Already done:", patient, "\n")
    next
  }
  if (!file.exists(patient_file(patient))) next
  cat("\nRunning:", patient, "(", which(paired_patients == patient), "of", length(paired_patients), ")\n")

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
  config <- sub("^focus_senders <- .*", paste0("focus_senders <- ", as_config_text(intersect(malignant_groups, patient_groups))), config)
  config <- sub("^focus_receivers <- .*", paste0("focus_receivers <- ", as_config_text(intersect(normal_groups, patient_groups))), config)
  config <- sub("^label_remove_patterns <- .*", 'label_remove_patterns <- c("^Normal_", "^Malignant_")', config)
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
# Part 3: count patients supporting each finding
# ------------------------------------------------------------

finished_patients <- paired_patients[file.exists(finished_file(paired_patients))]
cat("\nFinished patients:", length(finished_patients), "of", length(paired_patients), "\n")

# rows of a table that match one finding
matches_finding <- function(data, ligand, receptor) {
  data$ligand_key == ligand & grepl(paste0("^(", receptor, ")$"), data$receptor_key)
}

patient_results <- bind_rows(lapply(finished_patients, function(patient) {
  comparison_folder <- file.path(runs_folder, patient, "results", "comparison")
  overlaps <- read.csv(file.path(comparison_folder, "overlaps", "all_multi_tool_overlaps.csv"), stringsAsFactors = FALSE)
  changes <- read.csv(file.path(comparison_folder, "consensus_condition_changes.csv"), stringsAsFactors = FALSE)
  overlaps <- overlaps[overlaps$eligible, ]

  bind_rows(lapply(seq_len(nrow(findings)), function(i) {
    f <- findings[i, ]
    if (f$type == "Overlap") {
      hits <- overlaps[matches_finding(overlaps, f$ligand, f$receptor), ]
      data.frame(patient = patient, finding = f$finding,
                 in_diagnosis = any(hits$condition == conditions[1]),
                 in_relapse = any(hits$condition == conditions[2]),
                 max_tools = if (nrow(hits) > 0) max(hits$method_count) else 0,
                 cell_pairs = paste(unique(paste(hits$source, "to", hits$target)[seq_len(nrow(hits))]), collapse = "; "))
    } else {
      hits <- changes[changes$change_category == f$type & matches_finding(changes, f$ligand, f$receptor), ]
      opposite <- changes[changes$change_category != f$type & matches_finding(changes, f$ligand, f$receptor), ]
      data.frame(patient = patient, finding = f$finding,
                 same_change = nrow(hits) > 0,
                 opposite_change = nrow(opposite) > 0,
                 max_tools = if (nrow(hits) > 0) max(hits$n_tools) else 0,
                 cell_pairs = paste(unique(paste(hits$source, "to", hits$target)[seq_len(nrow(hits))]), collapse = "; "))
    }
  }))
}))
save_table(patient_results, "05_paml_patient_results")

# one line per finding
finding_summary <- patient_results %>%
  group_by(finding) %>%
  summarise(patients = n(),
            supported = sum(if (all(is.na(same_change))) in_diagnosis | in_relapse else same_change, na.rm = TRUE),
            in_both_conditions = sum(in_diagnosis & in_relapse, na.rm = TRUE),
            opposite_change = sum(opposite_change, na.rm = TRUE),
            .groups = "drop") %>%
  left_join(findings %>% select(finding, type), by = "finding") %>%
  mutate(finding = factor(finding, levels = findings$finding)) %>%
  arrange(finding)
save_table(finding_summary, "05_paml_finding_summary")
print(finding_summary)

# changes found in several patients that were not in the cohort-level list
all_changes <- bind_rows(lapply(finished_patients, function(patient) {
  changes <- read.csv(file.path(runs_folder, patient, "results", "comparison", "consensus_condition_changes.csv"), stringsAsFactors = FALSE)
  if (nrow(changes) == 0) return(NULL)
  changes %>% mutate(patient = patient)
}))
if (!is.null(all_changes) && nrow(all_changes) > 0) {
  recurring_changes <- all_changes %>%
    group_by(change_category, ligand_key, receptor_key) %>%
    summarise(patients = n_distinct(patient), cell_pairs = paste(unique(paste(source, "to", target)), collapse = "; "), .groups = "drop") %>%
    arrange(desc(patients))
  save_table(recurring_changes, "05_paml_recurring_changes")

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
  save_table(direction, "05_paml_change_direction")
  cat("\nChanges that go the same way in most patients:\n")
  print(head(direction, 10))
  cat("\nChanges found in the most patients:\n")
  print(head(recurring_changes, 15))
}

# plot how many patients support each finding
plot_data <- finding_summary %>% mutate(label = paste0(supported, "/", patients))
finding_plot <- ggplot(plot_data, aes(x = finding, y = supported / patients, fill = type)) + geom_col(width = 0.7) + geom_text(aes(label = label), vjust = -0.4, size = 3.5) + scale_fill_manual(values = c(Overlap = "#55A868", change_colours)) + coord_cartesian(ylim = c(0, 1.05)) + theme_classic() + theme(axis.text.x = element_text(angle = 30, hjust = 1)) + labs(title = "Cohort findings checked in each patient", x = NULL, y = "Share of patients", fill = NULL)
save_plot(finding_plot, "05_paml_patients", width = 8, height = 4.5)
