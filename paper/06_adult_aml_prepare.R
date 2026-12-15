# ============================================================
# Script: 06_adult_aml_prepare.R
#
# Purpose:
# This script downloads the adult AML dataset (van Galen et al.
# 2019, GSE116256) and builds one Seurat object per patient who
# has both a diagnosis sample (D0) and an on-treatment sample.
#
# The data comes as one expression file and one annotation file
# per sample, so the script also reports which columns and cell
# groups it found. Check that report before running
# 07_adult_aml_patients.R.
#
# Downloads and patient objects are kept, so the script can be
# stopped and started again.
#
# Output:
# Patient objects, cell counts and a report saved to:
# the folder set in paper_config.R
# ============================================================

# load paper settings
source("paper_config.R")
library(Seurat)

# dataset settings
geo_url <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE116nnn/GSE116256/suppl/GSE116256_RAW.tar"
diagnosis_label <- "D0"       # timepoint that marks the diagnosis sample
malignant_pattern <- "-like$" # van Galen marks malignant cells with a -like suffix
normal_groups <- c("T", "CTL", "NK", "B")
min_cells <- 10               # a cell group needs this many cells in both samples of a patient

# set folders
data_folder <- path.expand(adult_aml_folder)
raw_folder <- file.path(data_folder, "raw")
patients_folder <- file.path(data_folder, "patients")
dir.create(raw_folder, recursive = TRUE, showWarnings = FALSE)
dir.create(patients_folder, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# Part 1: download and unpack
# ------------------------------------------------------------

tar_file <- file.path(data_folder, "GSE116256_RAW.tar")
if (!file.exists(tar_file)) {
  cat("Downloading the dataset (about 70 MB)\n")
  options(timeout = 3600)
  download.file(geo_url, tar_file, mode = "wb")
}

if (length(list.files(raw_folder, pattern = "\\.txt\\.gz$")) == 0) {
  cat("Unpacking\n")
  untar(tar_file, exdir = raw_folder)
}

# one row per sample file
sample_files <- data.frame(path = list.files(raw_folder, pattern = "\\.txt\\.gz$", full.names = TRUE), stringsAsFactors = FALSE)
sample_files$kind <- ifelse(grepl("\\.anno\\.txt\\.gz$", sample_files$path), "anno", "expression")
sample_files$sample <- sub("\\.(dem|anno)\\.txt\\.gz$", "", sub("^GSM[0-9]+_", "", basename(sample_files$path)))
sample_files$patient <- sub("-.*$", "", sample_files$sample)
sample_files$timepoint <- sub("^[^-]*-", "", sample_files$sample)

# keep AML patients only (healthy donor samples are named differently)
sample_files <- sample_files[grepl("^AML", sample_files$patient), , drop = FALSE]
cat("AML samples found:", length(unique(sample_files$sample)), "from", length(unique(sample_files$patient)), "patients\n")

# ------------------------------------------------------------
# Part 2: choose the paired samples
# ------------------------------------------------------------

# each patient needs a diagnosis sample and one on-treatment sample
# when there are several on-treatment samples, the earliest one is used
timepoints <- unique(sample_files[, c("patient", "sample", "timepoint")])
paired <- bind_rows(lapply(split(timepoints, timepoints$patient), function(rows) {
  diagnosis <- rows$sample[rows$timepoint == diagnosis_label]
  treated <- sort(rows$sample[rows$timepoint != diagnosis_label])
  if (length(diagnosis) != 1 || length(treated) == 0) return(NULL)
  data.frame(patient = rows$patient[1], diagnosis_sample = diagnosis, treated_sample = treated[1],
             treated_timepoint = rows$timepoint[rows$sample == treated[1]][1], stringsAsFactors = FALSE)
}))
cat("Patients with a diagnosis and an on-treatment sample:", nrow(paired), "\n")
save_table(paired, "06_adult_aml_samples")

# ------------------------------------------------------------
# Part 3: read one sample
# ------------------------------------------------------------

# find the column holding the cell group in an annotation table
find_celltype_column <- function(annotation) {
  known <- c("HSC", "Prog", "GMP", "ProMono", "Mono", "cDC", "pDC", "earlyEry", "lateEry", "ProB", "B", "Plasma", "T", "CTL", "NK")
  known <- c(known, paste0(known, "-like"))
  preferred <- intersect(c("CellType", "PredictionRefined", "Prediction", "cell_type"), colnames(annotation))
  if (length(preferred) > 0) return(preferred[1])
  matches <- sapply(annotation, function(values) mean(as.character(values) %in% known))
  if (max(matches) < 0.5) stop("Could not find the cell group column. Columns present: ", paste(colnames(annotation), collapse = ", "))
  names(which.max(matches))
}

# read one sample into a Seurat object, keeping the cell groups we need
read_sample <- function(sample_name, condition) {
  expression_file <- sample_files$path[sample_files$sample == sample_name & sample_files$kind == "expression"]
  annotation_file <- sample_files$path[sample_files$sample == sample_name & sample_files$kind == "anno"]
  if (length(expression_file) != 1 || length(annotation_file) != 1) return(NULL)

  annotation <- read.delim(gzfile(annotation_file), stringsAsFactors = FALSE, check.names = FALSE)
  celltype_column <- find_celltype_column(annotation)
  cell_column <- if ("Cell" %in% colnames(annotation)) "Cell" else colnames(annotation)[1]
  annotation$group <- as.character(annotation[[celltype_column]])
  annotation <- annotation[annotation$group %in% normal_groups | grepl(malignant_pattern, annotation$group), , drop = FALSE]
  if (nrow(annotation) == 0) return(NULL)

  counts <- read.delim(gzfile(expression_file), row.names = 1, stringsAsFactors = FALSE, check.names = FALSE)
  keep <- intersect(annotation[[cell_column]], colnames(counts))
  if (length(keep) == 0) stop("Cell names in the annotation and expression files of ", sample_name, " do not match.")
  annotation <- annotation[match(keep, annotation[[cell_column]]), , drop = FALSE]

  seurat_object <- CreateSeuratObject(counts = as.matrix(counts[, keep, drop = FALSE]), project = sample_name)
  seurat_object$cell_group <- annotation$group
  seurat_object$condition <- condition
  seurat_object$sample <- sample_name
  seurat_object <- NormalizeData(seurat_object, verbose = FALSE)
  RenameCells(seurat_object, add.cell.id = sample_name)
}

# ------------------------------------------------------------
# Part 4: build one object per patient
# ------------------------------------------------------------

patient_file <- function(patient) file.path(patients_folder, paste0(patient, ".rds"))
cell_counts <- list()
celltype_column_used <- NA_character_

for (i in seq_len(nrow(paired))) {
  patient <- paired$patient[i]
  if (file.exists(patient_file(patient))) {
    cat("Already built:", patient, "\n")
    counts_file <- file.path(patients_folder, paste0(patient, "_counts.csv"))
    if (file.exists(counts_file)) cell_counts[[patient]] <- read.csv(counts_file, stringsAsFactors = FALSE)
    next
  }

  diagnosis <- read_sample(paired$diagnosis_sample[i], "Diagnosis")
  treated <- read_sample(paired$treated_sample[i], "OnTreatment")
  if (is.null(diagnosis) || is.null(treated)) {
    cat("Skipping", patient, "- a sample could not be read\n")
    next
  }

  combined <- merge(diagnosis, treated)
  combined <- JoinLayers(combined)
  counts <- combined@meta.data %>% count(group = cell_group, condition)
  counts$patient <- patient
  counts <- counts[, c("patient", "group", "condition", "n")]

  # keep groups with enough cells in both samples
  usable <- counts %>% group_by(group) %>% summarise(n_conditions = sum(n >= min_cells), .groups = "drop") %>% filter(n_conditions == 2)
  kept_groups <- as.character(usable$group)
  if (!any(grepl(malignant_pattern, kept_groups)) || !any(kept_groups %in% normal_groups)) {
    cat("Skipping", patient, "- not enough malignant or normal cells\n")
    next
  }

  combined <- subset(combined, cells = colnames(combined)[combined$cell_group %in% kept_groups])
  saveRDS(combined, patient_file(patient))
  counts <- counts[as.character(counts$group) %in% kept_groups, ]
  write.csv(counts, file.path(patients_folder, paste0(patient, "_counts.csv")), row.names = FALSE)
  cell_counts[[patient]] <- counts
  cat("Built", patient, ":", ncol(combined), "cells,", length(kept_groups), "cell groups\n")
}

# ------------------------------------------------------------
# Part 5: report
# ------------------------------------------------------------

cell_counts <- bind_rows(cell_counts)
if (nrow(cell_counts) == 0) stop("No patient objects were built. Check the report above.")
save_table(cell_counts, "06_adult_aml_cell_counts")

cat("\nPatients ready to run:", length(unique(cell_counts$patient)), "\n")
cat("\nCell groups found, with the number of patients and cells:\n")
print(cell_counts %>% group_by(group) %>% summarise(patients = n_distinct(patient), cells = sum(n), .groups = "drop") %>% arrange(desc(cells)), n = 50)
cat("\nIf these cell groups look right, run 07_adult_aml_patients.R\n")
