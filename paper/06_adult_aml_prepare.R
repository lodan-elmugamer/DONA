# ============================================================
# Script: 06_adult_aml_prepare.R
#
# Purpose:
# This script downloads the adult AML dataset (van Galen et al.
# 2019, GSE116256) and builds one Seurat object per patient from
# their diagnosis sample.
#
# These patients are a second cohort for the reproducibility
# benchmark in 08, which compares one patient with another, so
# only the diagnosis sample is needed. Pairing diagnosis with an
# on-treatment sample was tried first and left only 3 usable
# patients, because a marrow after induction chemotherapy holds
# very few blasts.
#
# The samples are small and hold few healthy lymphocytes, so the
# malignant subtypes are pooled into one group and the two T
# cell groups are joined. Every patient is cut down to the same
# cell groups so that patients can be compared.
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

# cell groups
# van Galen marks malignant cells with a -like suffix (HSC-like, GMP-like and so on)
malignant_pattern <- "-like$"
pool_malignant <- TRUE        # treat the malignant subtypes as one group
group_renaming <- c(CTL = "T") # cytotoxic T cells joined with the other T cells
normal_groups <- c("T", "NK", "B")
core_groups <- c("Malignant", "T", "NK") # every patient is cut down to these groups
min_cells <- 10               # a patient needs this many cells in every core group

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
# Part 2: read the annotations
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

is_malignant_group <- function(x) grepl(malignant_pattern, x) | x == "Malignant"

# cells of one sample, with the cell groups we use
read_annotation <- function(sample_name) {
  annotation_file <- sample_files$path[sample_files$sample == sample_name & sample_files$kind == "anno"]
  if (length(annotation_file) != 1) return(NULL)
  annotation <- read.delim(gzfile(annotation_file), stringsAsFactors = FALSE, check.names = FALSE)
  celltype_column <- find_celltype_column(annotation)
  cell_column <- if ("Cell" %in% colnames(annotation)) "Cell" else colnames(annotation)[1]

  group <- as.character(annotation[[celltype_column]])
  malignant <- grepl(malignant_pattern, group)
  if (pool_malignant) group[malignant] <- "Malignant"
  renamed <- group %in% names(group_renaming)
  group[renamed] <- unname(group_renaming[group[renamed]])

  out <- data.frame(cell = annotation[[cell_column]], group = group, stringsAsFactors = FALSE)
  out[malignant | out$group %in% normal_groups, , drop = FALSE]
}

# read the annotation of every AML sample once
annotations <- lapply(unique(sample_files$sample), read_annotation)
names(annotations) <- unique(sample_files$sample)
annotations <- annotations[!sapply(annotations, is.null)]

# ------------------------------------------------------------
# Part 3: choose the diagnosis sample of every patient
# ------------------------------------------------------------

samples <- unique(sample_files[, c("patient", "sample", "timepoint")])
samples <- samples[samples$timepoint == diagnosis_label & samples$sample %in% names(annotations), , drop = FALSE]
cat("Patients with a diagnosis sample:", nrow(samples), "\n")

# cell counts of every patient, including the ones that end up too small
all_counts <- bind_rows(lapply(seq_len(nrow(samples)), function(i) {
  annotations[[samples$sample[i]]] %>% count(group) %>% mutate(patient = samples$patient[i])
}))
save_table(all_counts, "06_adult_aml_all_cell_counts")

# how many patients a given set of cell groups would leave
patients_with_groups <- function(groups) {
  enough <- all_counts %>% filter(group %in% groups, n >= min_cells) %>% count(patient)
  enough$patient[enough$n == length(groups)]
}
cat("\nPatients left by different cell group sets:\n")
for (groups in list(c("Malignant", "T"), c("Malignant", "T", "NK"), c("Malignant", "T", "NK", "B"))) {
  cat("  ", paste(groups, collapse = " + "), ":", length(patients_with_groups(groups)), "patients\n")
}

usable_patients <- patients_with_groups(core_groups)
cat("\nUsing", paste(core_groups, collapse = " + "), "-", length(usable_patients), "patients\n")
skipped <- setdiff(samples$patient, usable_patients)
if (length(skipped) > 0) cat("Too few cells, skipped:", paste(skipped, collapse = ", "), "\n")
samples <- samples[samples$patient %in% usable_patients, , drop = FALSE]
save_table(samples, "06_adult_aml_samples")

# ------------------------------------------------------------
# Part 4: build one object per patient
# ------------------------------------------------------------

patient_file <- function(patient) file.path(patients_folder, paste0(patient, ".rds"))

# read one sample into a Seurat object, keeping the core cell groups
read_sample <- function(sample_name, groups) {
  expression_file <- sample_files$path[sample_files$sample == sample_name & sample_files$kind == "expression"]
  annotation <- annotations[[sample_name]]
  annotation <- annotation[annotation$group %in% groups, , drop = FALSE]
  counts <- read.delim(gzfile(expression_file), row.names = 1, stringsAsFactors = FALSE, check.names = FALSE)
  keep <- intersect(annotation$cell, colnames(counts))
  if (length(keep) == 0) stop("Cell names in the annotation and expression files of ", sample_name, " do not match.")
  annotation <- annotation[match(keep, annotation$cell), , drop = FALSE]

  seurat_object <- CreateSeuratObject(counts = as.matrix(counts[, keep, drop = FALSE]), project = sample_name)
  seurat_object$cell_group <- annotation$group
  seurat_object$sample <- sample_name
  NormalizeData(seurat_object, verbose = FALSE)
}

for (i in seq_len(nrow(samples))) {
  patient <- samples$patient[i]
  if (file.exists(patient_file(patient))) {
    cat("Already built:", patient, "\n")
    next
  }
  seurat_object <- read_sample(samples$sample[i], core_groups)
  saveRDS(seurat_object, patient_file(patient))
  cat("Built", patient, ":", ncol(seurat_object), "cells\n")
}

# ------------------------------------------------------------
# Part 5: report
# ------------------------------------------------------------

cell_counts <- all_counts %>% filter(patient %in% samples$patient, group %in% core_groups)
if (nrow(cell_counts) == 0) stop("No patient objects were built. Check the report above.")
save_table(cell_counts, "06_adult_aml_cell_counts")

cat("\nPatients ready to run:", length(unique(cell_counts$patient)), "\n")
cat("\nCell groups used, with the number of patients and cells:\n")
print(cell_counts %>% group_by(group) %>% summarise(patients = n_distinct(patient), cells = sum(n), .groups = "drop") %>% arrange(desc(cells)), n = 50)
cat("\nSmallest group per patient:\n")
print(cell_counts %>% group_by(patient) %>% summarise(groups = n_distinct(group), smallest = min(n), total = sum(n), .groups = "drop") %>% arrange(smallest), n = 50)
cat("\nIf these cell groups look right, run 07_adult_aml_patients.R\n")
