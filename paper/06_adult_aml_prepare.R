# ============================================================
# Script: 06_adult_aml_prepare.R
#
# Purpose:
# This script downloads the adult AML dataset (van Galen et al.
# 2019, GSE116256) and builds one object holding the diagnosis
# and on-treatment samples of every patient who has both.
#
# This is a second two-condition dataset, so the condition
# changes DONA reports can be checked the same way as in
# 01_consensus_changes.R.
#
# The samples are small and hold few healthy lymphocytes, so the
# malignant subtypes are pooled into one group and the two T
# cell groups are joined.
#
# A marrow at diagnosis is full of blasts and a marrow during
# treatment is not, so the two conditions hold very different
# numbers of each cell group. Tools report more interactions
# when they have more cells, so each group is cut down to the
# same number of cells in both conditions.
#
# The download is kept, so the script can be stopped and
# started again.
#
# Output:
# One Seurat object and a cell count table saved to:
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
min_cells <- 50               # cells a group needs in each condition, counting all patients together
balance_conditions <- TRUE    # use the same number of cells per group in both conditions
pipeline_seed_for_balancing <- 123

# set folders
data_folder <- path.expand(adult_aml_folder)
raw_folder <- file.path(data_folder, "raw")
dir.create(raw_folder, recursive = TRUE, showWarnings = FALSE)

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

annotations <- lapply(unique(sample_files$sample), read_annotation)
names(annotations) <- unique(sample_files$sample)
annotations <- annotations[!sapply(annotations, is.null)]

# ------------------------------------------------------------
# Part 3: choose the paired samples
# ------------------------------------------------------------

# each patient needs a diagnosis sample and one on-treatment sample
# when there are several on-treatment samples, the one with the most cells is used
timepoints <- unique(sample_files[, c("patient", "sample", "timepoint")])
timepoints <- timepoints[timepoints$sample %in% names(annotations), , drop = FALSE]
timepoints$cells <- sapply(timepoints$sample, function(s) nrow(annotations[[s]]))

paired <- bind_rows(lapply(split(timepoints, timepoints$patient), function(rows) {
  diagnosis <- rows[rows$timepoint == diagnosis_label, , drop = FALSE]
  treated <- rows[rows$timepoint != diagnosis_label, , drop = FALSE]
  if (nrow(diagnosis) != 1 || nrow(treated) == 0) return(NULL)
  treated <- treated[which.max(treated$cells), ]
  data.frame(patient = rows$patient[1], diagnosis_sample = diagnosis$sample, treated_sample = treated$sample,
             treated_timepoint = treated$timepoint, stringsAsFactors = FALSE)
}))
cat("Patients with a diagnosis and an on-treatment sample:", nrow(paired), "\n")
save_table(paired, "06_adult_aml_samples")

# ------------------------------------------------------------
# Part 4: build one object holding both conditions
# ------------------------------------------------------------

full_object_file <- file.path(data_folder, "adult_aml_all.rds")  # every cell that was read
object_file <- file.path(data_folder, "adult_aml.rds")            # the object DONA is run on

# read one sample into a Seurat object
read_sample <- function(sample_name, condition, patient) {
  expression_file <- sample_files$path[sample_files$sample == sample_name & sample_files$kind == "expression"]
  annotation <- annotations[[sample_name]]
  counts <- read.delim(gzfile(expression_file), row.names = 1, stringsAsFactors = FALSE, check.names = FALSE)
  keep <- intersect(annotation$cell, colnames(counts))
  if (length(keep) == 0) stop("Cell names in the annotation and expression files of ", sample_name, " do not match.")
  annotation <- annotation[match(keep, annotation$cell), , drop = FALSE]

  seurat_object <- CreateSeuratObject(counts = as.matrix(counts[, keep, drop = FALSE]), project = sample_name)
  seurat_object$cell_group <- annotation$group
  seurat_object$condition <- condition
  seurat_object$patient <- patient
  seurat_object$sample <- sample_name
  RenameCells(seurat_object, add.cell.id = sample_name)
}

if (file.exists(full_object_file)) {
  cat("Reading the object built earlier\n")
  combined <- readRDS(full_object_file)
} else {
  samples <- bind_rows(data.frame(sample = paired$diagnosis_sample, condition = "Diagnosis", patient = paired$patient, stringsAsFactors = FALSE),
                       data.frame(sample = paired$treated_sample, condition = "OnTreatment", patient = paired$patient, stringsAsFactors = FALSE))
  objects <- lapply(seq_len(nrow(samples)), function(i) {
    cat("Reading", samples$sample[i], "\n")
    read_sample(samples$sample[i], samples$condition[i], samples$patient[i])
  })
  combined <- JoinLayers(merge(objects[[1]], objects[-1]))
  combined <- NormalizeData(combined, verbose = FALSE)
  saveRDS(combined, full_object_file)
}

# keep cell groups with enough cells in both conditions, counting all patients together
counts <- combined@meta.data %>% count(cell_group, condition)
kept_groups <- counts %>% group_by(cell_group) %>% summarise(n_conditions = sum(n >= min_cells), .groups = "drop") %>% filter(n_conditions == 2) %>% pull(cell_group)
dropped <- setdiff(unique(combined$cell_group), kept_groups)
if (length(dropped) > 0) cat("Too few cells, dropped:", paste(dropped, collapse = ", "), "\n")
keep_cells <- colnames(combined)[combined$cell_group %in% kept_groups]

# cut each group down to the same number of cells in both conditions
if (balance_conditions) {
  set.seed(pipeline_seed_for_balancing)
  metadata <- combined@meta.data[keep_cells, , drop = FALSE]
  metadata$cell <- rownames(metadata)
  keep_cells <- unlist(lapply(split(metadata, metadata$cell_group), function(group_cells) {
    per_condition <- split(group_cells$cell, group_cells$condition)
    n <- min(lengths(per_condition))
    unlist(lapply(per_condition, function(cells) sample(cells, n)))
  }), use.names = FALSE)
  cat("Balanced to", length(keep_cells), "cells\n")
}

combined <- subset(combined, cells = keep_cells)
saveRDS(combined, object_file)

# ------------------------------------------------------------
# Part 5: report
# ------------------------------------------------------------

cell_counts <- combined@meta.data %>% count(cell_group, condition)
save_table(cell_counts, "06_adult_aml_cell_counts")

cat("\nObject built:", ncol(combined), "cells from", length(unique(combined$patient)), "patients\n")
cat("\nCells per group and condition:\n")
print(cell_counts %>% tidyr::pivot_wider(names_from = condition, values_from = n, values_fill = 0), n = 20)
cat("\nPatients contributing to each group:\n")
print(combined@meta.data %>% group_by(cell_group) %>% summarise(patients = n_distinct(patient), .groups = "drop"), n = 20)
cat("\nIf this looks right, run 07_adult_aml_run.R\n")
