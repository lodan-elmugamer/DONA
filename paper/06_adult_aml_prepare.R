# ============================================================
# Script: 06_adult_aml_prepare.R
#
# Purpose:
# This script downloads the adult AML dataset (van Galen et al.
# 2019, GSE116256) and builds two comparisons from it:
#
# 1. healthy    healthy donor marrow against AML at diagnosis.
#               The leukaemic cells are compared with the
#               healthy cells of the same hierarchy position,
#               so the full range of cell groups is available.
# 2. treatment  diagnosis against on-treatment, for patients
#               who have both. A marrow during treatment holds
#               few blasts, so this one is small.
#
# A marrow at diagnosis and a marrow during treatment hold very
# different numbers of each cell group, and tools report more
# interactions when they have more cells, so each group is cut
# down to the same number of cells in both conditions.
#
# Everything that is read is kept in one object, so the script
# can be stopped and started again without reading the sample
# files twice.
#
# Output:
# One object per comparison and cell count tables saved to:
# the folder set in paper_config.R
# ============================================================

# load paper settings
source("paper_config.R")
library(Seurat)

# dataset settings
geo_url <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE116nnn/GSE116256/suppl/GSE116256_RAW.tar"
diagnosis_label <- "D0"        # timepoint that marks the diagnosis sample
healthy_pattern <- "^BM"       # healthy donor samples are named BM1, BM2 and so on
patient_pattern <- "^AML"      # AML patient samples are named AML1012, AML210A and so on
# anything matching neither is a cell line (MUTZ3, OCI-AML3) and is left out

# cell groups
# van Galen marks malignant cells with a -like suffix (HSC-like, GMP-like and so on)
malignant_pattern <- "-like$"
group_renaming <- c(CTL = "T") # cytotoxic T cells joined with the other T cells
lymphoid_groups <- c("T", "NK", "B", "Plasma")
min_cells <- 50                # cells a group needs in each condition, all patients together
balance_conditions <- TRUE     # use the same number of cells per group in both conditions
balance_seed <- 123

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
sample_files$donor <- sub("-.*$", "", sample_files$sample)
sample_files$timepoint <- ifelse(grepl("-", sample_files$sample), sub("^[^-]*-", "", sample_files$sample), "")
sample_files$is_aml <- grepl(patient_pattern, sample_files$donor)
sample_files$is_healthy <- grepl(healthy_pattern, sample_files$donor)

samples <- unique(sample_files[, c("sample", "donor", "timepoint", "is_aml", "is_healthy")])
cat("Samples found:", nrow(samples), "-", sum(samples$is_aml), "from AML patients and", sum(samples$is_healthy), "from healthy donors\n")
cat("Healthy donor samples:", paste(samples$sample[samples$is_healthy], collapse = ", "), "\n")
left_out <- samples$sample[!samples$is_aml & !samples$is_healthy]
if (length(left_out) > 0) cat("Not a patient or a healthy donor, left out:", paste(left_out, collapse = ", "), "\n")

# ------------------------------------------------------------
# Part 2: read everything into one object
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

# read one sample, keeping the cell group and whether the cell is malignant
read_sample <- function(sample_name) {
  annotation_file <- sample_files$path[sample_files$sample == sample_name & sample_files$kind == "anno"]
  expression_file <- sample_files$path[sample_files$sample == sample_name & sample_files$kind == "expression"]
  if (length(annotation_file) != 1 || length(expression_file) != 1) return(NULL)

  annotation <- read.delim(gzfile(annotation_file), stringsAsFactors = FALSE, check.names = FALSE)
  celltype_column <- find_celltype_column(annotation)
  cell_column <- if ("Cell" %in% colnames(annotation)) "Cell" else colnames(annotation)[1]
  group <- as.character(annotation[[celltype_column]])
  malignant <- grepl(malignant_pattern, group)
  group <- sub(malignant_pattern, "", group)
  renamed <- group %in% names(group_renaming)
  group[renamed] <- unname(group_renaming[group[renamed]])

  counts <- read.delim(gzfile(expression_file), row.names = 1, stringsAsFactors = FALSE, check.names = FALSE)
  keep <- intersect(annotation[[cell_column]], colnames(counts))
  if (length(keep) == 0) stop("Cell names in the annotation and expression files of ", sample_name, " do not match.")
  index <- match(keep, annotation[[cell_column]])

  seurat_object <- CreateSeuratObject(counts = as.matrix(counts[, keep, drop = FALSE]), project = sample_name)
  seurat_object$cell_group <- group[index]
  seurat_object$malignant <- malignant[index]
  seurat_object$sample <- sample_name
  seurat_object$donor <- samples$donor[samples$sample == sample_name]
  seurat_object$timepoint <- samples$timepoint[samples$sample == sample_name]
  seurat_object$is_aml <- samples$is_aml[samples$sample == sample_name]
  seurat_object$is_healthy <- samples$is_healthy[samples$sample == sample_name]
  RenameCells(seurat_object, add.cell.id = sample_name)
}

all_object_file <- file.path(data_folder, "adult_all.rds")
if (file.exists(all_object_file)) {
  cat("Reading the object built earlier\n")
  all_cells <- readRDS(all_object_file)
} else {
  objects <- lapply(samples$sample, function(sample_name) {
    cat("Reading", sample_name, "\n")
    read_sample(sample_name)
  })
  objects <- objects[!sapply(objects, is.null)]
  all_cells <- JoinLayers(merge(objects[[1]], objects[-1]))
  all_cells <- NormalizeData(all_cells, verbose = FALSE)
  saveRDS(all_cells, all_object_file)
}
cat("Cells read:", ncol(all_cells), "\n")

# ------------------------------------------------------------
# Part 3: build one object per comparison
# ------------------------------------------------------------

# keep groups with enough cells in both conditions, then cut each
# group down to the same number of cells in both
finish_comparison <- function(cells, name) {
  counts <- cells@meta.data %>% count(cell_group, condition)
  kept_groups <- counts %>% group_by(cell_group) %>% summarise(n_conditions = sum(n >= min_cells), .groups = "drop") %>% filter(n_conditions == 2) %>% pull(cell_group)
  dropped <- setdiff(unique(cells$cell_group), kept_groups)
  if (length(dropped) > 0) cat("  too few cells, dropped:", paste(dropped, collapse = ", "), "\n")
  if (length(kept_groups) < 2) {
    cat("  not enough cell groups, skipping this comparison\n")
    return(invisible(NULL))
  }
  keep_cells <- colnames(cells)[cells$cell_group %in% kept_groups]

  if (balance_conditions) {
    set.seed(balance_seed)
    metadata <- cells@meta.data[keep_cells, , drop = FALSE]
    metadata$cell <- rownames(metadata)
    keep_cells <- unlist(lapply(split(metadata, metadata$cell_group), function(group_cells) {
      per_condition <- split(group_cells$cell, group_cells$condition)
      n <- min(lengths(per_condition))
      unlist(lapply(per_condition, function(cells) sample(cells, n)))
    }), use.names = FALSE)
  }

  cells <- subset(cells, cells = keep_cells)
  saveRDS(cells, file.path(data_folder, paste0("adult_", name, ".rds")))
  cell_counts <- cells@meta.data %>% count(cell_group, condition)
  save_table(cell_counts, paste0("06_adult_", name, "_cell_counts"))
  cat("  ", ncol(cells), "cells,", length(kept_groups), "cell groups, from", length(unique(cells$donor)), "donors\n")
  print(cell_counts %>% tidyr::pivot_wider(names_from = condition, values_from = n, values_fill = 0), n = 30)
  invisible(cells)
}

# comparison 1: healthy donor marrow against AML at diagnosis
# in the AML samples the leukaemic cells are used for the myeloid groups, so
# that normal and leukaemic cells of the same hierarchy position are compared.
# lymphocytes are not leukaemic in AML and are used as they are.
cat("\nhealthy: healthy donors against AML at diagnosis\n")
healthy_cells <- colnames(all_cells)[grepl(healthy_pattern, all_cells$donor)]
aml_diagnosis <- colnames(all_cells)[grepl(patient_pattern, all_cells$donor) & all_cells$timepoint == diagnosis_label &
                                       (all_cells$malignant | all_cells$cell_group %in% lymphoid_groups)]
healthy_comparison <- subset(all_cells, cells = c(healthy_cells, aml_diagnosis))
healthy_comparison$condition <- ifelse(grepl(healthy_pattern, healthy_comparison$donor), "Healthy", "AML")
cat("  healthy donors:", paste(sort(unique(healthy_comparison$sample[healthy_comparison$condition == "Healthy"])), collapse = ", "), "\n")
cat("  AML patients:", length(unique(healthy_comparison$donor[healthy_comparison$condition == "AML"])), "\n")
finish_comparison(healthy_comparison, "healthy")
rm(healthy_comparison); invisible(gc())

# comparison 2: diagnosis against on-treatment, for patients with both
# the malignant subtypes are pooled here because a marrow during treatment
# holds too few blasts to split them
cat("\ntreatment: diagnosis against on-treatment\n")
aml_samples <- samples[samples$is_aml, , drop = FALSE]
paired <- bind_rows(lapply(split(aml_samples, aml_samples$donor), function(rows) {
  diagnosis <- rows$sample[rows$timepoint == diagnosis_label]
  treated <- rows$sample[rows$timepoint != diagnosis_label]
  if (length(diagnosis) != 1 || length(treated) == 0) return(NULL)
  cell_counts <- sapply(treated, function(s) sum(all_cells$sample == s))
  data.frame(donor = rows$donor[1], diagnosis_sample = diagnosis, treated_sample = treated[which.max(cell_counts)], stringsAsFactors = FALSE)
}))
cat("  patients with both samples:", nrow(paired), "\n")
save_table(paired, "06_adult_treatment_samples")

treatment_cells <- colnames(all_cells)[all_cells$sample %in% c(paired$diagnosis_sample, paired$treated_sample) &
                                         (all_cells$malignant | all_cells$cell_group %in% lymphoid_groups)]
treatment_comparison <- subset(all_cells, cells = treatment_cells)
treatment_comparison$condition <- ifelse(treatment_comparison$sample %in% paired$diagnosis_sample, "Diagnosis", "OnTreatment")
# the malignant subtypes become one group
treatment_comparison$cell_group <- ifelse(treatment_comparison$malignant, "Malignant", treatment_comparison$cell_group)
finish_comparison(treatment_comparison, "treatment")

cat("\nIf this looks right, run 07_adult_aml_run.R\n")
