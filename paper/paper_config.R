# ============================================================
# Paper analysis configuration
#
# Edit the paths below before running the paper scripts.
# Run the scripts from the paper folder.
# ============================================================

# load packages
library(DONA)
library(dplyr)
library(ggplot2)

# finished DONA runs (the results_folder of each analysis)
# runs that are not there yet are skipped by the scripts that loop over them
results_folders <- c(PBMC3K = "~/Desktop/DONA_test/results",
                     IFNB = "~/Desktop/DONA_ifnb/results",
                     pAML = "~/Desktop/DONA_pAML/results",
                     "Adult AML, healthy vs AML" = "~/Desktop/DONA_adult_aml/results_healthy",
                     "Adult AML, on treatment" = "~/Desktop/DONA_adult_aml/results_treatment")

# Seurat objects used for those runs
seurat_files <- c(PBMC3K = "~/Desktop/DONA_test/pbmc3k.rds",
                  IFNB = "~/Desktop/DONA_ifnb/ifnb.rds")

# paediatric AML object (Lambo et al. 2023), used by 05_paml_patients.R
paml_file <- "~/Desktop/DONA_pAML/pAML.rds"

# folder for the adult AML dataset (van Galen et al. 2019, GSE116256)
# 06_adult_aml_prepare.R downloads the data here, 07 runs DONA on it
adult_aml_folder <- "~/Desktop/DONA_adult_aml"

# pooled paediatric AML run built by 08_paml_pooled_run.R
paml_results <- "~/Desktop/DONA_pAML/results"
paml_pooled_file <- "~/Desktop/DONA_pAML/paml_pooled.rds"

# Python environment with CellPhoneDB (used by 03_stability.R and 05_paml_patients.R)
cellphonedb_venv <- "~/Desktop/DONA_test/cpdb-venv"

# main output folder
paper_output <- path.expand("~/Desktop/DONA_paper_results")
dir.create(paper_output, recursive = TRUE, showWarnings = FALSE)

# colours for each tool
tool_colours <- c(CellChat = "#4C72B0", CellPhoneDB = "#DD8452", LIANA = "#55A868",
                  SingleCellSignalR = "#C44E52", "DONA consensus" = "#333333")
change_colours <- c(Appears = "#C44E52", Disappears = "#4C72B0")

# save a plot as png and pdf
save_plot <- function(plot, name, width = 7, height = 5) {
  ggsave(file.path(paper_output, paste0(name, ".png")), plot = plot, width = width, height = height, dpi = 300)
  ggsave(file.path(paper_output, paste0(name, ".pdf")), plot = plot, width = width, height = height)
}

# save a table as csv
save_table <- function(table, name) {
  write.csv(table, file.path(paper_output, paste0(name, ".csv")), row.names = FALSE)
}

# read a file from the comparison folder of a DONA run
read_comparison <- function(results_folder, file_name) {
  file_path <- file.path(path.expand(results_folder), "comparison", file_name)
  if (!file.exists(file_path)) stop("Could not find: ", file_path, ". Run DONA on this dataset first.")
  read.csv(file_path, stringsAsFactors = FALSE, check.names = FALSE)
}

# mean expression of genes in each cell group and condition
# (normalised values, back-transformed from the log scale)
group_means <- function(seurat_object, genes, celltype_column, condition_column) {
  expression <- SeuratObject::LayerData(seurat_object, layer = "data")
  genes <- intersect(genes, rownames(expression))
  groups <- paste(seurat_object@meta.data[[celltype_column]], seurat_object@meta.data[[condition_column]], sep = " | ")
  means <- sapply(unique(groups), function(group) Matrix::rowMeans(expm1(expression[genes, groups == group, drop = FALSE])))
  matrix(means, nrow = length(genes), dimnames = list(genes, unique(groups)))
}
