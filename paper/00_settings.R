# ============================================================
# Settings shared by the paper analysis scripts
#
# Edit the paths below to match your computer, then run the
# numbered scripts from this folder, e.g. source("01_consensus_changes.R").
# ============================================================

suppressPackageStartupMessages({
  library(DONA)
  library(ggplot2)
})

# finished DONA runs (folders set as results_folder in each config.R)
results_folders <- c(
  PBMC3K = "~/Desktop/DONA_test/results",
  IFNB = "~/Desktop/DONA_ifnb/results"
)

# Seurat objects used for those runs
seurat_files <- c(
  PBMC3K = "~/Desktop/DONA_test/pbmc3k.rds",
  IFNB = "~/Desktop/DONA_ifnb/ifnb.rds"
)

# Python environment with CellPhoneDB (used by the stability script)
cellphonedb_venv <- "~/Desktop/DONA_test/cpdb-venv"

# where tables and figures are written
paper_output <- "~/Desktop/DONA_paper_results"
dir.create(path.expand(paper_output), recursive = TRUE, showWarnings = FALSE)

tool_colours <- c(CellChat = "#4C72B0", CellPhoneDB = "#DD8452", LIANA = "#55A868",
                  SingleCellSignalR = "#C44E52", "DONA consensus" = "#333333")

read_comparison <- function(results_folder, file) {
  path <- file.path(path.expand(results_folder), "comparison", file)
  if (!file.exists(path)) stop("Not found: ", path, "\nRun DONA on this dataset first.")
  read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}

save_plot <- function(plot, name, width = 7, height = 5) {
  for (ext in c("png", "pdf")) {
    ggsave(file.path(path.expand(paper_output), paste0(name, ".", ext)), plot, width = width, height = height, dpi = 300)
  }
  message("Saved ", name, " (.png and .pdf) in ", paper_output)
}

save_table <- function(x, name) {
  write.csv(x, file.path(path.expand(paper_output), paste0(name, ".csv")), row.names = FALSE)
  message("Saved ", name, ".csv")
}

# mean expression (on the normalised, non-log scale) of genes in each cell group and condition
group_means <- function(seurat_object, genes, celltype_column, condition_column = NULL) {
  assay <- SeuratObject::DefaultAssay(seurat_object)
  data <- tryCatch(SeuratObject::LayerData(seurat_object, assay = assay, layer = "data"),
                   error = function(e) SeuratObject::GetAssayData(seurat_object, assay = assay, slot = "data"))
  genes <- intersect(genes, rownames(data))
  meta <- seurat_object@meta.data
  group <- as.character(meta[[celltype_column]])
  if (!is.null(condition_column)) group <- paste(group, as.character(meta[[condition_column]]), sep = "\r")
  keep <- !is.na(meta[[celltype_column]])
  data <- data[genes, keep, drop = FALSE]
  group <- factor(group[keep])
  design <- Matrix::sparse.model.matrix(~ 0 + group)
  colnames(design) <- levels(group)
  sums <- as.matrix(expm1(data) %*% design)
  sweep(sums, 2, as.numeric(table(group)), "/")
}
