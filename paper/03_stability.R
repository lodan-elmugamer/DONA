# ============================================================
# Script: 03_stability.R
#
# Purpose:
# This script reruns DONA on random subsets of the PBMC3K cells
# (80% and 50%, three times each) and checks how much of each
# tool's full-data result is found again. A reliable method
# should give similar answers with fewer cells.
#
# Runs that already finished are skipped, so the script can be
# stopped and started again.
#
# Output:
# Subsample runs, table and figure saved to:
# the folder set in paper_config.R
# ============================================================

# load paper settings
source("paper_config.R")

# dataset settings
dataset <- "PBMC3K"
celltype_column <- "seurat_annotations"
fractions <- c(0.8, 0.5)
replicates <- 3

# set folders
runs_folder <- file.path(paper_output, "stability_runs")
dir.create(runs_folder, recursive = TRUE, showWarnings = FALSE)

# load full Seurat object
seurat_object <- readRDS(path.expand(seurat_files[[dataset]]))

# ------------------------------------------------------------
# Part 1: run DONA on each subsample
# ------------------------------------------------------------

for (fraction in fractions) {
  for (replicate in seq_len(replicates)) {
    run_name <- paste0("frac", round(100 * fraction), "_rep", replicate)
    run_folder <- file.path(runs_folder, run_name)
    project_folder <- file.path(run_folder, "analysis")
    run_results <- file.path(run_folder, "results")

    # skip runs that already finished
    if (file.exists(file.path(run_results, "comparison", "all_tools_ranked_interactions_long.csv"))) {
      cat("Already done:", run_name, "\n")
      next
    }
    cat("\nRunning:", run_name, "\n")

    # keep the same fraction of cells from every cell group
    set.seed(1000 * fraction + replicate)
    cells_by_group <- split(colnames(seurat_object), seurat_object@meta.data[[celltype_column]])
    kept_cells <- unlist(lapply(cells_by_group, function(cells) sample(cells, max(1, round(fraction * length(cells))))))
    subsample_file <- file.path(run_folder, "subsample.rds")
    dir.create(run_folder, recursive = TRUE, showWarnings = FALSE)
    saveRDS(subset(seurat_object, cells = kept_cells), subsample_file)

    # copy the pipeline and point its config.R to the subsample
    dona_copy_pipeline(project_folder, overwrite = TRUE)
    config_file <- file.path(project_folder, "config.R")
    config <- readLines(config_file)
    config <- sub("^seurat_file <- .*", paste0('seurat_file <- "', subsample_file, '"'), config)
    config <- sub("^results_folder <- .*", paste0('results_folder <- "', run_results, '"'), config)
    config <- sub("^celltype_column <- .*", paste0('celltype_column <- "', celltype_column, '"'), config)
    writeLines(config, config_file)

    dona_run_all(project_folder, venv = path.expand(cellphonedb_venv))
  }
}

# ------------------------------------------------------------
# Part 2: compare each subsample with the full-data result
# ------------------------------------------------------------

# one text label per interaction, e.g. "B | NK | HLA-E | KLRC1_KLRD1"
interaction_label <- function(data) paste(data$source, data$target, data$ligand_key, data$receptor_key, sep = " | ")

# top interactions of one tool
top_interactions <- function(ranked, method_name, n) {
  ranked %>% filter(method == method_name, !is.na(ligand_key), !is.na(receptor_key)) %>% arrange(rank) %>% interaction_label() %>% unique() %>% head(n)
}

# interactions DONA counts as consensus (eligible overlaps)
consensus_interactions <- function(ranked) {
  overlaps <- dona_find_overlaps(ranked, min_tools = 2)
  interaction_label(overlaps[overlaps$eligible, ])
}

# share of interactions found in both lists (Jaccard index)
jaccard <- function(a, b) length(intersect(a, b)) / length(union(a, b))

# full-data result
full_ranked <- read_comparison(results_folders[[dataset]], "all_tools_ranked_interactions_long.csv")
full_consensus <- consensus_interactions(full_ranked)
n_top <- length(full_consensus)
methods <- sort(unique(full_ranked$method))
cat("Comparing the top", n_top, "interactions of each tool with the", n_top, "consensus interactions\n")

# compare every finished subsample run
stability <- bind_rows(lapply(list.dirs(runs_folder, recursive = FALSE), function(run_folder) {
  ranked_file <- file.path(run_folder, "results", "comparison", "all_tools_ranked_interactions_long.csv")
  if (!file.exists(ranked_file)) return(NULL)
  ranked <- read.csv(ranked_file, stringsAsFactors = FALSE, check.names = FALSE)
  fraction <- as.numeric(sub("^frac([0-9]+)_.*", "\\1", basename(run_folder))) / 100
  tool_scores <- data.frame(method = methods, jaccard = sapply(methods, function(m) jaccard(top_interactions(full_ranked, m, n_top), top_interactions(ranked, m, n_top))))
  consensus_score <- data.frame(method = "DONA consensus", jaccard = jaccard(full_consensus, consensus_interactions(ranked)))
  bind_rows(tool_scores, consensus_score) %>% mutate(fraction = fraction, run = basename(run_folder))
}))
save_table(stability, "03_stability")
print(stability %>% group_by(method, fraction) %>% summarise(mean_jaccard = mean(jaccard), .groups = "drop"))

# plot agreement with the full-data result
stability <- stability %>% mutate(cells = factor(paste0(round(100 * fraction), "% of cells"), levels = paste0(sort(unique(round(100 * fraction)), decreasing = TRUE), "% of cells")), method = factor(method, levels = c(methods, "DONA consensus")))

stability_plot <- ggplot(stability, aes(x = method, y = jaccard, colour = method)) + geom_point(size = 2.5, position = position_jitter(width = 0.1, height = 0, seed = 1)) + stat_summary(fun = mean, geom = "crossbar", width = 0.5, colour = "black", linewidth = 0.3) + facet_wrap(~cells) + scale_colour_manual(values = tool_colours, guide = "none") + coord_cartesian(ylim = c(0, 1)) + theme_classic() + theme(axis.text.x = element_text(angle = 30, hjust = 1)) + labs(title = "How stable are results when cells are subsampled?", x = NULL, y = "Agreement with full-data result (Jaccard)")
save_plot(stability_plot, "03_stability", width = 8, height = 4.5)
