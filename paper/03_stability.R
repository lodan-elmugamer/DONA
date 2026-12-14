# ============================================================
# Figure: stability of single tools vs DONA consensus
#
# Reruns DONA on random subsets of PBMC3K cells and measures how
# much of each method's result on the full data is recovered.
# A robust method should give similar answers on 80% or 50% of
# the cells. Runs that already finished are reused, so the script
# can be stopped and restarted.
# ============================================================

source("00_settings.R")
dataset <- "PBMC3K"
celltype_column <- "seurat_annotations"
fractions <- c(0.8, 0.5)
replicates <- 3
run_root <- file.path(path.expand(paper_output), "stability_runs")

full_results <- path.expand(results_folders[[dataset]])
seurat_object <- readRDS(path.expand(seurat_files[[dataset]]))

# 1. run DONA on each subsample
for (fraction in fractions) {
  for (rep in seq_len(replicates)) {
    run_name <- sprintf("frac%02d_rep%d", round(100 * fraction), rep)
    project <- file.path(run_root, run_name, "analysis")
    results <- file.path(run_root, run_name, "results")
    if (file.exists(file.path(results, "comparison", "all_tools_ranked_interactions_long.csv"))) {
      message("Already done: ", run_name)
      next
    }
    message("\n==== Running ", run_name, " ====")
    set.seed(1000 * fraction + rep)
    cells <- unlist(lapply(split(colnames(seurat_object), seurat_object@meta.data[[celltype_column]]), function(x) {
      sample(x, max(1, round(fraction * length(x))))
    }))
    dir.create(dirname(project), recursive = TRUE, showWarnings = FALSE)
    rds <- file.path(run_root, run_name, "subsample.rds")
    saveRDS(subset(seurat_object, cells = cells), rds)
    dona_copy_pipeline(project, overwrite = TRUE)
    cfg <- file.path(project, "config.R")
    x <- readLines(cfg)
    x <- sub("^seurat_file <- .*", paste0('seurat_file <- "', rds, '"'), x)
    x <- sub("^results_folder <- .*", paste0('results_folder <- "', results, '"'), x)
    x <- sub("^celltype_column <- .*", paste0('celltype_column <- "', celltype_column, '"'), x)
    writeLines(x, cfg)
    dona_run_all(project, venv = path.expand(cellphonedb_venv))
  }
}

# 2. compare each run with the full-data result
key <- function(x) paste(x$source, x$target, x$ligand_key, x$receptor_key, sep = " | ")
top_keys <- function(long, method, n) {
  x <- long[long$method == method & !is.na(long$ligand_key) & !is.na(long$receptor_key), ]
  x <- x[order(x$rank), ]
  head(unique(key(x)), n)
}
consensus_keys <- function(long) {
  o <- dona_find_overlaps(long, min_tools = 2)
  key(o[o$eligible, ])
}
jaccard <- function(a, b) if (length(union(a, b)) == 0) NA_real_ else length(intersect(a, b)) / length(union(a, b))

full_long <- read_comparison(full_results, "all_tools_ranked_interactions_long.csv")
full_consensus <- consensus_keys(full_long)
n_top <- length(full_consensus)  # compare each tool's top list of the same size
methods <- sort(unique(full_long$method))
message("Comparing the top ", n_top, " interactions per tool with the ", n_top, " consensus interactions")

runs <- list.dirs(run_root, recursive = FALSE)
stability <- do.call(rbind, lapply(runs, function(run) {
  f <- file.path(run, "results", "comparison", "all_tools_ranked_interactions_long.csv")
  if (!file.exists(f)) return(NULL)
  long <- read.csv(f, stringsAsFactors = FALSE, check.names = FALSE)
  fraction <- as.numeric(sub("^frac(\\d+)_.*", "\\1", basename(run))) / 100
  tools <- do.call(rbind, lapply(methods, function(m) data.frame(
    method = m, jaccard = jaccard(top_keys(full_long, m, n_top), top_keys(long, m, n_top)))))
  rbind(tools, data.frame(method = "DONA consensus", jaccard = jaccard(full_consensus, consensus_keys(long)))) |>
    transform(fraction = fraction, run = basename(run))
}))
save_table(stability, "03_stability")
print(aggregate(jaccard ~ method + fraction, stability, mean))

stability$cells <- factor(paste0(round(100 * stability$fraction), "% of cells"),
                          levels = paste0(sort(unique(round(100 * stability$fraction)), decreasing = TRUE), "% of cells"))
stability$method <- factor(stability$method, levels = c(methods, "DONA consensus"))
p <- ggplot(stability, aes(method, jaccard, colour = method)) +
  geom_point(size = 2.5, position = position_jitter(width = 0.1, height = 0, seed = 1)) +
  stat_summary(fun = mean, geom = "crossbar", width = 0.5, colour = "black", linewidth = 0.3) +
  facet_wrap(~cells) +
  scale_colour_manual(values = tool_colours, guide = "none") +
  coord_cartesian(ylim = c(0, 1)) +
  labs(x = NULL, y = "Agreement with full-data result (Jaccard)",
       title = "How stable are results when cells are subsampled?") +
  theme_classic() + theme(axis.text.x = element_text(angle = 30, hjust = 1))
save_plot(p, "03_stability", width = 8, height = 4.5)
