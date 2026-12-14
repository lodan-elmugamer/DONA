# ============================================================
# Figure: overlaps found by matching on names vs on genes
#
# For each dataset, compares how many cross-tool overlaps are
# found when interactions are matched on each tool's own names,
# and how many interactions involving protein complexes are
# missed that way.
# ============================================================

source("00_settings.R")

reports <- lapply(names(results_folders), function(dataset) {
  long <- read_comparison(results_folders[[dataset]], "all_tools_ranked_interactions_long.csv")
  rep <- dona_matching_report(long, min_tools = 2)
  rep$summary$dataset <- dataset
  if (nrow(rep$gained) > 0) rep$gained$dataset <- dataset
  rep
})
summary <- do.call(rbind, lapply(reports, `[[`, "summary"))
summary$complex_miss_rate <- summary$complex_overlaps_missed_by_names / summary$overlaps_with_complexes
summary$overall_gain <- summary$new_overlaps / summary$overlaps_by_name
summary <- summary[, c("dataset", setdiff(colnames(summary), "dataset"))]
save_table(summary, "02_matching_summary")
print(summary, row.names = FALSE)

gained <- do.call(rbind, lapply(reports, `[[`, "gained"))
save_table(gained, "02_overlaps_gained_by_gene_matching")

# which ligand-receptor pairs are most often missed by name matching
if (nrow(gained) > 0) {
  pairs <- aggregate(interaction_id ~ ligand_key + receptor_key, gained, length)
  names(pairs)[3] <- "times_missed"
  pairs <- pairs[order(-pairs$times_missed), ]
  save_table(pairs, "02_pairs_missed_by_name_matching")
}

summary$label <- factor(paste(summary$dataset, summary$condition, sep = "\n"),
                        levels = unique(paste(summary$dataset, summary$condition, sep = "\n")))
plot_data <- rbind(
  data.frame(label = summary$label, matching = "Found by name matching",
             n = summary$overlaps_with_complexes - summary$complex_overlaps_missed_by_names),
  data.frame(label = summary$label, matching = "Only found by gene matching",
             n = summary$complex_overlaps_missed_by_names)
)
p <- ggplot(plot_data, aes(label, n, fill = matching)) +
  geom_col(width = 0.7) +
  geom_text(data = summary, aes(label, overlaps_with_complexes, label = sprintf("%.0f%% missed", 100 * complex_miss_rate)),
            inherit.aes = FALSE, vjust = -0.4, size = 3.2) +
  scale_fill_manual(values = c("Found by name matching" = "grey70", "Only found by gene matching" = "#C44E52")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = "Cross-tool overlaps involving complexes", fill = NULL,
       title = "Complex interactions missed when tools are matched on names") +
  theme_classic() + theme(legend.position = "bottom")
save_plot(p, "02_complex_matching", width = 7, height = 4.5)
