# ============================================================
# Script: 02_complex_matching.R
#
# Purpose:
# This script compares cross-tool overlaps found by matching
# interactions on each tool's own names with overlaps found by
# matching on genes (DONA keys), for every dataset. It shows how
# many interactions involving protein complexes are missed when
# tools are matched on names.
#
# Output:
# Tables and figure saved to:
# the folder set in paper_config.R
# ============================================================

# load paper settings
source("paper_config.R")

# skip datasets that have not been run yet
finished <- names(results_folders)[file.exists(file.path(path.expand(results_folders), "comparison", "all_tools_ranked_interactions_long.csv"))]
if (length(finished) < length(results_folders)) cat("No finished run, skipped:", paste(setdiff(names(results_folders), finished), collapse = ", "), "\n")
cat("Datasets included:", paste(finished, collapse = ", "), "\n")

# run the matching report for each dataset
reports <- lapply(finished, function(dataset) {
  ranked <- read_comparison(results_folders[[dataset]], "all_tools_ranked_interactions_long.csv")
  report <- dona_matching_report(ranked, min_tools = 2)
  report$summary$dataset <- dataset
  report$gained$dataset <- rep(dataset, nrow(report$gained))
  report
})

# summary table: one row per dataset and condition
matching_summary <- bind_rows(lapply(reports, function(x) x$summary)) %>% mutate(complex_miss_rate = complex_overlaps_missed_by_names / overlaps_with_complexes, overall_gain = new_overlaps / overlaps_by_name) %>% relocate(dataset)
save_table(matching_summary, "02_matching_summary")
print(matching_summary, row.names = FALSE)

# overlaps that are only found (or better supported) when matching on genes
gained <- bind_rows(lapply(reports, function(x) x$gained))
save_table(gained, "02_overlaps_gained_by_gene_matching")

# ligand-receptor pairs most often missed by name matching
missed_pairs <- gained %>% count(ligand_key, receptor_key, name = "times_missed") %>% arrange(desc(times_missed))
save_table(missed_pairs, "02_pairs_missed_by_name_matching")

# plot overlaps involving complexes, split by how they were found
plot_data <- matching_summary %>% mutate(label = factor(paste(dataset, condition, sep = "\n"), levels = unique(paste(dataset, condition, sep = "\n"))))
bar_data <- bind_rows(plot_data %>% transmute(label, matching = "Found by name matching", n = overlaps_with_complexes - complex_overlaps_missed_by_names), plot_data %>% transmute(label, matching = "Only found by gene matching", n = complex_overlaps_missed_by_names))

matching_plot <- ggplot(bar_data, aes(x = label, y = n, fill = matching)) + geom_col(width = 0.7) + geom_text(data = plot_data, aes(x = label, y = overlaps_with_complexes, label = sprintf("%.0f%% missed", 100 * complex_miss_rate)), inherit.aes = FALSE, vjust = -0.4, size = 3.2) + scale_fill_manual(values = c("Found by name matching" = "grey70", "Only found by gene matching" = "#C44E52")) + scale_y_continuous(expand = expansion(mult = c(0, 0.12))) + theme_classic() + theme(legend.position = "bottom") + labs(title = "Complex interactions missed when tools are matched on names", x = NULL, y = "Cross-tool overlaps involving complexes", fill = NULL)
save_plot(matching_plot, "02_complex_matching", width = max(7, 1.6 * nrow(plot_data)), height = 5)
