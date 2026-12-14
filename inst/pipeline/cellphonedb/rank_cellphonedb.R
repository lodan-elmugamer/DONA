# ============================================================
# Script: rank_cellphonedb.R
#
# Purpose:
# This script extracts and ranks focused CellPhoneDB interactions
# within each condition. When exactly two conditions are present,
# it also compares their presence between conditions.
#
# Output:
# Results are saved to:
# the folder set in config.R/comparison/cellphonedb
# ============================================================

# load pipeline settings
source("config.R")
check_pipeline_config()
condition_info <- get_pipeline_conditions()
conditions <- condition_info$condition
n_conditions <- length(conditions)

# load packages
library(dplyr)
library(tidyr)
library(ggplot2)


# set folders
cellphonedb_file <- file.path(results_folder, "cellphonedb/csv/cellphonedb_combined_significant_results.csv")
comparison_folder <- file.path(results_folder, "comparison/cellphonedb")
dir.create(comparison_folder, recursive = TRUE, showWarnings = FALSE)

input_data <- read.csv(cellphonedb_file, stringsAsFactors = FALSE, check.names = FALSE)

# translate CellPhoneDB complex names into genes
cpdb_complex_map <- dona_complex_map_cellphonedb(cellphonedb_database)

# extract and rank one condition
prepare_data <- function(input_table, condition_name) {
  input_table %>% filter(condition == condition_name, pvalue < pvalue_cutoff) %>% separate(cell_pair_raw, into = c("source", "target"), sep = "\\|", remove = FALSE) %>% mutate(source = trimws(source), target = trimws(target), ligand = trimws(ifelse(is.na(ligand) | trimws(ligand) == "", sub("^(simple|complex):", "", partner_a), ligand)), receptor = trimws(ifelse(is.na(receptor) | trimws(receptor) == "", sub("^(simple|complex):", "", partner_b), receptor)), score = as.numeric(score), pvalue = as.numeric(pvalue)) %>% filter(keep_focused_pairs(source, target)) %>% group_by(source, target, ligand, receptor) %>% summarise(score = max(score, na.rm = TRUE), pvalue = min(pvalue, na.rm = TRUE), .groups = "drop") %>% mutate(condition = condition_name, interaction_id = paste(source, target, ligand, receptor, sep = " | "), cell_pair = paste(source, target, sep = " -> "), ligand_receptor = paste(ligand, receptor, sep = " -> ")) %>% add_lr_keys(complex_map = cpdb_complex_map) %>% dona_rank_interactions(higher_is_better = TRUE)
}

# prepare every condition
ranked_results <- bind_rows(lapply(conditions, function(condition_name) prepare_data(input_data, condition_name)))

# save ranked results
write.csv(ranked_results, file.path(comparison_folder, "cellphonedb_ranked_interactions.csv"), row.names = FALSE)

# compare conditions only when exactly two are present
if (n_conditions == 2) {
  condition_1 <- conditions[1]
  condition_2 <- conditions[2]
  comparison <- ranked_results %>% select(interaction_id, source, target, ligand, receptor, condition, score, pvalue, rank, percentile) %>% pivot_wider(names_from = condition, values_from = c(score, pvalue, rank, percentile)) %>% mutate(behaviour = case_when(!is.na(.data[[paste0("score_", condition_1)]]) & !is.na(.data[[paste0("score_", condition_2)]]) ~ "Present_in_both", !is.na(.data[[paste0("score_", condition_1)]]) & is.na(.data[[paste0("score_", condition_2)]]) ~ "Disappears", is.na(.data[[paste0("score_", condition_1)]]) & !is.na(.data[[paste0("score_", condition_2)]]) ~ "Appears"))
  write.csv(comparison, file.path(comparison_folder, "cellphonedb_condition_comparison.csv"), row.names = FALSE)
}

# select top 20 interactions per condition
top_interactions <- ranked_results %>% group_by(condition) %>% slice_max(score, n = top_n_plot, with_ties = FALSE) %>% ungroup() %>% mutate(cell_pair_plot = paste(clean_group_label(source), clean_group_label(target), sep = " -> "), plot_label = paste(ligand_receptor, cell_pair_plot, sep = " | "))

# plot top interactions
interaction_plot <- ggplot(top_interactions, aes(x = reorder(plot_label, score), y = score)) + geom_col() + coord_flip() + facet_wrap(~condition, scales = "free_y") + theme_classic() + theme(axis.text.y = element_text(size = 7), plot.title = element_text(hjust = 0.5)) + labs(title = "Top CellPhoneDB interactions within each condition", x = "Ligand receptor pair | Sender receiver pair", y = "CellPhoneDB interaction score")

ggsave(file.path(comparison_folder, "cellphonedb_top_ranked_interactions.png"), plot = interaction_plot, width = 14, height = 10, dpi = 300)

# print interaction counts
print(table(ranked_results$condition))
