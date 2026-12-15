# ============================================================
# Script: downstream_results.R
#
# Purpose:
# Creates plots, rankings, cross tool comparisons and candidate
# expression outputs after all four tools have finished.
# ============================================================

source("config.R")
check_pipeline_config(require_seurat = TRUE)

seurat_object <- load_pipeline_seurat()
condition_info <- get_pipeline_conditions(seurat_object)
conditions <- condition_info$condition
condition_folders <- condition_info$folder
n_conditions <- length(conditions)

cat("Conditions found:", paste(conditions, collapse = ", "), "\n")

run_r_script <- function(script_file) {
  cat("\n============================================================\n")
  cat("Running:", script_file, "\n")
  cat("============================================================\n")
  source(script_file, local = new.env(parent = globalenv()))
}

run_r_script("cellchat/plot_cellchat_ligand_receptors.R")
run_r_script("cellchat/rank_cellchat.R")
run_r_script("cellphonedb/plot_cellphonedb_results.R")
run_r_script("cellphonedb/rank_cellphonedb.R")
run_r_script("liana/plot_liana_results.R")
run_r_script("liana/rank_liana.R")
run_r_script("singlecellsignalr/plot_singlecellsignalr_results.R")
run_r_script("singlecellsignalr/rank_singlecellsignalr.R")

# combine the ranked outputs into one standard table
library(dplyr)
library(tidyr)

ranked_files <- c(CellChat = file.path(results_folder, "comparison/cellchat/cellchat_ranked_interactions.csv"), CellPhoneDB = file.path(results_folder, "comparison/cellphonedb/cellphonedb_ranked_interactions.csv"), LIANA = file.path(results_folder, "comparison/liana/liana_ranked_interactions.csv"), SingleCellSignalR = file.path(results_folder, "comparison/singlecellsignalr/singlecellsignalr_ranked_interactions.csv"))

all_tools_long <- bind_rows(lapply(names(ranked_files), function(method_name) {
  x <- read.csv(ranked_files[[method_name]], stringsAsFactors = FALSE, check.names = FALSE)
  x$method <- method_name
  x
}))

all_tools_long <- all_tools_long %>% group_by(method, condition) %>% arrange(rank, .by_group = TRUE) %>% mutate(category_rank = row_number(), selected = category_rank <= top_n_selected, change_category = "Top", ranking_value = percentile) %>% ungroup()

# with two conditions, classify each interaction as appearing, disappearing or present in both
if (n_conditions == 2) {
  all_tools_classified <- dona_classify_changes(all_tools_long, conditions, top_n = top_n_selected)
} else {
  all_tools_classified <- all_tools_long
}

dir.create(file.path(results_folder, "comparison"), recursive = TRUE, showWarnings = FALSE)
write.csv(all_tools_classified, file.path(results_folder, "comparison/all_tools_classified_interactions.csv"), row.names = FALSE)
write.csv(all_tools_long, file.path(results_folder, "comparison/all_tools_ranked_interactions_long.csv"), row.names = FALSE)

# changes between the two conditions that several tools agree on
if (n_conditions == 2) {
  consensus_changes <- dona_consensus_changes(all_tools_classified, min_tools = min_tools_changes)
  write.csv(consensus_changes, file.path(results_folder, "comparison/consensus_condition_changes.csv"), row.names = FALSE)
  cat("\nCondition changes supported by at least", min_tools_changes, "tools:\n")
  print(table(consensus_changes$change_category, consensus_changes$n_tools))
}

run_r_script("cross_tools/cross_tool_expression_analysis.R")
run_r_script("cross_tools/candidate_expression_all_tools.R")
run_r_script("cross_tools/find_multi_tool_overlaps_and_expression.R")
run_r_script("cross_tools/prioritise_candidates_and_overlaps.R")
