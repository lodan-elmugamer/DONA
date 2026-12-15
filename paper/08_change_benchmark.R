# ============================================================
# Script: 08_change_benchmark.R
#
# Purpose:
# This script repeats the test in 01_consensus_changes.R on
# every two-condition dataset we have, to show that the result
# is not specific to one dataset.
#
# For each dataset it asks:
# 1. how many condition changes each tool calls on its own,
#    and how many several tools agree on
# 2. whether changes that more tools agree on are backed by
#    bigger expression changes in the data
# 3. how many cross-tool overlaps gene-level matching adds
#
# Datasets without a finished DONA run are skipped.
#
# Output:
# Tables and figures saved to:
# the folder set in paper_config.R
# ============================================================

# load paper settings
source("paper_config.R")

# every dataset with two conditions
datasets <- list(
  "IFN-beta" = list(results = results_folders[["IFNB"]], seurat = seurat_files[["IFNB"]],
                    celltype_column = "seurat_annotations", condition_column = "stim",
                    conditions = c("CTRL", "STIM")),
  "Paediatric AML" = list(results = paml_results, seurat = paml_file,
                          celltype_column = "analysis_group_fixed", condition_column = "condition",
                          conditions = c("Diagnosis", "Relapse")),
  "Adult AML, healthy vs AML" = list(results = file.path(adult_aml_folder, "results_healthy"), seurat = file.path(adult_aml_folder, "adult_healthy.rds"),
                     celltype_column = "cell_group", condition_column = "condition",
                     conditions = c("Healthy", "AML")),
  "Adult AML, on treatment" = list(results = file.path(adult_aml_folder, "results_treatment"), seurat = file.path(adult_aml_folder, "adult_treatment.rds"),
                     celltype_column = "cell_group", condition_column = "condition",
                     conditions = c("Diagnosis", "OnTreatment"))
)

has_run <- sapply(datasets, function(d) file.exists(file.path(path.expand(d$results), "comparison", "all_tools_classified_interactions.csv")))
if (any(!has_run)) cat("No finished run, skipped:", paste(names(datasets)[!has_run], collapse = ", "), "\n")
datasets <- datasets[has_run]
if (length(datasets) == 0) stop("No finished two-condition runs found.")
cat("Datasets included:", paste(names(datasets), collapse = ", "), "\n")

# ------------------------------------------------------------
# Part 1: changes called by each tool and by consensus
# ------------------------------------------------------------

all_changes <- lapply(datasets, function(d) {
  classified <- read_comparison(d$results, "all_tools_classified_interactions.csv")
  list(classified = classified, changes = dona_consensus_changes(classified, min_tools = 1))
})

change_counts <- bind_rows(lapply(names(datasets), function(name) {
  classified <- all_changes[[name]]$classified
  changes <- all_changes[[name]]$changes
  tool_counts <- classified %>% filter(change_category != "Present_in_both") %>% count(method, change_category)
  consensus_counts <- bind_rows(lapply(2:4, function(k) changes %>% filter(n_tools >= k) %>% count(change_category) %>% mutate(method = paste0("Agreed by ", k, "+ tools"))))
  bind_rows(tool_counts, consensus_counts) %>% mutate(dataset = name)
}))
save_table(change_counts, "08_change_counts")
cat("\nChanges called, per dataset:\n")
print(change_counts %>% tidyr::pivot_wider(names_from = change_category, values_from = n, values_fill = 0), n = 50)

# ------------------------------------------------------------
# Part 2: are the agreed changes backed by expression?
# ------------------------------------------------------------

# log2 fold change of a ligand or receptor in one cell group
# for a complex, the subunit that changes least is used
get_log2fc <- function(means, gene_key, cell_group, conditions) {
  genes <- intersect(strsplit(gene_key, "_")[[1]], rownames(means))
  before <- paste(cell_group, conditions[1], sep = " | ")
  after <- paste(cell_group, conditions[2], sep = " | ")
  if (length(genes) == 0 || !all(c(before, after) %in% colnames(means))) return(NA_real_)
  log2fc <- log2((means[genes, after] + 0.01) / (means[genes, before] + 0.01))
  log2fc[which.min(abs(log2fc))]
}

# do changes with more agreeing tools show bigger expression changes?
trend_test <- function(data, dataset, category, gene_label) {
  if (nrow(data) < 10 || length(unique(data$n_tools)) < 2) return(NULL)
  test <- suppressWarnings(cor.test(data$n_tools, data$log2fc, method = "spearman"))
  data.frame(dataset = dataset, change_category = category, gene = gene_label, unique_pairs = nrow(data),
             spearman_rho = unname(test$estimate), p_value = test$p.value,
             median_1_tool = median(data$log2fc[data$n_tools == 1]),
             median_3plus_tools = median(data$log2fc[data$n_tools >= 3]), stringsAsFactors = FALSE)
}

expression_results <- bind_rows(lapply(names(datasets), function(name) {
  d <- datasets[[name]]
  cat("\nReading expression for", name, "\n")
  changes <- all_changes[[name]]$changes
  seurat_object <- readRDS(path.expand(d$seurat))
  all_genes <- unique(unlist(strsplit(c(changes$ligand_key, changes$receptor_key), "_")))
  means <- group_means(seurat_object, all_genes, d$celltype_column, d$condition_column)
  rm(seurat_object); invisible(gc())

  changes <- changes %>% rowwise() %>%
    mutate(ligand_log2fc = get_log2fc(means, ligand_key, source, d$conditions),
           receptor_log2fc = get_log2fc(means, receptor_key, target, d$conditions)) %>% ungroup() %>%
    mutate(dataset = name)
  save_table(changes, paste0("08_changes_with_expression_", gsub("[^A-Za-z0-9]+", "_", name)))

  # count each sender-ligand or receiver-receptor pair only once
  bind_rows(lapply(c("Appears", "Disappears"), function(category) {
    category_data <- changes %>% filter(change_category == category)
    ligands <- category_data %>% filter(is.finite(ligand_log2fc)) %>% group_by(source, ligand_key) %>% summarise(n_tools = max(n_tools), log2fc = first(ligand_log2fc), .groups = "drop")
    receptors <- category_data %>% filter(is.finite(receptor_log2fc)) %>% group_by(target, receptor_key) %>% summarise(n_tools = max(n_tools), log2fc = first(receptor_log2fc), .groups = "drop")
    bind_rows(trend_test(ligands, name, category, "ligand"), trend_test(receptors, name, category, "receptor"))
  }))
}))
save_table(expression_results, "08_change_expression_tests")
cat("\nDo changes that more tools agree on show bigger expression changes?\n")
print(expression_results, row.names = FALSE)

# ------------------------------------------------------------
# Part 3: what gene-level matching adds in each dataset
# ------------------------------------------------------------

matching <- bind_rows(lapply(names(datasets), function(name) {
  summary_file <- file.path(path.expand(datasets[[name]]$results), "comparison", "overlaps", "matching_report_summary.csv")
  if (!file.exists(summary_file)) return(NULL)
  read.csv(summary_file, stringsAsFactors = FALSE) %>% mutate(dataset = name)
}))

if (nrow(matching) > 0) {
  matching_summary <- matching %>% group_by(dataset) %>%
    summarise(overlaps_by_name = sum(overlaps_by_name), overlaps_by_gene = sum(overlaps_by_gene),
              extra_percent = round(100 * (sum(overlaps_by_gene) - sum(overlaps_by_name)) / sum(overlaps_by_name), 1),
              complex_overlaps = sum(overlaps_with_complexes),
              complex_missed_by_names = sum(complex_overlaps_missed_by_names),
              complex_missed_percent = round(100 * sum(complex_overlaps_missed_by_names) / sum(overlaps_with_complexes), 1),
              .groups = "drop")
  save_table(matching_summary, "08_matching_by_dataset")
  cat("\nGene-level matching against name matching:\n")
  print(matching_summary, row.names = FALSE)
}

# ------------------------------------------------------------
# Part 4: figures
# ------------------------------------------------------------

counts_plot <- ggplot(change_counts %>% mutate(method = factor(method, levels = unique(method))), aes(x = method, y = n, fill = change_category)) + geom_col(position = position_dodge(width = 0.8), width = 0.75) + facet_wrap(~dataset, scales = "free_x") + scale_y_log10() + scale_fill_manual(values = change_colours) + theme_classic() + theme(axis.text.x = element_text(angle = 35, hjust = 1)) + labs(title = "Condition changes called by single tools and by consensus", x = NULL, y = "Interactions (log scale)", fill = NULL)
save_plot(counts_plot, "08_change_counts", width = 4 + 3 * length(datasets), height = 5)

trend_plot <- ggplot(expression_results, aes(x = gene, y = spearman_rho, fill = change_category)) + geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") + geom_col(position = position_dodge(width = 0.8), width = 0.7) + facet_wrap(~dataset) + scale_fill_manual(values = change_colours) + theme_classic() + labs(title = "More agreeing tools, bigger real expression change", subtitle = "Spearman correlation between the number of agreeing tools and the gene's fold change", x = NULL, y = "Spearman rho", fill = NULL)
save_plot(trend_plot, "08_change_expression_trend", width = 4 + 3 * length(datasets), height = 4.5)
