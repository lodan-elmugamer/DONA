# ============================================================
# Script: 04_liana_comparison.R
#
# Purpose:
# This script checks whether the DONA consensus finds the real
# interferon response better than each tool on its own,
# including LIANA (which already combines several methods).
# Using the IFN-beta dataset, it takes the top N interactions
# that each method says "Appear" after stimulation and compares:
# 1. how many of the different ligands are known interferon
#    response genes (MSigDB Hallmark, an outside reference).
#    Each ligand is counted once, because some methods repeat
#    the same ligand (e.g. B2M) with many cell pairs
# 2. how much the ligand gene really goes up in the sender cells
# Lists of the same size are compared, so no method is helped
# by calling more or fewer interactions.
#
# Output:
# Tables and figure saved to:
# the folder set in paper_config.R
# ============================================================

# load paper settings
source("paper_config.R")

# dataset settings
dataset <- "IFNB"
conditions <- c("CTRL", "STIM")
celltype_column <- "seurat_annotations"
condition_column <- "stim"
list_sizes <- c(25, 50, 100, 200, 400)

# load changes called by each tool
classified <- read_comparison(results_folders[[dataset]], "all_tools_classified_interactions.csv")
appears <- classified %>% filter(change_category == "Appears", !is.na(ligand_key), !is.na(receptor_key))

# ------------------------------------------------------------
# Part 1: ranked "Appears" lists for each method
# ------------------------------------------------------------

# each tool on its own, strongest first
tool_lists <- lapply(sort(unique(appears$method)), function(method_name) {
  appears %>% filter(method == method_name) %>% arrange(desc(ranking_value)) %>% distinct(source, target, ligand_key, receptor_key) %>% mutate(method = method_name, position = row_number())
})

# DONA consensus: most agreeing tools first, then strongest
consensus_list <- dona_consensus_changes(classified, min_tools = 1, categories = "Appears") %>% arrange(desc(n_tools), desc(mean_ranking_value)) %>% select(source, target, ligand_key, receptor_key) %>% mutate(method = "DONA consensus", position = row_number())

ranked_lists <- bind_rows(c(tool_lists, list(consensus_list)))

# ------------------------------------------------------------
# Part 2: add interferon genes and expression changes
# ------------------------------------------------------------

# load interferon response genes (MSigDB Hallmark)
if (!requireNamespace("msigdbr", quietly = TRUE)) install.packages("msigdbr")
hallmark <- tryCatch(msigdbr::msigdbr(species = "Homo sapiens", collection = "H"), error = function(e) msigdbr::msigdbr(species = "Homo sapiens", category = "H"))
interferon_genes <- unique(hallmark$gene_symbol[hallmark$gs_name %in% c("HALLMARK_INTERFERON_ALPHA_RESPONSE", "HALLMARK_INTERFERON_GAMMA_RESPONSE")])
is_interferon_gene <- function(gene_key) any(strsplit(gene_key, "_")[[1]] %in% interferon_genes)

# load Seurat object and calculate mean expression per cell group and condition
seurat_object <- readRDS(path.expand(seurat_files[[dataset]]))
all_genes <- unique(unlist(strsplit(ranked_lists$ligand_key, "_")))
means <- group_means(seurat_object, all_genes, celltype_column, condition_column)

# log2 fold change (STIM vs CTRL) of a ligand in its sender cell group
# for a complex, the subunit that changes least is used
get_log2fc <- function(gene_key, cell_group) {
  genes <- intersect(strsplit(gene_key, "_")[[1]], rownames(means))
  before <- paste(cell_group, conditions[1], sep = " | ")
  after <- paste(cell_group, conditions[2], sep = " | ")
  if (length(genes) == 0 || !all(c(before, after) %in% colnames(means))) return(NA_real_)
  log2fc <- log2((means[genes, after] + 0.01) / (means[genes, before] + 0.01))
  log2fc[which.min(abs(log2fc))]
}

ranked_lists <- ranked_lists %>% rowwise() %>% mutate(ligand_is_isg = is_interferon_gene(ligand_key), ligand_log2fc = get_log2fc(ligand_key, source)) %>% ungroup()
save_table(ranked_lists, "04_ranked_appears_lists")

# ------------------------------------------------------------
# Part 3: compare the top N of each method
# ------------------------------------------------------------

top_n_summary <- bind_rows(lapply(list_sizes, function(n) {
  top <- ranked_lists %>% filter(position <= n)
  # interferon genes among the different ligands (each ligand counted once)
  ligands <- top %>% distinct(method, ligand_key, ligand_is_isg) %>% group_by(method) %>% summarise(unique_ligands = n(), isg_ligands = sum(ligand_is_isg), fraction_isg = mean(ligand_is_isg), .groups = "drop")
  top %>% group_by(method) %>% summarise(list_size = n, interactions = n(), fraction_isg_all_rows = mean(ligand_is_isg), median_ligand_log2fc = median(ligand_log2fc, na.rm = TRUE), .groups = "drop") %>% left_join(ligands, by = "method")
}))
# only keep list sizes a method can fill
top_n_summary <- top_n_summary %>% filter(interactions == list_size)
save_table(top_n_summary, "04_top_n_comparison")
print(top_n_summary %>% arrange(list_size, desc(fraction_isg)), n = 50)

# test: DONA consensus vs LIANA at each list size (interferon genes)
liana_tests <- bind_rows(lapply(list_sizes, function(n) {
  dona_top <- ranked_lists %>% filter(method == "DONA consensus", position <= n)
  liana_top <- ranked_lists %>% filter(method == "LIANA", position <= n)
  if (nrow(dona_top) < n || nrow(liana_top) < n) return(NULL)
  # each ligand counted once
  dona_ligands <- dona_top %>% distinct(ligand_key, ligand_is_isg)
  liana_ligands <- liana_top %>% distinct(ligand_key, ligand_is_isg)
  test <- fisher.test(matrix(c(sum(dona_ligands$ligand_is_isg), sum(!dona_ligands$ligand_is_isg), sum(liana_ligands$ligand_is_isg), sum(!liana_ligands$ligand_is_isg)), nrow = 2))
  wilcox <- wilcox.test(dona_top$ligand_log2fc, liana_top$ligand_log2fc, exact = FALSE)
  data.frame(list_size = n, dona_isg_ligands = paste0(sum(dona_ligands$ligand_is_isg), "/", nrow(dona_ligands)), liana_isg_ligands = paste0(sum(liana_ligands$ligand_is_isg), "/", nrow(liana_ligands)), isg_odds_ratio = unname(test$estimate), isg_p_value = test$p.value, dona_median_log2fc = median(dona_top$ligand_log2fc, na.rm = TRUE), liana_median_log2fc = median(liana_top$ligand_log2fc, na.rm = TRUE), log2fc_p_value = wilcox$p.value)
}))
save_table(liana_tests, "04_dona_vs_liana_tests")
cat("\nDONA consensus vs LIANA in the top N:\n")
print(liana_tests, row.names = FALSE)

# plot both measures against list size
plot_data <- bind_rows(top_n_summary %>% transmute(method, list_size, measure = "Different ligands that are interferon genes", value = fraction_isg), top_n_summary %>% transmute(method, list_size, measure = "Median ligand log2 fold change", value = median_ligand_log2fc)) %>% mutate(method = factor(method, levels = c(sort(unique(appears$method)), "DONA consensus")))

comparison_plot <- ggplot(plot_data, aes(x = list_size, y = value, colour = method)) + geom_line(linewidth = 0.8) + geom_point(size = 2) + facet_wrap(~measure, scales = "free_y") + scale_x_log10(breaks = list_sizes) + scale_colour_manual(values = tool_colours) + theme_classic() + labs(title = "Which method's top 'Appears' calls best capture the interferon response?", x = "Top N interactions called 'Appears'", y = NULL, colour = NULL)
save_plot(comparison_plot, "04_liana_comparison", width = 9, height = 4.5)
