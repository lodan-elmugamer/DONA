# ============================================================
# Script: 01_consensus_changes.R
#
# Purpose:
# This script compares condition changes called by each tool
# with changes that several tools agree on, using the IFN-beta
# dataset (CTRL vs STIM). It then checks whether the agreed
# changes are real by looking at:
# 1. ligand and receptor expression changes in the data
# 2. known interferon response genes (MSigDB Hallmark)
#
# Output:
# Tables and figures saved to:
# the folder set in paper_config.R
# ============================================================

# load paper settings
source("paper_config.R")

# dataset settings
dataset <- "IFNB"
conditions <- c("CTRL", "STIM")
celltype_column <- "seurat_annotations"
condition_column <- "stim"

# load changes called by each tool
classified <- read_comparison(results_folders[[dataset]], "all_tools_classified_interactions.csv")

# combine the tools: how many tools call the same change
changes <- dona_consensus_changes(classified, min_tools = 1)

# ------------------------------------------------------------
# Part 1: number of changes per tool and by consensus
# ------------------------------------------------------------

tool_counts <- classified %>% filter(change_category != "Present_in_both") %>% count(method, change_category)
consensus_counts <- bind_rows(lapply(2:4, function(k) changes %>% filter(n_tools >= k) %>% count(change_category) %>% mutate(method = paste0("Agreed by ", k, "+ tools"))))
change_counts <- bind_rows(tool_counts, consensus_counts) %>% mutate(method = factor(method, levels = unique(method)))
save_table(change_counts, "01_change_counts")

counts_plot <- ggplot(change_counts, aes(x = method, y = n, fill = change_category)) + geom_col(position = position_dodge(width = 0.8), width = 0.75) + scale_y_log10() + scale_fill_manual(values = change_colours) + theme_classic() + theme(axis.text.x = element_text(angle = 30, hjust = 1)) + labs(title = "Condition changes called by single tools and by consensus", x = NULL, y = "Interactions (log scale)", fill = NULL)
save_plot(counts_plot, "01_change_counts", width = 8, height = 4.5)

# ------------------------------------------------------------
# Part 2: do the ligand and receptor genes really change?
# ------------------------------------------------------------

# load Seurat object and calculate mean expression per cell group and condition
seurat_object <- readRDS(path.expand(seurat_files[[dataset]]))
all_genes <- unique(unlist(strsplit(c(changes$ligand_key, changes$receptor_key), "_")))
means <- group_means(seurat_object, all_genes, celltype_column, condition_column)

# log2 fold change (STIM vs CTRL) of a ligand or receptor in one cell group
# for a complex, the subunit that changes least is used
get_log2fc <- function(gene_key, cell_group) {
  genes <- intersect(strsplit(gene_key, "_")[[1]], rownames(means))
  before <- paste(cell_group, conditions[1], sep = " | ")
  after <- paste(cell_group, conditions[2], sep = " | ")
  if (length(genes) == 0 || !all(c(before, after) %in% colnames(means))) return(NA_real_)
  log2fc <- log2((means[genes, after] + 0.01) / (means[genes, before] + 0.01))
  log2fc[which.min(abs(log2fc))]
}

changes <- changes %>% rowwise() %>% mutate(ligand_log2fc = get_log2fc(ligand_key, source), receptor_log2fc = get_log2fc(receptor_key, target)) %>% ungroup() %>% mutate(support = factor(ifelse(n_tools == 1, "1 tool", paste(n_tools, "tools")), levels = c("1 tool", "2 tools", "3 tools", "4 tools")))
save_table(changes, "01_changes_with_expression")

# plot expression changes by number of agreeing tools
plot_data <- bind_rows(changes %>% transmute(change_category, support, gene = "Ligand (sender)", log2fc = ligand_log2fc), changes %>% transmute(change_category, support, gene = "Receptor (receiver)", log2fc = receptor_log2fc)) %>% filter(is.finite(log2fc))

expression_plot <- ggplot(plot_data, aes(x = support, y = log2fc, fill = change_category)) + geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") + geom_boxplot(outlier.size = 0.4) + facet_grid(gene ~ change_category) + scale_fill_manual(values = change_colours, guide = "none") + theme_classic() + labs(title = "Do the genes behind each called change really change?", x = "Tools that agree on the change", y = paste0("log2 fold change (", conditions[2], " vs ", conditions[1], ")"))
save_plot(expression_plot, "01_change_expression_support", width = 8, height = 6)

# test: do changes with more agreeing tools show bigger expression changes?
trend_test <- function(data, category, gene_label) {
  test <- suppressWarnings(cor.test(data$n_tools, data$log2fc, method = "spearman"))
  data.frame(change_category = category, gene = gene_label, n = nrow(data), spearman_rho = unname(test$estimate), p_value = test$p.value, median_1_tool = median(data$log2fc[data$n_tools == 1]), median_3plus_tools = median(data$log2fc[data$n_tools >= 3]))
}

all_rows <- bind_rows(lapply(c("Appears", "Disappears"), function(category) {
  category_data <- changes %>% filter(change_category == category)
  bind_rows(trend_test(category_data %>% filter(is.finite(ligand_log2fc)) %>% mutate(log2fc = ligand_log2fc), category, "ligand"), trend_test(category_data %>% filter(is.finite(receptor_log2fc)) %>% mutate(log2fc = receptor_log2fc), category, "receptor"))
}))
save_table(all_rows, "01_change_expression_tests")
print(all_rows, row.names = FALSE)

# same test, counting each sender-ligand or receiver-receptor pair only once
# (one ligand from one sender is often listed with many receivers)
unique_pairs <- bind_rows(lapply(c("Appears", "Disappears"), function(category) {
  category_data <- changes %>% filter(change_category == category)
  ligands <- category_data %>% filter(is.finite(ligand_log2fc)) %>% group_by(source, ligand_key) %>% summarise(n_tools = max(n_tools), log2fc = first(ligand_log2fc), .groups = "drop")
  receptors <- category_data %>% filter(is.finite(receptor_log2fc)) %>% group_by(target, receptor_key) %>% summarise(n_tools = max(n_tools), log2fc = first(receptor_log2fc), .groups = "drop")
  bind_rows(trend_test(ligands, category, "ligand"), trend_test(receptors, category, "receptor"))
})) %>% rename(unique_pairs = n)
save_table(unique_pairs, "01_change_expression_tests_deduplicated")
cat("\nCounting each sender-ligand / receiver-receptor pair once:\n")
print(unique_pairs, row.names = FALSE)

# ------------------------------------------------------------
# Part 3: are the agreed changes known interferon genes?
# ------------------------------------------------------------

# load interferon response genes (MSigDB Hallmark)
if (!requireNamespace("msigdbr", quietly = TRUE)) install.packages("msigdbr")
hallmark <- tryCatch(msigdbr::msigdbr(species = "Homo sapiens", collection = "H"), error = function(e) msigdbr::msigdbr(species = "Homo sapiens", category = "H"))
interferon_genes <- unique(hallmark$gene_symbol[hallmark$gs_name %in% c("HALLMARK_INTERFERON_ALPHA_RESPONSE", "HALLMARK_INTERFERON_GAMMA_RESPONSE")])

# one row per ligand-receptor pair that appears after stimulation
is_interferon_gene <- function(gene_key) any(strsplit(gene_key, "_")[[1]] %in% interferon_genes)
appearing_pairs <- changes %>% filter(change_category == "Appears") %>% rowwise() %>% mutate(ligand_is_isg = is_interferon_gene(ligand_key)) %>% ungroup() %>% group_by(ligand_key, receptor_key) %>% summarise(n_tools = max(n_tools), ligand_is_isg = any(ligand_is_isg), .groups = "drop") %>% mutate(support = factor(case_when(n_tools >= 3 ~ "3+ tools", n_tools == 2 ~ "2 tools", TRUE ~ "1 tool"), levels = c("1 tool", "2 tools", "3+ tools")))

# compare 3+ tools with fewer tools
fisher <- fisher.test(table(appearing_pairs$n_tools >= 3, appearing_pairs$ligand_is_isg))
isg_table <- appearing_pairs %>% group_by(support) %>% summarise(pairs = n(), fraction_isg = mean(ligand_is_isg), ligand_is_isg = sum(ligand_is_isg), .groups = "drop") %>% mutate(fisher_p_3plus_vs_rest = fisher$p.value, odds_ratio_3plus_vs_rest = unname(fisher$estimate))
save_table(isg_table, "01_isg_enrichment")
cat("\nAre 'Appears' ligands known interferon-stimulated genes?\n")
print(isg_table, row.names = FALSE)

isg_plot <- ggplot(isg_table, aes(x = support, y = fraction_isg)) + geom_col(fill = "#C44E52", width = 0.6) + geom_text(aes(label = paste0(ligand_is_isg, "/", pairs)), vjust = -0.4, size = 3.5) + scale_y_continuous(labels = function(x) paste0(round(100 * x), "%"), expand = expansion(mult = c(0, 0.15))) + theme_classic() + labs(title = "Consensus changes are enriched for known interferon response genes", subtitle = sprintf("MSigDB Hallmark IFN-alpha/gamma response genes\nFisher's test, 3+ tools vs fewer: odds ratio %.1f, p = %.2g", fisher$estimate, fisher$p.value), x = "Tools that agree the interaction appears after stimulation", y = "Ligands that are interferon-stimulated genes")
save_plot(isg_plot, "01_isg_enrichment", width = 8, height = 5)
