# ============================================================
# Figure: condition changes called by each tool vs by consensus
#
# Uses the IFN-beta dataset (CTRL vs STIM). For every interaction
# that a tool says "Appears" or "Disappears" after stimulation, we
# check whether the ligand and receptor genes really go up or down
# in the sending and receiving cells. If consensus calls are more
# reliable, interactions supported by more tools should show
# larger expression changes in the expected direction.
# ============================================================

source("00_settings.R")
dataset <- "IFNB"
conditions <- c("CTRL", "STIM")
celltype_column <- "seurat_annotations"
condition_column <- "stim"

classified <- read_comparison(results_folders[[dataset]], "all_tools_classified_interactions.csv")
changes <- dona_consensus_changes(classified, min_tools = 1)

# how many changes each tool calls on its own, and how many survive consensus
per_tool <- as.data.frame(table(method = classified$method, change_category = classified$change_category), stringsAsFactors = FALSE)
per_tool <- per_tool[per_tool$change_category != "Present_in_both", ]
consensus <- do.call(rbind, lapply(2:4, function(k) {
  x <- changes[changes$n_tools >= k, ]
  data.frame(method = paste0("Agreed by ", k, "+ tools"), change_category = c("Appears", "Disappears"),
             Freq = c(sum(x$change_category == "Appears"), sum(x$change_category == "Disappears")))
}))
counts <- rbind(per_tool, consensus)
counts$method <- factor(counts$method, levels = unique(counts$method))
save_table(counts, "01_change_counts")
counts <- counts[counts$Freq > 0, ]  # zero bars cannot be drawn on a log scale

p1 <- ggplot(counts, aes(method, Freq, fill = change_category)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  scale_y_log10() +
  scale_fill_manual(values = c(Appears = "#C44E52", Disappears = "#4C72B0")) +
  labs(x = NULL, y = "Interactions (log scale)", fill = NULL,
       title = "Condition changes called by single tools and by consensus") +
  theme_classic() + theme(axis.text.x = element_text(angle = 30, hjust = 1))
save_plot(p1, "01_change_counts", width = 8, height = 4.5)

# expression check: log2 fold change of ligand (in sender) and receptor (in receiver)
seurat_object <- readRDS(path.expand(seurat_files[[dataset]]))
genes <- unique(unlist(strsplit(c(changes$ligand_key, changes$receptor_key), "_", fixed = TRUE)))
means <- group_means(seurat_object, genes, celltype_column, condition_column)

lfc <- function(gene_key, cell_group) {
  g <- intersect(strsplit(gene_key, "_", fixed = TRUE)[[1]], rownames(means))
  a <- paste(cell_group, conditions[1], sep = "\r")
  b <- paste(cell_group, conditions[2], sep = "\r")
  if (length(g) == 0 || !all(c(a, b) %in% colnames(means))) return(NA_real_)
  # a complex is limited by its least changed subunit
  values <- log2((means[g, b] + 0.01) / (means[g, a] + 0.01))
  values[which.min(abs(values))]
}
changes$ligand_log2fc <- mapply(lfc, changes$ligand_key, changes$source)
changes$receptor_log2fc <- mapply(lfc, changes$receptor_key, changes$target)
changes$support <- factor(paste(changes$n_tools, ifelse(changes$n_tools == 1, "tool", "tools")),
                          levels = paste(1:4, c("tool", "tools", "tools", "tools")))
save_table(changes, "01_changes_with_expression")

long <- rbind(
  data.frame(changes[, c("change_category", "support")], gene = "Ligand (sender)", log2fc = changes$ligand_log2fc),
  data.frame(changes[, c("change_category", "support")], gene = "Receptor (receiver)", log2fc = changes$receptor_log2fc)
)
long <- long[is.finite(long$log2fc), ]
p2 <- ggplot(long, aes(support, log2fc, fill = change_category)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_boxplot(outlier.size = 0.4) +
  facet_grid(gene ~ change_category) +
  scale_fill_manual(values = c(Appears = "#C44E52", Disappears = "#4C72B0"), guide = "none") +
  labs(x = "Tools that agree on the change", y = paste0("log2 fold change (", conditions[2], " vs ", conditions[1], ")"),
       title = "Do the genes behind each called change really change?") +
  theme_classic()
save_plot(p2, "01_change_expression_support", width = 8, height = 6)

# trend test: does agreement go with a stronger change in the expected direction?
tests <- do.call(rbind, lapply(c("Appears", "Disappears"), function(cat) {
  x <- changes[changes$change_category == cat, ]
  do.call(rbind, lapply(c("ligand_log2fc", "receptor_log2fc"), function(col) {
    ok <- is.finite(x[[col]])
    ct <- suppressWarnings(cor.test(x$n_tools[ok], x[[col]][ok], method = "spearman"))
    data.frame(change_category = cat, gene = sub("_log2fc", "", col), n = sum(ok),
               spearman_rho = unname(ct$estimate), p_value = ct$p.value,
               median_1_tool = median(x[[col]][ok & x$n_tools == 1]),
               median_3plus_tools = median(x[[col]][ok & x$n_tools >= 3]))
  }))
}))
save_table(tests, "01_change_expression_tests")
print(tests, row.names = FALSE)

# ------------------------------------------------------------
# Robustness 1: count each ligand once per sender cell group
# The same ligand from one sender is often listed with many
# receivers, which would make the test above look stronger
# than it is. Here each (sender, ligand) or (receiver, receptor)
# pair is counted once, keeping its highest tool agreement.
# ------------------------------------------------------------
dedup_test <- function(cat, cell_col, key_col, lfc_col) {
  x <- changes[changes$change_category == cat & is.finite(changes[[lfc_col]]), ]
  id <- paste(x[[cell_col]], x[[key_col]])
  best <- tapply(x$n_tools, id, max)
  lfc <- tapply(x[[lfc_col]], id, function(v) v[1])
  ct <- suppressWarnings(cor.test(as.numeric(best), as.numeric(lfc), method = "spearman"))
  data.frame(change_category = cat, gene = sub("_log2fc", "", lfc_col), unique_pairs = length(best),
             spearman_rho = unname(ct$estimate), p_value = ct$p.value,
             median_1_tool = median(lfc[best == 1]), median_3plus_tools = median(lfc[best >= 3]))
}
dedup <- rbind(
  dedup_test("Appears", "source", "ligand_key", "ligand_log2fc"),
  dedup_test("Appears", "target", "receptor_key", "receptor_log2fc"),
  dedup_test("Disappears", "source", "ligand_key", "ligand_log2fc"),
  dedup_test("Disappears", "target", "receptor_key", "receptor_log2fc")
)
save_table(dedup, "01_change_expression_tests_deduplicated")
cat("\nCounting each sender-ligand / receiver-receptor pair once:\n")
print(dedup, row.names = FALSE)

# ------------------------------------------------------------
# Robustness 2: an outside reference
# Are ligands of interactions that "appear" after stimulation
# known interferon-stimulated genes? Uses the MSigDB Hallmark
# interferon alpha and gamma response gene sets, which DONA and
# the four tools never see.
# ------------------------------------------------------------
if (!requireNamespace("msigdbr", quietly = TRUE)) install.packages("msigdbr")
hallmark <- tryCatch(msigdbr::msigdbr(species = "Homo sapiens", collection = "H"),
                     error = function(e) msigdbr::msigdbr(species = "Homo sapiens", category = "H"))
isg <- unique(hallmark$gene_symbol[hallmark$gs_name %in% c("HALLMARK_INTERFERON_ALPHA_RESPONSE", "HALLMARK_INTERFERON_GAMMA_RESPONSE")])
message(length(isg), " interferon response genes")

is_isg <- function(key) vapply(strsplit(key, "_", fixed = TRUE), function(g) any(g %in% isg), logical(1))
appears <- changes[changes$change_category == "Appears", ]
appears$ligand_is_isg <- is_isg(appears$ligand_key)
appears$receptor_is_isg <- is_isg(appears$receptor_key)
# one row per distinct ligand-receptor pair, keeping its highest agreement
pair_id <- paste(appears$ligand_key, appears$receptor_key)
pairs <- data.frame(pair = unique(pair_id))
pairs$n_tools <- as.numeric(tapply(appears$n_tools, pair_id, max)[pairs$pair])
pairs$ligand_is_isg <- as.logical(tapply(appears$ligand_is_isg, pair_id, any)[pairs$pair])
pairs$support <- ifelse(pairs$n_tools >= 3, "3+ tools", ifelse(pairs$n_tools == 2, "2 tools", "1 tool"))
pairs$support <- factor(pairs$support, levels = c("1 tool", "2 tools", "3+ tools"))

isg_table <- aggregate(ligand_is_isg ~ support, pairs, function(v) c(n = length(v), isg = sum(v), fraction = mean(v)))
isg_table <- do.call(data.frame, isg_table)
names(isg_table) <- c("support", "pairs", "ligand_is_isg", "fraction_isg")
ft <- fisher.test(table(pairs$n_tools >= 3, pairs$ligand_is_isg))
isg_table$fisher_p_3plus_vs_rest <- ft$p.value
isg_table$odds_ratio_3plus_vs_rest <- unname(ft$estimate)
save_table(isg_table, "01_isg_enrichment")
cat("\nAre 'Appears' ligands known interferon-stimulated genes?\n")
print(isg_table, row.names = FALSE)

p3 <- ggplot(isg_table, aes(support, fraction_isg)) +
  geom_col(fill = "#C44E52", width = 0.6) +
  geom_text(aes(label = paste0(ligand_is_isg, "/", pairs)), vjust = -0.4, size = 3.5) +
  scale_y_continuous(labels = function(x) paste0(round(100 * x), "%"), expand = expansion(mult = c(0, 0.15))) +
  labs(x = "Tools that agree the interaction appears after stimulation",
       y = "Ligands that are interferon-stimulated genes",
       title = "Consensus changes are enriched for known interferon response genes",
       subtitle = sprintf("MSigDB Hallmark IFN-alpha/gamma response genes\nFisher's test, 3+ tools vs fewer: odds ratio %.1f, p = %.2g", ft$estimate, ft$p.value)) +
  theme_classic()
save_plot(p3, "01_isg_enrichment", width = 8, height = 5)
