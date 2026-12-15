# ============================================================
# Script: 08_cross_patient_reproducibility.R
#
# Purpose:
# This script tests the main claim behind DONA: that combining
# four tools gives interactions that are more reproducible than
# the ones any single tool reports.
#
# For every patient it takes the top interactions of each tool
# and the top interactions of the DONA consensus, then measures
# how much two patients of the same cohort agree. Equal-sized
# lists are used so that no method is favoured by list length.
#
# It uses the per-patient runs made by 05_paml_patients.R and
# 07_adult_aml_patients.R, so nothing is rerun here.
#
# Output:
# Tables and figures saved to:
# the folder set in paper_config.R
# ============================================================

# load paper settings
source("paper_config.R")

# cohorts to include, with the condition used for the comparison
cohorts <- c("Paediatric AML" = file.path(paper_output, "paml_patient_runs"),
             "Adult AML" = file.path(paper_output, "adult_aml_patient_runs"))
baseline_condition <- "Diagnosis"
list_sizes <- c(50, 100, 200)

cohorts <- cohorts[dir.exists(cohorts)]
if (length(cohorts) == 0) stop("No patient runs found. Run 05_paml_patients.R or 07_adult_aml_patients.R first.")

# ------------------------------------------------------------
# Part 1: read the ranked interactions of every patient
# ------------------------------------------------------------

# one text label per interaction, e.g. "B | NK | HLA-E | KLRC1_KLRD1"
interaction_label <- function(data) paste(data$source, data$target, data$ligand_key, data$receptor_key, sep = " | ")

# top interactions of one tool, best first
top_interactions <- function(ranked, method_name, n) {
  ranked %>% filter(method == method_name, !is.na(ligand_key), !is.na(receptor_key)) %>% arrange(rank) %>% interaction_label() %>% unique() %>% head(n)
}

# top interactions of the DONA consensus, best first
# (dona_find_overlaps already orders them by how many tools agree)
top_consensus <- function(ranked, n) {
  overlaps <- dona_find_overlaps(ranked, min_tools = 2)
  interaction_label(overlaps[overlaps$eligible, ]) %>% unique() %>% head(n)
}

patient_lists <- bind_rows(lapply(names(cohorts), function(cohort) {
  run_folders <- list.dirs(cohorts[[cohort]], recursive = FALSE)
  bind_rows(lapply(run_folders, function(run_folder) {
    ranked_file <- file.path(run_folder, "results", "comparison", "all_tools_ranked_interactions_long.csv")
    if (!file.exists(ranked_file)) return(NULL)
    ranked <- read.csv(ranked_file, stringsAsFactors = FALSE, check.names = FALSE)
    # two-condition runs are cut down to the baseline, single-condition runs are used as they are
    if ("condition" %in% colnames(ranked) && baseline_condition %in% ranked$condition) ranked <- ranked[ranked$condition == baseline_condition, , drop = FALSE]
    if (nrow(ranked) == 0) return(NULL)
    methods <- sort(unique(ranked$method))
    bind_rows(lapply(c(methods, "DONA consensus"), function(method_name) {
      interactions <- if (method_name == "DONA consensus") top_consensus(ranked, max(list_sizes)) else top_interactions(ranked, method_name, max(list_sizes))
      if (length(interactions) == 0) return(NULL)
      data.frame(cohort = cohort, patient = basename(run_folder), method = method_name,
                 position = seq_along(interactions), interaction = interactions, stringsAsFactors = FALSE)
    }))
  }))
}))

if (nrow(patient_lists) == 0) stop("No ranked interactions found in the patient runs.")
cat("Patients read:\n")
print(patient_lists %>% distinct(cohort, patient) %>% count(cohort))

# how long each method's list is, which decides how many patients can be compared
cat("\nInteractions available per patient (median):\n")
print(patient_lists %>% count(cohort, patient, method) %>% group_by(cohort, method) %>% summarise(median_available = median(n), .groups = "drop"))

# ------------------------------------------------------------
# Part 2: agreement between patients
# ------------------------------------------------------------

# share of interactions found in both lists (Jaccard index)
jaccard <- function(a, b) length(intersect(a, b)) / length(union(a, b))

reproducibility <- bind_rows(lapply(list_sizes, function(n) {
  bind_rows(lapply(names(cohorts), function(cohort) {
    cohort_lists <- patient_lists %>% filter(cohort == !!cohort, position <= n)
    bind_rows(lapply(unique(cohort_lists$method), function(method_name) {
      by_patient <- cohort_lists %>% filter(method == method_name) %>% group_by(patient) %>% summarise(interactions = list(interaction), size = n(), .groups = "drop")
      # only patients with a full list, so every method is compared at the same length
      by_patient <- by_patient %>% filter(size == n)
      if (nrow(by_patient) < 2) return(NULL)
      pairs <- t(combn(nrow(by_patient), 2))
      scores <- apply(pairs, 1, function(pair) jaccard(by_patient$interactions[[pair[1]]], by_patient$interactions[[pair[2]]]))
      data.frame(cohort = cohort, method = method_name, list_size = n, patients = nrow(by_patient),
                 pairs = length(scores), mean_jaccard = mean(scores), sd_jaccard = sd(scores), stringsAsFactors = FALSE)
    }))
  }))
}))
save_table(reproducibility, "08_cross_patient_reproducibility")
print(reproducibility %>% arrange(cohort, list_size, desc(mean_jaccard)))

# is the consensus better than each single tool? (paired over patient pairs)
comparison <- bind_rows(lapply(list_sizes, function(n) {
  bind_rows(lapply(names(cohorts), function(cohort) {
    cohort_lists <- patient_lists %>% filter(cohort == !!cohort, position <= n)
    sets <- split(cohort_lists, list(cohort_lists$method, cohort_lists$patient), drop = TRUE)
    patients <- sort(unique(cohort_lists$patient))
    methods <- setdiff(unique(cohort_lists$method), "DONA consensus")
    pair_scores <- function(method_name) {
      usable <- patients[sapply(patients, function(p) !is.null(sets[[paste(method_name, p, sep = ".")]]) && nrow(sets[[paste(method_name, p, sep = ".")]]) == n)]
      if (length(usable) < 2) return(NULL)
      pairs <- t(combn(length(usable), 2))
      data.frame(pair = paste(usable[pairs[, 1]], usable[pairs[, 2]]),
                 score = apply(pairs, 1, function(pair) jaccard(sets[[paste(method_name, usable[pair[1]], sep = ".")]]$interaction,
                                                                sets[[paste(method_name, usable[pair[2]], sep = ".")]]$interaction)),
                 stringsAsFactors = FALSE)
    }
    consensus_scores <- pair_scores("DONA consensus")
    if (is.null(consensus_scores)) return(NULL)
    bind_rows(lapply(methods, function(method_name) {
      tool_scores <- pair_scores(method_name)
      if (is.null(tool_scores)) return(NULL)
      shared <- intersect(consensus_scores$pair, tool_scores$pair)
      if (length(shared) < 3) return(NULL)
      a <- consensus_scores$score[match(shared, consensus_scores$pair)]
      b <- tool_scores$score[match(shared, tool_scores$pair)]
      data.frame(cohort = cohort, list_size = n, method = method_name, pairs = length(shared),
                 consensus_mean = mean(a), tool_mean = mean(b),
                 p_value = wilcox.test(a, b, paired = TRUE, exact = FALSE)$p.value, stringsAsFactors = FALSE)
    }))
  }))
}))
if (nrow(comparison) > 0) {
  comparison$fdr <- p.adjust(comparison$p_value, method = "BH")
  save_table(comparison, "08_consensus_vs_single_tools")
  cat("\nDONA consensus against each tool on its own:\n")
  print(comparison)
}

# ------------------------------------------------------------
# Part 3: figure
# ------------------------------------------------------------

plot_data <- reproducibility %>% mutate(method = factor(method, levels = c(setdiff(sort(unique(method)), "DONA consensus"), "DONA consensus")),
                                        list_size_label = factor(paste("Top", list_size), levels = paste("Top", list_sizes)))

reproducibility_plot <- ggplot(plot_data, aes(x = method, y = mean_jaccard, fill = method)) + geom_col(width = 0.7) + facet_grid(cohort ~ list_size_label) + scale_fill_manual(values = tool_colours, guide = "none") + theme_classic() + theme(axis.text.x = element_text(angle = 35, hjust = 1)) + labs(title = "Do the same interactions turn up in different patients?", subtitle = "Mean agreement between two patients of the same cohort, equal list lengths", x = NULL, y = "Agreement between patients (Jaccard)")
save_plot(reproducibility_plot, "08_cross_patient_reproducibility", width = 9, height = 6)

# ------------------------------------------------------------
# Part 4: how much gene-level matching adds in each cohort
# ------------------------------------------------------------

matching <- bind_rows(lapply(names(cohorts), function(cohort) {
  bind_rows(lapply(list.dirs(cohorts[[cohort]], recursive = FALSE), function(run_folder) {
    summary_file <- file.path(run_folder, "results", "comparison", "overlaps", "matching_report_summary.csv")
    if (!file.exists(summary_file)) return(NULL)
    read.csv(summary_file, stringsAsFactors = FALSE) %>% mutate(cohort = cohort, patient = basename(run_folder))
  }))
}))

if (nrow(matching) > 0) {
  matching_summary <- matching %>%
    group_by(cohort) %>%
    summarise(patients = n_distinct(patient),
              overlaps_by_name = sum(overlaps_by_name), overlaps_by_gene = sum(overlaps_by_gene),
              extra_percent = round(100 * (sum(overlaps_by_gene) - sum(overlaps_by_name)) / sum(overlaps_by_name), 1),
              complex_overlaps = sum(overlaps_with_complexes),
              complex_missed_by_names = sum(complex_overlaps_missed_by_names),
              complex_missed_percent = round(100 * sum(complex_overlaps_missed_by_names) / sum(overlaps_with_complexes), 1),
              .groups = "drop")
  save_table(matching_summary, "08_matching_by_cohort")
  cat("\nGene-level matching against name matching, per cohort:\n")
  print(matching_summary)
}
