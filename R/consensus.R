#' Keep chosen sender and receiver pairs
#'
#' @param source,target Character vectors of sender and receiver cell groups.
#' @param senders,receivers Cell groups to focus on. When either is `NULL`,
#'   every pair is kept.
#' @param both_directions When `TRUE`, pairs where a receiver group sends to a
#'   sender group are also kept.
#'
#' @return A logical vector.
#' @export
dona_keep_pairs <- function(source, target, senders = NULL, receivers = NULL, both_directions = TRUE) {
  if (is.null(senders) || is.null(receivers)) return(rep(TRUE, length(source)))
  keep <- source %in% senders & target %in% receivers
  if (both_directions) keep <- keep | (source %in% receivers & target %in% senders)
  keep
}

#' Rank interactions within each condition
#'
#' Adds a rank (1 is strongest) and a percentile (1 is strongest) within each
#' condition, so scores from different tools can be compared.
#'
#' @param x A data frame with a `score` column.
#' @param higher_is_better Set to `FALSE` for scores where smaller is stronger,
#'   such as LIANA's aggregate rank.
#' @param by Column used to group the ranking. Use `NULL` to rank all rows
#'   together.
#'
#' @return `x` sorted by group and rank, with `rank` and `percentile` columns.
#' @export
dona_rank_interactions <- function(x, higher_is_better = TRUE, by = "condition") {
  if (!"score" %in% colnames(x)) stop("x needs a score column.")
  x <- as.data.frame(x, stringsAsFactors = FALSE)
  if (nrow(x) == 0) {
    x$rank <- integer()
    x$percentile <- numeric()
    return(x)
  }
  group <- if (is.null(by)) rep("all", nrow(x)) else interaction(x[by], drop = TRUE, lex.order = TRUE)
  strength <- if (higher_is_better) x$score else -x$score
  x$rank <- NA_integer_
  x$percentile <- NA_real_
  for (g in unique(group)) {
    i <- which(group == g)
    o <- order(-strength[i], na.last = TRUE)
    x$rank[i[o]] <- seq_along(i)
    n <- sum(!is.na(strength[i]))
    if (n > 1) x$percentile[i] <- (rank(strength[i], ties.method = "min", na.last = "keep") - 1) / (n - 1)
    else x$percentile[i] <- ifelse(is.na(strength[i]), NA_real_, 1)
  }
  out <- x[order(as.integer(factor(group, levels = unique(group))), x$rank), , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' Find interactions supported by several tools
#'
#' Groups interactions by condition, sender, receiver and ligand and receptor
#' keys (see [dona_lr_key()]), then counts how many tools reported each one.
#'
#' @param x Long table with one row per tool and interaction. Needs `method`,
#'   `condition`, `source`, `target`, `ligand_key`, `receptor_key` and
#'   `percentile`. If `ligand` and `receptor` are present, they are kept as
#'   display names.
#' @param min_tools Minimum number of tools that must report an interaction.
#' @param aggregate_methods Methods that already combine other methods, such as
#'   LIANA. They count toward `method_count` but not `standalone_count`.
#' @param min_standalone Minimum number of standalone tools needed for an
#'   interaction to be marked as eligible.
#'
#' @return A data frame with one row per supported interaction and the columns
#'   `method_count`, `standalone_count`, `methods`, `mean_percentile`,
#'   `maximum_percentile`, `aggregate_supported` and `eligible`. An interaction
#'   is eligible when it has at least `min_standalone` standalone tools, or one
#'   fewer standalone tool plus support from an aggregate method.
#' @export
dona_find_overlaps <- function(x, min_tools = 2, aggregate_methods = "LIANA", min_standalone = 2) {
  needed <- c("method", "condition", "source", "target", "ligand_key", "receptor_key", "percentile")
  missing <- setdiff(needed, colnames(x))
  if (length(missing) > 0) stop("Missing column(s): ", paste(missing, collapse = ", "))
  x <- as.data.frame(x, stringsAsFactors = FALSE)
  x <- x[!is.na(x$ligand_key) & !is.na(x$receptor_key), , drop = FALSE]
  if (!"ligand" %in% colnames(x)) x$ligand <- x$ligand_key
  if (!"receptor" %in% colnames(x)) x$receptor <- x$receptor_key
  key_columns <- c("condition", "source", "target", "ligand_key", "receptor_key")
  if (nrow(x) == 0) return(data.frame())
  group <- do.call(paste, c(x[key_columns], sep = "\r"))
  pieces <- split(seq_len(nrow(x)), factor(group, levels = unique(group)))
  out <- do.call(rbind, lapply(pieces, function(i) {
    methods <- sort(unique(x$method[i]))
    standalone <- setdiff(methods, aggregate_methods)
    data.frame(
      x[i[1], key_columns, drop = FALSE],
      ligand = paste(unique(x$ligand[i]), collapse = "; "),
      receptor = paste(unique(x$receptor[i]), collapse = "; "),
      method_count = length(methods),
      standalone_count = length(standalone),
      methods = paste(methods, collapse = "; "),
      mean_percentile = mean(x$percentile[i], na.rm = TRUE),
      maximum_percentile = suppressWarnings(max(x$percentile[i], na.rm = TRUE)),
      aggregate_supported = any(methods %in% aggregate_methods),
      stringsAsFactors = FALSE
    )
  }))
  out <- out[out$method_count >= min_tools, , drop = FALSE]
  out$eligible <- out$standalone_count >= min_standalone |
    (out$standalone_count >= min_standalone - 1 & out$aggregate_supported)
  out <- out[order(out$condition, -out$standalone_count, -out$method_count, -out$mean_percentile), , drop = FALSE]
  out$interaction_id <- paste(out$condition, out$source, out$target, out$ligand_key, out$receptor_key, sep = " | ")
  rownames(out) <- NULL
  out
}

#' Classify interaction changes between two conditions
#'
#' For each tool, marks every interaction as `Appears` (only in the second
#' condition), `Disappears` (only in the first) or `Present_in_both`, and
#' selects the strongest interactions in each category.
#'
#' @param x Long table with `method`, `condition`, `interaction_id`, `score`,
#'   `rank` and `percentile`, plus any identifier columns to keep.
#' @param conditions The two conditions, in order (before, after).
#' @param top_n Number of interactions marked as selected per tool and
#'   category.
#' @param id_columns Columns that identify an interaction.
#'
#' @return A wide data frame with score, rank and percentile columns for each
#'   condition, plus `change_category`, `score_change`, `relative_change`,
#'   `ranking_value`, `category_rank` and `selected`.
#' @export
dona_classify_changes <- function(x, conditions, top_n = 2,
                                  id_columns = c("method", "interaction_id", "source", "target", "ligand", "receptor", "ligand_key", "receptor_key")) {
  if (length(conditions) != 2) stop("conditions must contain exactly two values.")
  id_columns <- intersect(id_columns, colnames(x))
  value_columns <- c("score", "rank", "percentile")
  x <- as.data.frame(x, stringsAsFactors = FALSE)
  x <- x[x$condition %in% conditions, c(id_columns, "condition", value_columns), drop = FALSE]
  wide <- unique(x[id_columns])
  key <- do.call(paste, c(wide[c("method", "interaction_id")], sep = "\r"))
  for (k in seq_along(conditions)) {
    part <- x[x$condition == conditions[k], , drop = FALSE]
    part_key <- do.call(paste, c(part[c("method", "interaction_id")], sep = "\r"))
    m <- match(key, part_key)
    for (v in value_columns) wide[[paste0(v, "_", conditions[k])]] <- part[[v]][m]
  }
  s1 <- wide[[paste0("score_", conditions[1])]]
  s2 <- wide[[paste0("score_", conditions[2])]]
  wide$change_category <- ifelse(!is.na(s1) & is.na(s2), "Disappears", ifelse(is.na(s1) & !is.na(s2), "Appears", "Present_in_both"))
  wide$score_change <- s2 - s1
  wide$relative_change <- wide$score_change / pmax(abs(s1), .Machine$double.eps)
  wide$ranking_value <- pmax(wide[[paste0("percentile_", conditions[1])]], wide[[paste0("percentile_", conditions[2])]], na.rm = TRUE)
  group <- paste(wide$method, wide$change_category, sep = "\r")
  wide$category_rank <- NA_integer_
  for (g in unique(group)) {
    i <- which(group == g)
    wide$category_rank[i[order(-wide$ranking_value[i], na.last = TRUE)]] <- seq_along(i)
  }
  wide$selected <- wide$category_rank <= top_n
  wide <- wide[order(wide$method, wide$change_category, wide$category_rank), , drop = FALSE]
  rownames(wide) <- NULL
  wide
}

#' Make cell group names easier to read in plots
#'
#' @param x Character vector of cell group names.
#' @param remove Regular expressions to delete from the names, for example
#'   `c("^Normal_", "^Malignant_")`.
#' @param underscores_to_spaces Replace `_` with spaces.
#'
#' @return A character vector.
#' @export
dona_clean_labels <- function(x, remove = NULL, underscores_to_spaces = TRUE) {
  x <- as.character(x)
  for (pattern in remove) x <- gsub(pattern, "", x)
  if (underscores_to_spaces) x <- gsub("_", " ", x, fixed = TRUE)
  x
}

#' Compare matching on tool names with matching on genes
#'
#' Shows how many cross-tool overlaps are found when interactions are matched
#' on the names each tool reports, compared with matching on gene-based keys
#' (see [dona_lr_key()]). Interactions found only with gene matching are
#' usually complexes that the tools name differently.
#'
#' @inheritParams dona_find_overlaps
#'
#' @return A list with `summary` (one row per condition, including how many
#'   overlaps involving complexes name matching misses) and `gained` (the
#'   overlaps that gene matching finds or supports with more tools than
#'   name matching does).
#' @export
dona_matching_report <- function(x, min_tools = 2, aggregate_methods = "LIANA", min_standalone = 2) {
  x <- as.data.frame(x, stringsAsFactors = FALSE)
  x <- x[!is.na(x$ligand_key) & !is.na(x$receptor_key), , drop = FALSE]
  by_key <- dona_find_overlaps(x, min_tools = min_tools, aggregate_methods = aggregate_methods, min_standalone = min_standalone)

  name_id <- paste(x$condition, x$source, x$target, x$ligand, x$receptor, sep = "\r")
  name_counts <- tapply(x$method, name_id, function(m) length(unique(m)))
  x$name_support <- as.integer(name_counts[name_id])
  key_id <- paste(x$condition, x$source, x$target, x$ligand_key, x$receptor_key, sep = " | ")
  best_name_support <- tapply(x$name_support, key_id, max)

  if (nrow(by_key) > 0) {
    by_key$name_support <- as.integer(best_name_support[by_key$interaction_id])
    by_key$involves_complex <- grepl("_", by_key$ligand_key) | grepl("_", by_key$receptor_key)
    by_key$found_by_names <- by_key$name_support >= min_tools
  }
  gained <- by_key[nrow(by_key) > 0 & by_key$method_count > by_key$name_support, , drop = FALSE]
  rownames(gained) <- NULL

  conditions <- unique(x$condition)
  summary <- do.call(rbind, lapply(conditions, function(cond) {
    k <- by_key[by_key$condition == cond, , drop = FALSE]
    n_name <- sum(name_counts[startsWith(names(name_counts), paste0(cond, "\r"))] >= min_tools)
    data.frame(
      condition = cond,
      overlaps_by_name = n_name,
      overlaps_by_gene = nrow(k),
      new_overlaps = sum(!k$found_by_names),
      more_tools_agree = sum(k$found_by_names & k$method_count > k$name_support),
      overlaps_with_complexes = sum(k$involves_complex),
      complex_overlaps_missed_by_names = sum(k$involves_complex & !k$found_by_names),
      stringsAsFactors = FALSE
    )
  }))
  list(summary = summary, gained = gained)
}

#' Find condition changes that several tools agree on
#'
#' Takes the per-tool change calls from [dona_classify_changes()] and counts,
#' for each interaction, how many tools put it in the same change category
#' (`Appears`, `Disappears` or `Present_in_both`). Interactions are matched on
#' ligand and receptor keys, so complexes match across tools.
#'
#' The default asks for three tools rather than two. Across two datasets,
#' changes called by two tools were no better supported by the measured
#' expression change than changes called by a single tool, while changes
#' called by three or more were clearly better supported. Two of the four
#' tools share scoring methods, so agreement between two of them is often
#' not independent evidence.
#'
#' @param x Output of [dona_classify_changes()]. Needs `method`, `source`,
#'   `target`, `ligand_key`, `receptor_key` and `change_category`.
#' @param min_tools Minimum number of tools that must agree. Use 2 for the
#'   wider, noisier list.
#' @param categories Change categories to keep.
#'
#' @return A data frame with one row per interaction and category, with
#'   `n_tools`, `methods` and `mean_ranking_value`, sorted by agreement.
#' @export
dona_consensus_changes <- function(x, min_tools = 3, categories = c("Appears", "Disappears")) {
  needed <- c("method", "source", "target", "ligand_key", "receptor_key", "change_category")
  missing <- setdiff(needed, colnames(x))
  if (length(missing) > 0) stop("Missing column(s): ", paste(missing, collapse = ", "))
  x <- as.data.frame(x, stringsAsFactors = FALSE)
  x <- x[x$change_category %in% categories & !is.na(x$ligand_key) & !is.na(x$receptor_key), , drop = FALSE]
  if (!"ranking_value" %in% colnames(x)) x$ranking_value <- NA_real_
  if (nrow(x) == 0) {
    return(data.frame(change_category = character(), source = character(), target = character(),
                      ligand_key = character(), receptor_key = character(), n_tools = integer(),
                      methods = character(), mean_ranking_value = numeric()))
  }
  key_columns <- c("change_category", "source", "target", "ligand_key", "receptor_key")
  group <- do.call(paste, c(x[key_columns], sep = "\r"))
  pieces <- split(seq_len(nrow(x)), factor(group, levels = unique(group)))
  out <- do.call(rbind, lapply(pieces, function(i) {
    methods <- sort(unique(x$method[i]))
    data.frame(x[i[1], key_columns, drop = FALSE], n_tools = length(methods),
               methods = paste(methods, collapse = "; "),
               mean_ranking_value = mean(x$ranking_value[i], na.rm = TRUE), stringsAsFactors = FALSE)
  }))
  out <- out[out$n_tools >= min_tools, , drop = FALSE]
  out <- out[order(out$change_category, -out$n_tools, -out$mean_ranking_value), , drop = FALSE]
  rownames(out) <- NULL
  out
}
