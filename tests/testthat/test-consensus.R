make_long <- function() {
  data.frame(
    method = c("CellChat", "CellPhoneDB", "LIANA", "SingleCellSignalR", "CellChat", "LIANA"),
    condition = "pre",
    source = c("Blast", "Blast", "Blast", "Blast", "NK", "NK"),
    target = c("NK", "NK", "NK", "NK", "Blast", "Blast"),
    ligand = c("TGFB1", "TGFB1", "TGFB1", "TNF", "CD58", "CD58"),
    receptor = c("TGFbR1_R2", "TGFbeta_receptor1", "TGFBR1_TGFBR2", "TNFRSF1A", "CD2", "CD2"),
    ligand_key = c("TGFB1", "TGFB1", "TGFB1", "TNF", "CD58", "CD58"),
    receptor_key = c("TGFBR1_TGFBR2", "TGFBR1_TGFBR2", "TGFBR1_TGFBR2", "TNFRSF1A", "CD2", "CD2"),
    percentile = c(0.9, 0.8, 0.7, 0.5, 0.6, 0.4),
    stringsAsFactors = FALSE
  )
}

test_that("overlaps are matched on keys, not on each tool's names", {
  out <- dona_find_overlaps(make_long())
  tgfb <- out[out$ligand_key == "TGFB1", ]
  expect_equal(nrow(tgfb), 1)
  expect_equal(tgfb$method_count, 3)
  expect_equal(tgfb$standalone_count, 2)
  expect_true(tgfb$eligible)
})

test_that("an aggregate method plus one standalone tool is eligible", {
  out <- dona_find_overlaps(make_long())
  cd58 <- out[out$ligand_key == "CD58", ]
  expect_equal(cd58$standalone_count, 1)
  expect_true(cd58$aggregate_supported)
  expect_true(cd58$eligible)
  stricter <- dona_find_overlaps(make_long(), min_standalone = 3)
  expect_false(stricter$eligible[stricter$ligand_key == "CD58"])
})

test_that("min_tools controls which interactions are kept", {
  expect_false("TNF" %in% dona_find_overlaps(make_long())$ligand_key)
  expect_true("TNF" %in% dona_find_overlaps(make_long(), min_tools = 1)$ligand_key)
  expect_equal(nrow(dona_find_overlaps(make_long(), min_tools = 4)), 0)
})

test_that("ranking works both ways and per condition", {
  x <- data.frame(condition = c("a", "a", "a", "b"), score = c(1, 3, 2, 5))
  up <- dona_rank_interactions(x)
  expect_equal(up$score[up$condition == "a"], c(3, 2, 1))
  expect_equal(up$percentile[up$condition == "a"], c(1, 0.5, 0))
  expect_equal(up$percentile[up$condition == "b"], 1)
  down <- dona_rank_interactions(x, higher_is_better = FALSE)
  expect_equal(down$score[down$condition == "a"], c(1, 2, 3))
  expect_equal(down$percentile[down$condition == "a"], c(1, 0.5, 0))
})

test_that("changes between two conditions are classified", {
  x <- data.frame(
    method = "CellChat",
    interaction_id = c("i1", "i1", "i2", "i3"),
    condition = c("pre", "post", "pre", "post"),
    score = c(0.2, 0.5, 0.3, 0.1),
    rank = c(2, 1, 1, 2),
    percentile = c(0, 1, 1, 0)
  )
  out <- dona_classify_changes(x, c("pre", "post"), top_n = 1)
  expect_equal(out$change_category[out$interaction_id == "i1"], "Present_in_both")
  expect_equal(out$change_category[out$interaction_id == "i2"], "Disappears")
  expect_equal(out$change_category[out$interaction_id == "i3"], "Appears")
  expect_equal(out$score_change[out$interaction_id == "i1"], 0.3)
  expect_true(all(out$selected))
  expect_error(dona_classify_changes(x, "pre"))
})

test_that("focus pairs and labels behave", {
  keep <- dona_keep_pairs(c("Blast", "NK", "T"), c("NK", "Blast", "NK"), senders = "Blast", receivers = "NK")
  expect_equal(keep, c(TRUE, TRUE, FALSE))
  expect_equal(dona_keep_pairs(c("Blast", "NK"), c("NK", "Blast"), "Blast", "NK", both_directions = FALSE), c(TRUE, FALSE))
  expect_true(all(dona_keep_pairs(c("A", "B"), c("B", "A"))))
  expect_equal(dona_clean_labels("Normal_NK_cells", remove = "^Normal_"), "NK cells")
})

test_that("the matching report counts what gene matching adds", {
  rep <- dona_matching_report(make_long())
  expect_equal(rep$summary$overlaps_by_name, 1)   # only CD58-CD2 shares names
  expect_equal(rep$summary$overlaps_by_gene, 2)   # TGFB1-TGFBR1_TGFBR2 found too
  expect_equal(rep$summary$new_overlaps, 1)
  expect_equal(rep$summary$overlaps_with_complexes, 1)
  expect_equal(rep$gained$ligand_key, "TGFB1")
  expect_equal(rep$gained$name_support, 1)
  expect_equal(rep$gained$method_count, 3)
})

test_that("gene matching can add tools to an overlap names already found", {
  x <- make_long()
  x$receptor[2] <- "TGFBR1_TGFBR2"   # CellPhoneDB and LIANA now share a name
  rep <- dona_matching_report(x)
  expect_equal(rep$summary$new_overlaps, 0)
  expect_equal(rep$summary$more_tools_agree, 1)
})

test_that("consensus changes count tools that agree on the same change", {
  x <- data.frame(
    method = c("CellChat", "CellPhoneDB", "LIANA", "SingleCellSignalR", "CellChat", "LIANA"),
    source = "Mono", target = "CD8 T",
    ligand_key = c("CXCL10", "CXCL10", "CXCL10", "CXCL10", "TGFB1", "TGFB1"),
    receptor_key = c("CXCR3", "CXCR3", "CXCR3", "CXCR3", "TGFBR1_TGFBR2", "TGFBR1_TGFBR2"),
    change_category = c("Appears", "Appears", "Appears", "Present_in_both", "Disappears", "Appears"),
    ranking_value = c(0.9, 0.8, 0.7, 0.5, 0.4, 0.3)
  )
  out <- dona_consensus_changes(x, min_tools = 1)
  cx <- out[out$ligand_key == "CXCL10" & out$change_category == "Appears", ]
  expect_equal(cx$n_tools, 3)
  expect_equal(cx$methods, "CellChat; CellPhoneDB; LIANA")
  expect_false(any(out$change_category == "Present_in_both"))
  expect_equal(nrow(dona_consensus_changes(x, min_tools = 2)), 1)
  expect_equal(nrow(dona_consensus_changes(x[0, ], min_tools = 2)), 0)
})

test_that("the matching report counts complexes missed by names", {
  rep <- dona_matching_report(make_long())
  expect_equal(rep$summary$complex_overlaps_missed_by_names, 1)
})

test_that("dona_consensus_changes asks for three tools by default", {
  x <- data.frame(
    method = c("CellChat", "CellPhoneDB", "LIANA", "CellChat", "LIANA"),
    source = "A", target = "B",
    ligand_key = c("L1", "L1", "L1", "L2", "L2"),
    receptor_key = "R1",
    change_category = "Appears",
    stringsAsFactors = FALSE
  )
  # L1 has three tools, L2 has two
  expect_equal(dona_consensus_changes(x)$ligand_key, "L1")
  expect_setequal(dona_consensus_changes(x, min_tools = 2)$ligand_key, c("L1", "L2"))
})
