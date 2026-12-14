test_that("single genes and LIANA style complexes become sorted keys", {
  expect_equal(dona_lr_key(c("TGFB1", "ITGB1_ITGA4", "itga4_itgb1")), c("TGFB1", "ITGA4_ITGB1", "ITGA4_ITGB1"))
})

test_that("named complexes are replaced by their subunits", {
  map <- list(TGFbR1_R2 = c("TGFBR1", "TGFBR2"), TGFbeta_receptor1 = c("TGFBR2", "TGFBR1"))
  keys <- dona_lr_key(c("TGFbR1_R2", "complex:TGFbeta_receptor1", "TGFBR1_TGFBR2"), map)
  expect_equal(keys, rep("TGFBR1_TGFBR2", 3))
})

test_that("CellChat complexes are not split into fake genes", {
  map <- list(TGFbR1_R2 = c("TGFBR1", "TGFBR2"))
  expect_equal(dona_lr_genes("TGFbR1_R2", map)[[1]], c("TGFBR1", "TGFBR2"))
})

test_that("empty names give NA keys", {
  expect_true(all(is.na(dona_lr_key(c("", NA, "simple:")))))
  expect_equal(dona_lr_key("simple:TNF"), "TNF")
})

test_that("a CellChat complex table becomes a map", {
  complex <- data.frame(subunit_1 = c("TGFBR1", "ITGA4"), subunit_2 = c("TGFBR2", "ITGB1"), subunit_3 = c("", NA),
                        row.names = c("TGFbR1_R2", "a4b1_complex"))
  map <- dona_complex_map_cellchat(complex)
  expect_equal(map$TGFbR1_R2, c("TGFBR1", "TGFBR2"))
  expect_equal(map$a4b1_complex, c("ITGA4", "ITGB1"))
})

test_that("a CellPhoneDB database becomes a map", {
  folder <- tempfile("cpdb-")
  dir.create(folder)
  write.csv(data.frame(id_complex_composition = 0:1, complex_multidata_id = c(10, 10), protein_multidata_id = c(1, 2), total_protein = 2),
            file.path(folder, "complex_composition_table.csv"), row.names = FALSE)
  write.csv(data.frame(id_multidata = c(1, 2, 10), name = c("P1", "P2", "TGFbeta_receptor1")),
            file.path(folder, "multidata_table.csv"), row.names = FALSE)
  write.csv(data.frame(id_protein = c(100, 200), protein_name = c("A", "B"), protein_multidata_id = c(1, 2)),
            file.path(folder, "protein_table.csv"), row.names = FALSE)
  write.csv(data.frame(id_gene = 0:1, gene_name = c("TGFBR1", "TGFBR2"), hgnc_symbol = c("TGFBR1", "TGFBR2"), protein_id = c(100, 200)),
            file.path(folder, "gene_table.csv"), row.names = FALSE)
  zip_file <- tempfile(fileext = ".zip")
  old <- setwd(folder)
  on.exit(setwd(old), add = TRUE)
  utils::zip(zip_file, list.files(), flags = "-q")
  setwd(old)
  map <- dona_complex_map_cellphonedb(zip_file)
  expect_equal(map$TGFbeta_receptor1, c("TGFBR1", "TGFBR2"))
})

test_that("the bundled CellPhoneDB database can be read", {
  zip_file <- file.path(dona_pipeline_path(), "resources", "cellphonedb.zip")
  skip_if_not(file.exists(zip_file))
  map <- dona_complex_map_cellphonedb(zip_file)
  expect_gt(length(map), 50)
  expect_true(all(lengths(map) >= 1))
})
