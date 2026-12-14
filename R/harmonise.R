#' Build a complex map from a CellPhoneDB database zip
#'
#' Reads the complex composition tables inside a CellPhoneDB database file and
#' returns the gene symbols that make up each complex. DONA uses this to turn
#' CellPhoneDB complex names (for example `TGFbeta_receptor1`) into gene
#' symbols that can be compared with the other tools.
#'
#' @param zip_file Path to a CellPhoneDB database zip (version 4 or 5 format).
#'
#' @return A named list. Names are complex names and values are character
#'   vectors of HGNC gene symbols.
#' @export
dona_complex_map_cellphonedb <- function(zip_file) {
  if (!file.exists(zip_file)) stop("CellPhoneDB database not found: ", zip_file)
  folder <- tempfile("dona-cpdb-")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  needed <- c("complex_composition_table.csv", "multidata_table.csv", "protein_table.csv", "gene_table.csv")
  utils::unzip(zip_file, files = needed, exdir = folder, junkpaths = TRUE)
  missing <- needed[!file.exists(file.path(folder, needed))]
  if (length(missing) > 0) stop("The CellPhoneDB zip is missing: ", paste(missing, collapse = ", "))
  read <- function(x) utils::read.csv(file.path(folder, x), stringsAsFactors = FALSE, check.names = FALSE)
  composition <- read("complex_composition_table.csv")
  multidata <- read("multidata_table.csv")
  protein <- read("protein_table.csv")
  gene <- read("gene_table.csv")

  symbol_column <- if ("hgnc_symbol" %in% colnames(gene)) "hgnc_symbol" else "gene_name"
  protein_genes <- split(gene[[symbol_column]], gene$protein_id)
  protein$genes <- protein_genes[as.character(protein$id_protein)]

  complex_names <- multidata$name[match(composition$complex_multidata_id, multidata$id_multidata)]
  subunit_genes <- protein$genes[match(composition$protein_multidata_id, protein$protein_multidata_id)]
  map <- tapply(seq_along(complex_names), complex_names, function(i) {
    genes <- unlist(subunit_genes[i], use.names = FALSE)
    sort(unique(genes[!is.na(genes) & nzchar(genes)]))
  }, simplify = FALSE)
  map <- map[lengths(map) > 0]
  stats::setNames(as.list(map), names(map))
}

#' Build a complex map from a CellChat database
#'
#' @param complex_table The `complex` table of a CellChat database, for
#'   example `cellchat_object@DB$complex` or `CellChatDB.human$complex`.
#'   Row names are complex names and the `subunit_*` columns hold genes.
#'
#' @return A named list of character vectors of gene symbols.
#' @export
dona_complex_map_cellchat <- function(complex_table) {
  if (is.null(complex_table) || nrow(complex_table) == 0) return(list())
  subunit_columns <- grep("^subunit", colnames(complex_table), value = TRUE)
  if (length(subunit_columns) == 0) stop("No subunit columns were found in the CellChat complex table.")
  map <- lapply(seq_len(nrow(complex_table)), function(i) {
    genes <- as.character(unlist(complex_table[i, subunit_columns], use.names = FALSE))
    sort(unique(genes[!is.na(genes) & nzchar(trimws(genes))]))
  })
  names(map) <- rownames(complex_table)
  map[lengths(map) > 0]
}

#' Convert ligand or receptor names into gene symbols
#'
#' Each tool names ligands and receptors differently. Single genes are kept as
#' they are. Names found in `complex_map` are replaced by their subunit genes.
#' Any other name containing `_` is treated as a set of genes joined by `_`, as
#' in LIANA (`ITGA4_ITGB1`). CellPhoneDB prefixes such as `complex:` and
#' `simple:` are removed.
#'
#' @param x Character vector of ligand or receptor names.
#' @param complex_map Optional named list from [dona_complex_map_cellphonedb()]
#'   or [dona_complex_map_cellchat()].
#'
#' @return A list with one character vector of gene symbols per element of `x`.
#' @export
dona_lr_genes <- function(x, complex_map = NULL) {
  x <- sub("^(simple|complex):", "", trimws(as.character(x)))
  lapply(x, function(name) {
    if (is.na(name) || !nzchar(name)) return(character())
    if (!is.null(complex_map) && name %in% names(complex_map)) return(complex_map[[name]])
    genes <- trimws(strsplit(name, "_", fixed = TRUE)[[1]])
    unique(genes[nzchar(genes)])
  })
}

#' Make a tool-independent key for a ligand or receptor
#'
#' The key is the sorted, upper-case set of gene symbols joined by `_`, so the
#' same complex gets the same key whatever tool reported it. DONA matches
#' interactions across tools on these keys.
#'
#' @inheritParams dona_lr_genes
#'
#' @return A character vector the same length as `x`. Names that cannot be
#'   resolved to any gene give `NA`.
#' @export
#' @examples
#' dona_lr_key(c("TGFB1", "ITGB1_ITGA4", "complex:my_complex"),
#'             complex_map = list(my_complex = c("TGFBR2", "TGFBR1")))
dona_lr_key <- function(x, complex_map = NULL) {
  vapply(dona_lr_genes(x, complex_map), function(genes) {
    if (length(genes) == 0) return(NA_character_)
    paste(sort(unique(toupper(genes))), collapse = "_")
  }, character(1))
}
