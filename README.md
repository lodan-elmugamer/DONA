# DONA: Decoding Overlapping Networks for Ligand-Receptor Analysis

<!-- badges: start -->
[![R-CMD-check](https://github.com/lodan-elmugamer/DONA/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/lodan-elmugamer/DONA/actions/workflows/R-CMD-check.yaml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25204983.svg)](https://doi.org/10.5281/zenodo.25204983)
<!-- badges: end -->

Different cell-cell communication tools often disagree. DONA runs four of them on the same annotated Seurat object, puts their results on a common scale and tells you which interactions they agree on and which are actually expressed by the cells involved.

DONA runs **CellChat**, **CellPhoneDB**, **LIANA** and **SingleCellSignalR**, then:

1. ranks each tool's interactions within each condition and converts scores to percentiles,
2. translates every ligand and receptor into its genes, so a complex is matched across tools even when each tool names it differently (for example CellChat's `TGFbR1_R2`, CellPhoneDB's `TGFbeta_receptor1` and LIANA's `TGFBR1_TGFBR2`),
3. finds interactions supported by several tools,
4. checks that the ligand genes are expressed in the sending cells and the receptor genes in the receiving cells,
5. compares two conditions (for example before and after treatment) and labels interactions as appearing, disappearing or present in both,
6. reports which of those changes several tools agree on.

DONA was developed for an MSc thesis at the University of Edinburgh on therapy-associated changes in cell-cell communication in paediatric acute myeloid leukaemia.

## Installation

```r
install.packages("remotes")
remotes::install_github("lodan-elmugamer/DONA")
library(DONA)

# see which pipeline packages still need installing
dona_check_dependencies()
```

CellPhoneDB runs in Python. Install it in a virtual environment with `pip install cellphonedb`.

## Running an analysis

Copy the pipeline into a new folder:

```r
dona_copy_pipeline("my_DONA_analysis")
```

Open `my_DONA_analysis/config.R` and set at least:

- `seurat_file`: path to your Seurat object (`.rds`)
- `results_folder`: where results are written
- `celltype_column`: the metadata column with cell groups
- `condition_column` and `condition_names`: optional, for comparing conditions

The same file holds the thresholds and the optional sender and receiver groups to focus on. The ones worth knowing about are `pvalue_cutoff`, `min_tools` for how many tools must report an interaction, and `min_tools_changes` for how many must agree on a condition change.

Then run the whole thing in one call:

```r
dona_run_all("my_DONA_analysis", venv = "/path/to/cellphonedb-venv")
```

Or run the three stages separately, which is useful when one of them fails:

```r
# CellChat, LIANA and SingleCellSignalR, and the CellPhoneDB input files
dona_run("my_DONA_analysis")

# CellPhoneDB (needs Bash and a Python environment)
dona_run_cellphonedb("my_DONA_analysis", venv = "/path/to/cellphonedb-venv")

# ranking, plots, cross-tool overlaps and expression checks
dona_run_downstream("my_DONA_analysis")
```

## Using the consensus functions directly

The matching and ranking steps are package functions, so you can use them on results from your own runs:

```r
cpdb_map <- dona_complex_map_cellphonedb("cellphonedb.zip")
dona_lr_key(c("TGFbeta_receptor1", "TGFBR2_TGFBR1"), cpdb_map)
#> "TGFBR1_TGFBR2" "TGFBR1_TGFBR2"

ranked <- dona_rank_interactions(my_tool_results, higher_is_better = TRUE)
overlaps <- dona_find_overlaps(all_tools_long, min_tools = 2)
changes <- dona_classify_changes(all_tools_long, c("diagnosis", "relapse"))

# condition changes that several tools agree on
dona_consensus_changes(changes)

# how many overlaps matching on genes finds that matching on names misses
dona_matching_report(all_tools_long)$summary
```

`dona_consensus_changes()` asks for three agreeing tools by default. Changes called by only two tools were no better supported by the measured expression change than changes called by a single tool, partly because LIANA re-implements scoring from two of the other tools, so two of them agreeing is not always independent evidence.

## Citation

If you use DONA, please cite it:

> Elmugamer, L. (2026). DONA: Decoding Overlapping Networks for Ligand-Receptor Analysis (Version 0.2.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25204983

## Author

Lodan Elmugamer
