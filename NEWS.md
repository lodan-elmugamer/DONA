# DONA (development version)

- New `dona_run_all()` runs the whole pipeline in one call.
- New `dona_consensus_changes()` finds condition changes (appearing or disappearing interactions) that several tools agree on. With two conditions, the pipeline saves these as `consensus_condition_changes.csv`.
- New `dona_matching_report()` compares matching on tool names with matching on genes. The pipeline saves it as `matching_report_summary.csv` and `matching_report_gained_overlaps.csv` in the overlaps folder. Its summary includes how many overlaps involving complexes name matching misses.
- Added a `paper/` folder with the analysis scripts for the DONA paper.
- `dona_consensus_changes()` now asks for three agreeing tools by default instead of two, and the pipeline has a separate `min_tools_changes` setting in `config.R`. In the IFN-beta and adult AML datasets, changes called by two tools were no better supported by the measured expression change than changes called by one tool, while changes called by three or more were clearly better supported. Overlaps within a condition still use `min_tools`, which is unchanged.

# DONA 0.2.0

## Bug fixes

- CellPhoneDB interactions involving protein complexes are no longer dropped. CellPhoneDB leaves `gene_a` and `gene_b` empty for complexes, so these interactions used to end up with blank ligand or receptor names and were removed from the cross-tool steps.
- CellChat complex names (for example `TGFbR1_R2`) are no longer split into gene names that do not exist (`TGFbR1` and `R2`) during expression checks.
- CellPhoneDB now runs on macOS. The Python code used to be piped into Python, which fails on macOS because CellPhoneDB's worker processes need to re-read the script from a file. It now lives in `cellphonedb/run_cellphonedb.py`.
- Removed thesis-specific cell group names (`Normal_NK_fixed`, `Normal_`, `Malignant_`) that were hard-coded in the plotting and expression scripts.

## New features

- Interactions are now matched across tools on ligand and receptor keys built from their genes (`dona_lr_key()`), so the same complex is recognised whatever name each tool gives it. Complex maps are read from the CellPhoneDB database (`dona_complex_map_cellphonedb()`) and the CellChat database (`dona_complex_map_cellchat()`).
- The core steps are now tested package functions: `dona_rank_interactions()`, `dona_find_overlaps()`, `dona_classify_changes()`, `dona_keep_pairs()` and `dona_clean_labels()`.
- New `dona_check_dependencies()` lists the pipeline packages that are missing and how to install them, including `sparseMatrixStats` and `DelayedMatrixStats`, which LIANA needs but does not install itself.
- `dona_run_cellphonedb()` now reads the results folder, database and seed from `config.R`, and takes the Python environment as `venv`, so a typical call is `dona_run_cellphonedb("my_analysis", venv = "path/to/venv")`. CellPhoneDB uses 4 threads by default instead of 32.
- Thresholds that were fixed in the scripts are now settings in `config.R`: `pvalue_cutoff`, `top_n_selected`, `top_per_method`, `min_tools`, `min_standalone_tools`, `top_n_overlaps` and `top_n_plot`.

## Breaking changes

- `malignant_focus` and `normal_focus` in `config.R` are renamed to `focus_senders` and `focus_receivers`.
- The `selected_top_two` column is renamed to `selected`.
- Overlap output files are renamed from `*_exact_overlaps.csv` to `*_overlaps.csv`, and `liana_supported` is now `aggregate_supported`.

## Packaging

- The pipeline's packages are declared in `DESCRIPTION` (as Suggests, with `Remotes` for CellChat and liana) and the author and citation metadata are fixed.
- Added a full MIT `LICENSE.md` so GitHub detects the license.

# DONA 0.1.0

- Added an installable R package structure.
- Added functions to copy and run the DONA workflow.
- Included CellChat, CellPhoneDB, LIANA and SingleCellSignalR scripts.
- Added per-condition ranking, plotting and cross-tool consensus support.
- Added tests, documentation, a vignette and a pkgdown configuration.
