# Paper analyses

Scripts that produce the tables and figures for the DONA paper. They are not
part of the R package.

Edit the paths in `paper_config.R` first. Scripts that are slow are written so
they can be stopped and started again, and they skip work that already
finished.

## Scripts that produce DONA runs

Run these from Terminal, since they take a while. `caffeinate` stops a Mac from
sleeping.

```bash
cd path/to/DONA/paper

# each paediatric AML patient separately, diagnosis against relapse (many hours)
caffeinate -i Rscript 05_paml_patients.R

# adult AML: downloads van Galen et al. (2019) and builds two comparisons,
# healthy donor marrow against AML at diagnosis, and diagnosis against on-treatment
Rscript 06_adult_aml_prepare.R
caffeinate -i Rscript 07_adult_aml_run.R

# the whole paediatric AML cohort pooled, diagnosis against relapse
caffeinate -i Rscript 08_paml_pooled_run.R
```

PBMC3K and the IFN-beta stimulated PBMCs (`SeuratData::InstallData("ifnb")`)
are run through DONA directly, as described in the main README.

## Scripts that analyse the runs

Run these after the runs above exist. Datasets without a finished run are
skipped, so they work with whatever is ready.

```r
setwd("path/to/DONA/paper")
source("01_consensus_changes.R")   # single-tool vs consensus condition changes (IFN-beta)
source("02_complex_matching.R")    # name vs gene matching, every dataset
source("03_stability.R")           # subsampling stability (reruns DONA, slow)
source("04_liana_comparison.R")    # DONA consensus vs each tool alone, including LIANA
source("09_change_benchmark.R")    # script 01's test repeated on every two-condition dataset
source("10_figure1_workflow.R")    # the workflow diagram, uses no data
```

Outputs (CSV tables, PNG and PDF figures) are written to the `paper_output`
folder set in `paper_config.R`.
