# Paper analyses

Scripts that produce the tables and figures for the DONA paper. They are not
part of the R package.

1. Run DONA on each dataset (see the main README), for example PBMC3K and the
   IFN-beta stimulated PBMCs (`SeuratData::InstallData("ifnb")`).
2. Edit the paths in `paper_config.R`.
3. In R, set this folder as the working directory and run the scripts in order:

```r
setwd("path/to/DONA/paper")
source("01_consensus_changes.R")  # single-tool vs consensus condition changes (IFNB)
source("02_complex_matching.R")   # name vs gene matching across datasets
source("03_stability.R")          # subsampling stability (reruns DONA, slow)
source("04_liana_comparison.R")   # DONA consensus vs each tool alone, including LIANA (IFNB)
```

`05_paml_patients.R` reruns DONA for each paediatric AML patient with a
diagnosis and a relapse sample. It takes many hours, so run it from Terminal:

```bash
cd path/to/DONA/paper
caffeinate -i Rscript 05_paml_patients.R
```

The adult AML scripts add a second two-condition dataset.
`06_adult_aml_prepare.R` downloads van Galen et al. (2019) from GEO and builds
one object with the diagnosis and on-treatment samples of every patient who has
both, then `07_adult_aml_run.R` runs DONA on it:

```bash
Rscript 06_adult_aml_prepare.R
caffeinate -i Rscript 07_adult_aml_run.R
```

`08_change_benchmark.R` repeats the test in script 01 on every two-condition
dataset that has a finished run, so the result is not tied to one dataset.

```r
source("08_change_benchmark.R")
```
