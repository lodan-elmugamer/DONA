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

The adult AML scripts work the same way. `06_adult_aml_prepare.R` downloads
van Galen et al. (2019) from GEO and builds one object per patient from their
diagnosis sample, then `07_adult_aml_patients.R` runs DONA on each of them:

```bash
Rscript 06_adult_aml_prepare.R
caffeinate -i Rscript 07_adult_aml_patients.R
```

`08_cross_patient_reproducibility.R` is the method benchmark. It reuses the
patient runs from 05 and 07 and asks whether the DONA consensus finds the same
interactions in different patients more often than any single tool does.

```r
source("08_cross_patient_reproducibility.R")
```

Outputs (CSV tables, PNG and PDF figures) are written to the `paper_output`
folder set in `paper_config.R`.
