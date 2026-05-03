
<!-- README.md is generated from README.Rmd. Please edit that file -->

# sEVsOmics

<!-- badges: start -->

<!-- badges: end -->

Multi-omics Data Visualization Shiny App for MSCs-sEVs.

Proteomics · Metabolomics · miRNA differential analysis, heatmap, and
bar chart.

## Installation

You can install the development version of sEVsOmics like so:

``` r
# Install BiocManager if needed
if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

# Install system dependencies from CRAN and Bioconductor
install.packages(c("shiny","bslib","shinycssloaders","DT","plotly",
                   "ggplot2","tidyverse","circlize", "ashr"))
BiocManager::install(c("SummarizedExperiment", "ComplexHeatmap", "ropls"))

# Install DEP2 from Github
if (!require("remotes", quietly = TRUE))
    install.packages("remotes")
remotes::::install_github("mildpiggy/DEP2")

# Install sEVsOmics from GitHub (replace with your repo)
remotes::install_github("chuiqin/sEVsOmics")
```

## Example

This is a basic example which shows you how to solve a common problem:

``` r
library(sEVsOmics)
run_app()
```

## Data

The package includes pre-processed multi-omics data:

- **Proteomics** — `02.imp_pg.protein.modified.rds`
- **Metabolomics** — `03.imp_pg.metabolism.modified.rds`,
  `03.data.merge.metabolism.modified.rds`
- **miRNA** — `04.imp_pg.miRNA.modified.rds`,
  `04.miRNA.anno.modified.rds`
