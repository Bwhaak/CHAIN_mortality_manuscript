# CHAIN mortality manuscript

This repository contains R scripts supporting the analyses for the CHAIN microbiome mortality manuscript investigating associations between the gut microbiome and mortality among hospitalised children in sub-Saharan Africa and South Asia.

## Overview

The analyses integrate gut metagenomic profiling, clinical metadata, survival analyses, and plasma proteomics to identify microbiome-associated signatures linked to mortality risk.

The repository currently contains scripts used for the main figure analyses of the manuscript.

## Repository structure

```text
CHAIN_mortality_manuscript/
├── analyses/
│   └── figures/
│       ├── figure_2_cox_survival_models.R
│       ├── figure_2_xgboost_models.R
│       ├── figure_3_ruminis_survival.R
│       └── figure_4_plasma_proteomics.R
├── R/
├── outputs/
│   ├── figures/
│   └── tables/
└── data/
```

## Main analyses

### Figure 2

* Cox proportional hazards survival analyses
* Weighted XGBoost mortality prediction models
* Cross-validation and robustness analyses

### Figure 3

* Survival analyses focused on *Limosilactobacillus ruminis*
* Kaplan–Meier and abundance-stratified analyses

### Figure 4

* Plasma proteomics analyses
* Differential abundance testing
* Pathway enrichment and inflammatory profiling

## Data availability

Participant-level CHAIN data are not publicly available.

The repository therefore does not include:

* raw sequencing data
* processed participant-level metadata
* protected clinical information

Placeholder directories are included to facilitate reproducibility using locally stored datasets.

## Reproducibility

Analyses were performed in R.

Required packages include commonly used libraries for:

* survival analysis
* machine learning
* microbiome analysis
* proteomics analysis
* data visualisation

Users are encouraged to adapt file paths to their local computing environment.

## Notes

This repository is intended to accompany the CHAIN mortality manuscript and primarily contains figure-generation and downstream analysis scripts rather than a fully packaged analysis pipeline.
