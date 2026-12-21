# Gut lactobacilli and host-response states stratify mortality risk in acutely ill children

We analysed stool samples collected at hospital admission from children enrolled in the Childhood Acute Illness and Nutrition (CHAIN) study at nine sites in sub-Saharan Africa and South Asia. We examined which gut bacterial species were associated with 180-day mortality. In the subgroup with paired stool and plasma samples, we also examined whether these associations differed according to the host response to acute illness.

The scripts and [source data](source_data/) are organised by figure.

| Figure | Analyses |
| --- | --- |
| [Figure 1](figure_1/) | Study population and gut microbiota composition at admission (TaxUMAP) |
| [Figure 2](figure_2/) | Prediction of 30- and 180-day mortality using clinical and microbiota data, and weighted Cox models for the 105 core species |
| [Figure 3](figure_3/) | Kaplan–Meier curves by species carriage and logistic regression of 180-day mortality on species abundance |
| [Figure 4](figure_4/) | Integration of gut metagenomic and plasma proteomic profiles using sparse partial least squares regression |
| [Figure 5](figure_5/) | Mortality in carriers and non-carriers of six bacterial species according to the host-response scores derived from Figure 4C |

For Figure 2, we fitted elastic-net models using clinical characteristics, microbial species abundances or both. We assessed model performance using repeated tenfold cross-validation and by leaving out one study site at a time.

In Figures 3 and 5, we defined carriage as a relative abundance of at least 0.1% in stool at admission. The Kaplan–Meier curves are unweighted. Children who were lost to follow-up contributed to the survival analyses up to their last contact. For the logistic regression analyses in Figure 3H, we included only children whose vital status at day 180 was known.

For the Cox models in Figures 4 and 5, we used [two-stage sampling weights](source_data/weights.csv) to account for the selection of children for metagenomic sequencing and subsequently for plasma proteomics.

## Source data

The repository includes summary data from the main figures and Tables S1, S5, S7 and S10. For Figure 2D–F, we provide the [species shown in each panel](source_data/2DEF_displayed.csv) and [selected estimates reported in the text](source_data/2DEF_cox_checks.csv). Running [`cox.R`](figure_2/cox.R) generates the full results for all 105 species.

The following commands use only the summary data. They check the reported results for internal consistency, compare the curves in Figure 3H with the fitted logistic models and plot Figure 4 from Table S7. The layout of Figure 4 differs slightly from that in the manuscript.

```bash
python3 check_results.py
python3 figure_3/plot.py --work source_data --check-h
python3 figure_4/plot.py ../CHAIN_preview
```

Use Python 3.10 or later. The plotting scripts also require NumPy, pandas and Matplotlib 3.6 or later.

## Running the analyses

Access to individual participant data requires approval from the Data Governance Committee. Details of the application procedure are provided in the manuscript under *Data and code availability*.

| File | Contents |
| --- | --- |
| `final_species_CHAIN_mortality_data_v3.RData` | Clinical data and species abundance profiles (`samp`, `reads_b20`, `physeq_b20` and `otu_clr_0_breadth`). |
| `taxumap.RData` | Saved TaxUMAP projection for Figures 1 and 2C, read with `readRDS()`. To repeat the joins and diversity calculations from `taxumap_relab_plot_data.csv`, run `figure_1/prepare.R` with `--from-coordinates`. This also requires `samp_imputed` and `physeq_b0` in the study file. |
| `prepared.rds` | Paired data for Figures 4 and 5, including clinical covariates (`cov`), centred log-ratio (CLR)-transformed species abundances (`Xb`), log₂ plasma protein levels (`Y`) and relative abundances (`otu_rel`). |
| `chain_data.csv` | Enrolment data, required only to derive the sampling weights with `Rscript --vanilla R/derive_weights.R`. |

The analyses require R 4.1 or later with broom, caret, digest, dplyr, glmnet, microbiome, mixOmics, phyloseq, pROC, purrr, readr, rlang, survival and tibble. Deriving the sampling weights also requires data.table.

Run the scripts from the root of the repository in the order below. Set `CHAIN_INPUTS` and `CHAIN_OUTPUTS` to separate directories outside the repository. The output files may contain participant identifiers, predicted risks and follow-up times.

```bash
set -eu
export CHAIN_INPUTS="/path/to/approved/inputs"
export CHAIN_OUTPUTS="/path/to/private/outputs"

Rscript --vanilla figure_1/prepare.R
python3 figure_1/plot.py "$CHAIN_OUTPUTS/figure_1"

Rscript --vanilla figure_2/prediction.R
Rscript --vanilla figure_2/cox.R
python3 figure_2/plot.py "$CHAIN_OUTPUTS/figure_2"

Rscript --vanilla figure_3/survival.R
Rscript --vanilla figure_3/logistic.R
python3 figure_3/plot.py --work "$CHAIN_OUTPUTS/figure_3"

Rscript --vanilla figure_4/integration.R
python3 figure_4/plot.py "$CHAIN_OUTPUTS/figure_4" --rerun

Rscript --vanilla figure_5/states.R
python3 figure_5/plot.py "$CHAIN_OUTPUTS/figure_5"

python3 check_results.py --outputs "$CHAIN_OUTPUTS"
```

The final command compares the results with the corresponding values in `source_data/`. Testing of this release covered the summary data and plotting scripts. The full analysis was not rerun on individual participant data as part of this release.
