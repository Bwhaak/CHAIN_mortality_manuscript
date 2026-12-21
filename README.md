# CHAIN mortality study · Figures 1–5

This review copy follows the revised Cell manuscript. It contains the main statistical analyses, plotting code and aggregate results. Start with `source_data/` to inspect the numbers. All scripts run from this directory.

## Check the reported results

Run the first command with Python 3.10 or newer. It reads only the 18 CSV files in this package. The next two commands also need NumPy, pandas and Matplotlib 3.6 or newer.

```bash
python3 check_results.py
python3 figure_3/plot.py --work source_data --check-h
python3 figure_4/plot.py ../CHAIN_preview
```

The checks cover cohort and sampling totals, AUC intervals, displayed species, fitted probabilities, multiple-testing corrections, protein groups and survival counts. The Figure 4 command makes a compact redraw from Table S7. It uses the submitted values, including the reference groups. Labels and layout differ from the typeset figure.

## What each folder contains

| Figure | Main analysis | Included numerical evidence |
|---|---|---|
| 1 | Cohort and site checks, TaxUMAP overlays for C–H | Study flow and site totals from Figure 1 and Table S1. Each projection shows 1,533 samples. A and B are supplied as counts, without the schematic or map artwork. |
| 2 | Weighted elastic net for clinical, microbiome and combined models, out-of-fold risk and weighted Cox models | AUCs and 95% CIs from Table S5 for repeated cross-validation and leave-one-site-out validation. The rounded risk scale, all 65 labels across D–F and selected estimates are from Figure 2 and the Results. Blank cells in the selected estimates mean the value was not reported there. A controlled run writes all 315 Cox rows. |
| 3 | Unweighted Kaplan–Meier curves and log-rank tests for seven species, followed by adjusted logistic models | Risk counts and displayed log-rank P values from A–G. The seven model summaries and 501-point grid for H come from the revised Figure 3H export. |
| 4 | Paired sparse partial least squares, Cox models, protein-group scores and adjusted correlations | Tables S7A, B, D, E and G. Includes 105 taxa, 6,595 analytes, 69 measured group members, nine group summaries and the 10 × 22 matrix. |
| 5 | Carrier comparisons for six species and two host-response states, plus four-group survival curves | Tables S10A and B. Thirty rows supply the models used in A and the annotations in B. The 168 risk-table rows give 30-day intervals. Full event-time curves require controlled inputs. |

`weights.csv` records first-stage weights for the 3,101-child sampling frame, counts of eligible and paired profiles and two-stage checks from Table S7J. The paired weights divide the first-stage weight by the proportion with paired samples within each admission group and outcome stratum, separately at 30 and 180 days.

## Controlled inputs

Use approved study files under the access arrangements in the manuscript. Keep the input and output directories separate and outside this project. Outputs can contain identifiers, individual predictions, coordinates and event times.

| File in CHAIN_INPUTS | Used for |
|---|---|
| `final_species_CHAIN_mortality_data_v3.RData` | All figures. Must contain the original `samp`, `reads_b20`, `physeq_b20` and `otu_clr_0_breadth` objects. |
| `taxumap.RData` | Figures 1 and 2C. The saved projection is a single object read with `readRDS()`. Alternatively, pass `--from-coordinates` to Figure 1 with `taxumap_relab_plot_data.csv`, `samp_imputed` and `physeq_b0`. Both routes start with fitted coordinates. |
| `prepared.rds` | Figures 4 and 5. Final paired set of 949 children, with aligned covariates in `cov`, CLR in `Xb`, log2 protein values in `Y` and taxa-by-child abundances in `otu_rel`. The scripts check dimensions, child order, events and weight strata. |
| `chain_data.csv` | Optional enrolment-frame audit only, via `Rscript --vanilla R/derive_weights.R`. |

The release starts with the processed study objects. It excludes sequencing workflows, construction of the original TaxUMAP embedding and participant-specific linkage and corrections. No participant-level data are included.

## Run in figure order

Use R 4.1 or newer with broom, caret, digest, dplyr, glmnet, microbiome, mixOmics, phyloseq, pROC, purrr, readr, rlang, survival and tibble. The optional weight audit also uses data.table. Use the study software versions where available. The historical environment is not pinned.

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

The final command compares a private run against the reference files. The Figure 4 plot uses the new estimates with `--rerun` and takes labels and the display order from the reference tables. Three species have catalogue aliases in S7A, so the check compares sorted model statistics for panel A. It uses assay IDs and labelled groups for B–D.

## Analysis details that affect replication

- **Figure 2.** The elastic net uses ten repeats of tenfold cross-validation with five inner folds and training-set selection of 500 features by variance. Clinical variables enter the combined model directly. Site is omitted during leave-one-site-out validation. Species-level Cox models use 1,573 valid profiles and 262 deaths, with robust standard errors and separate Benjamini–Hochberg correction for each adjustment set.
- **Figure 3.** Carriage is defined at 0.1% relative abundance. Panels A–G include censored follow-up for 1,573 children. Panel H excludes 39 children with unknown day-180 status. Its models use 1,534 children, 262 deaths, log age and three HIV categories. The stored label `v19` identifies the revised fit. Each curve uses log10(relative abundance + 0.000001) at a common reference profile.
- **Figure 4.** The paired analysis uses 949 children and 239 deaths by day 180. Both blocks are adjusted for site, assay plate, log age, sex and log depth. Held-out correlation selects the component. The sign is oriented after fitting. Group mortality models use mean standardised log2 protein levels. Correlations use the adjusted block. Panel D adjusts for all 105 × 6,595 tests before selecting the displayed partners.
- **Figure 5.** Each composite averages three standardised group scores from Figure 4C. The adverse group is above its median and the protective-score subgroup is below its median. Panel A uses 180 days. Panel B uses unweighted survival curves and baseline-adjusted carrier comparisons at 30 and 180 days. P values are nominal.

The scripts consolidate the archived analyses for the main figures. The aggregate checks passed. Plotting interfaces were tested with summary data and temporary examples. A complete R run against the controlled study objects remains outstanding.
