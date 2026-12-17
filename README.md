# Skin recovery after tape stripping: physiology and microbiome analysis

R code for the physiological recovery analysis (Figure 2 and related supplementary panels): TEWL, hydration and stratum corneum (SC) thickness, plus elasticity, melanin and total blood volume in the supplement. For each parameter the code computes fold change of the tape-stripped site (TS) relative to baseline, tests recovery (paired Wilcoxon, FDR-adjusted) and age-group differences, classifies each subject/side as recovered, partially recovered or non-recovered, and draws the recovery boxplots, PCA biplot and Venn diagrams.

## Repository layout

```
.here                               # marks the project root for here::here()
LICENSE                             # MIT
scripts/
  figure1.Rmd                       # Figure 1 and Supp Figs 1-2: baseline physiology, pilot-study SC recovery, TS/NTS fold-change heatmap
  figure2.Rmd                       # Figure 2 recovery analysis (writes the physiology recovery table)
  figure3.Rmd                       # Figure 3A-E, Supp Figs 5, 6B and 7-10: skin microbiome, including 3D (LME of taxa over time, refitted on every knit, takes several minutes; needs the microbiome .RData files in data/)
  figure4.Rmd                       # Figure 4A-F, Supp Figs 11-15: microbial stability groups, microbiome stabilisation (theta YC), pathways, recovery, ML predictors; writes results/new_recovery_results/microbiome_recovery_yc.csv
  figure5.Rmd                       # Figure 5: time-dependent Cox models of recovery and alluvial plot; builds the model input from data/ and the recovery files written by figure2 and figure4 (helpers in aux_cox.R)
  aux_recovery_physio.R             # recovery / PCA functions
  aux_baseline_plot.R               # comparisons and violin/boxplot function shared by figure1 and figure3
  aux_functions_data_analysis.R     # shared data-analysis helpers
  aux_cox.R                         # Cox model helper functions
  Utility_functions_DA.R            # lme_onlytime(), the mixed-model helper used by Figure 3D in figure3.Rmd
  map_genus_sp_name_for_humann.R    # maps taxa names to HUMAnN input files (data/humann2_input_files/)
  fig_theme.R                       # colour palettes and ggplot2 theme
  fig_plot.R                        # figure and editable-PowerPoint helpers
  ml/ml_models.Rmd                  # Supp Figs 16-17: models predicting 72 h TEWL, SC and hydration (Combination and Temporal strategies)
  ml/ml_functions.R                 # helper functions for ml_models.Rmd
  ml/original/                      # original analysis scripts the ML results were produced with
  revision/                         # scripts for the additional analyses added during peer review (see below)
lefse/                              # LEfSe pathway results read by figure4.Rmd
data/                               # input data (see below)
results/new_recovery_results/       # created on knit: all_rec_data_yes_no.csv (figure2: TEWL/hydration/SC recovery), microbiome_recovery_yc.csv (figure4: microbiome stabilisation)
figs/, figppts/                     # created on knit: figure and PowerPoint outputs
```

## Data

The physiology workbook is included at `data/skin_stress_physio_data.xlsx` (sheet `S1-S39 Consolidated`) and is the only input the code reads. All other inputs are in `data/` (see `data/README.md`). The recovery tables created by the Figure 2 analysis are written to `results/new_recovery_results/`. To use a different file, change `data_file` in the setup chunk of the Rmd.

## How to run

1. Open `skin_recovery_analysis.Rproj` in RStudio (this sets the project root for `here::here()`).
2. Knit the figure files in this order, because later files read recovery tables written by earlier ones:
   1. `scripts/figure1.Rmd`
   2. `scripts/figure2.Rmd` (writes the physiology recovery table used by Figures 2C, 4E and 5)
   3. `scripts/figure3.Rmd`
   4. `scripts/figure4.Rmd` (writes the microbiome stabilisation table used by Figure 5)
   5. `scripts/figure5.Rmd`
   6. `scripts/ml/ml_models.Rmd` (optional; its saved results in `results/ml/` are used by Figure 4F)

## Revision analyses

`scripts/revision/` holds the scripts for the additional analyses done in response to review (cluster validity, Maaslin3 pathway and taxa models, recovery-threshold and stability sensitivity, kitome/contamination checks, nested-CV machine learning, age/site association). Each script is run from the project root and writes its own results folder under `scripts/revision/` or `results/` (for example `results/ml_nested_cv/`); those outputs are not stored in the repository. `kitome_removal.Rmd` and `r5_kitome_figures.R` read `data/all_kitomes.csv`, which is not included.

Packages are loaded with `pacman::p_load()`, which installs anything missing: tidyverse, magrittr, reshape2, readxl, scales, ggpubr, conflicted, janitor, here, ggh4x, DT, rstatix, vegan, cowplot, rvg, officer, rmdformats (both documents); ggvenn, kableExtra and coin (Figure 2). The random seed is set to 100.

## Notes

- Recovery is defined per parameter as fold change (tape-stripped site / baseline) within 0.9-1.1 (TEWL and hydration: at or below 1.1; SC: at or above 0.9), combined with group-level paired tests; see `compute_recovery()` and `get_no_diff()`.
- Editable PowerPoint export (`makeedtiableppt()`) is used for the supplementary SC panels; other export calls are left out of the knit.

`metagenomeSeq` (used by `figure3.Rmd`) is a Bioconductor package. The setup chunk installs `BiocManager` if it is missing so that `pacman` can install it; to install it by hand, run `install.packages("BiocManager")` and then `BiocManager::install("metagenomeSeq")`.

The machine-learning results used for Supplementary Figure 16 and Figure 4F are in `results/ml/`. To refit the models, put `wide_df_with_org.csv` and `wide_df_alphaparam.csv` in `data/ml/`; `scripts/ml/ml_models.Rmd` then reruns them (about 9,000 Combination and several hundred Temporal model fits, so it takes a while).
