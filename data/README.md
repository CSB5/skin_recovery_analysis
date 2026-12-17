# Data

`skin_stress_physio_data.xlsx` is the consolidated physiology workbook (sheet `S1-S39 Consolidated`) used by `scripts/figure1.Rmd` and `scripts/figure2.Rmd`. To use a different file name, edit `data_file` in the setup chunk of the Rmd.

`taxa_lvmh_all.RData` holds the species- and genus-level Bracken profiles (`tax.s.profile.bracken`, `tax.s.profile.bracken.fil.renorm`, `tax.g.profile.bracken`). `metadata_final.Rdata` holds `metadata_all_final`, the sample metadata with one row per sequenced sample (444 samples, including 12 extraction blanks). Both are read by `scripts/figure3.Rmd`.

`phase1/SC_recovery.xlsx` (sheet `Long_Format`) holds the pilot-study SC thickness measurements used by `scripts/figure1.Rmd (Supplementary Figure 1)`.
