# r3_recovery_threshold_sensitivity.R --------------------------------------------
# Reviewer: justify the 0.9-1.1 recovery criterion and test other thresholds.
# Re-runs the subject-level recovery classification of figure2.Rmd (same functions,
# same rules) with tolerance bands of +-5, 10, 15, 20 and 25 %:
#   TEWL and hydration recovered if fold change <= 1 + t, SC thickness if >= 1 - t;
#   a site is "Yes" if Recovered (last time point or >= 2 consecutive time points)
#   or Non-responder (recovered at T0), as in figure2.Rmd.
# Also: agreement of each threshold with the +-10 % classification, and the
# coefficient of variation of the three replicate readings (measurement noise).
# Outputs: scripts/revision/recovery_threshold_results/. Run from the project root.
# Rebuilt on 16 Dec 2026 (the first version was on the Windows computer).
# ------------------------------------------------------------------------------
pacman::p_load(tidyverse, readxl, janitor, here, rstatix, conflicted)
conflicted::conflict_prefer_all("dplyr", quiet = TRUE)
conflicts_prefer(rstatix::wilcox_test)

figsfoldername <- "figs"; editablepptfname <- "figppts"
source(here("scripts", "fig_theme.R"))
source(here("scripts", "aux_recovery_physio.R"))   # plot_recovery_box(), compute_recovery()
out_dir <- here("scripts", "revision", "recovery_threshold_results")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
data_file <- here("data", "skin_stress_physio_data.xlsx")

# ---- Data, as in figure2.Rmd ---------------------------------------------------
physio_data <- read_excel(data_file, sheet = "S1-S39 Consolidated") %>%
  clean_names() %>%
  rename("NTS-TEWL" = "ns_site_tewl_mean", "TS-TEWL" = "x2x_tewl_site_tewl_mean",
         "NTS-Hydration" = "ns_site_hydration_mean", "TS-Hydration" = "x2x_tewl_site_hydration_mean",
         "NTS-SC_thickness" = "ns_site_sc_thickness_mean", "TS-SC_thickness" = "x2x_tewl_site_sc_thickness_mean",
         "side" = "ven_dor") %>%
  mutate(side = ifelse(side == "VEN", "Ventral", "Dorsal"),
         time_points_to_plot = case_when(
           grepl("DY0\\+6", time_point) ~ "T1", grepl("DY0\\b", time_point) ~ "T0",
           grepl("DY1", time_point) ~ "T2", grepl("DY2", time_point) ~ "T3",
           grepl("DY3", time_point) ~ "T4", TRUE ~ NA_character_))

params <- list(TEWL = c("NTS-TEWL", "TS-TEWL"), Hydration = c("NTS-Hydration", "TS-Hydration"),
               SC = c("NTS-SC_thickness", "TS-SC_thickness"))

# Fold changes and group statistics do not depend on the threshold: compute once
boxes <- imap(params, function(cols, p) {
  plot_recovery_box(physio_data, !!sym(cols[1]), !!sym(cols[2]), param_name = p,
                    age_cols = agegcol, band = c(0.9, 1.1), comparison_type = "baseline")
})

classify_at <- function(t) {
  imap_dfr(boxes, function(b, p) {
    compute_recovery(b$data, b$recovery_stats, param = p, fc_lower = 1 - t, fc_upper = 1 + t)$subject_summary %>%
      mutate(status = ifelse(recovery_time %in% "T0", "Non-responders", recovery_status),
             recovered = status %in% c("Recovered", "Non-responders"),
             parameter = p, threshold = t)
  })
}
thresholds <- c(0.05, 0.10, 0.15, 0.20, 0.25)
all_cls <- map_dfr(thresholds, classify_at)
write.csv(all_cls, file.path(out_dir, "recovery_status_by_threshold.csv"), row.names = FALSE)

ref <- all_cls %>% filter(threshold == 0.10) %>% select(subject_id, side, parameter, ref = recovered)
sens <- all_cls %>%
  left_join(ref, by = c("subject_id", "side", "parameter")) %>%
  group_by(threshold, parameter) %>%
  summarise(n_sites = n(), n_recovered = sum(recovered), pct_recovered = round(100 * mean(recovered), 1),
            agreement_with_10pct = round(100 * mean(recovered == ref), 1), .groups = "drop")
all_three <- all_cls %>% group_by(threshold, subject_id, side) %>%
  summarise(all = all(recovered), .groups = "drop") %>%
  group_by(threshold) %>% summarise(n_all_three_recovered = sum(all), .groups = "drop")
sens_wide <- sens %>%
  select(threshold, parameter, pct_recovered, agreement_with_10pct) %>%
  pivot_wider(names_from = parameter, values_from = c(pct_recovered, agreement_with_10pct)) %>%
  left_join(all_three, by = "threshold") %>%
  mutate(band = paste0("+-", 100 * threshold, "%"), .before = 1)
write.csv(sens_wide, file.path(out_dir, "recovery_threshold_sensitivity.csv"), row.names = FALSE)
print(sens_wide)

# ---- Measurement noise: CV of the three replicate readings ------------------------
reps <- read_excel(data_file, sheet = "S1-S39") %>% clean_names()
rep_cv <- map_dfr(c(TEWL = "tewl", Hydration = "hydration"), function(m) {
  map_dfr(c(NTS = "ns_site", TS = "x2x_tewl_site"), function(s) {
    cols <- paste0(s, "_", m, "_reading_", 1:3)
    x <- as.matrix(mutate(reps[, cols], across(everything(), as.numeric)))
    cv <- 100 * apply(x, 1, sd, na.rm = TRUE) / rowMeans(x, na.rm = TRUE)
    tibble(site = s, median_cv = median(cv, na.rm = TRUE), p90_cv = quantile(cv, 0.9, na.rm = TRUE),
           n = sum(!is.na(cv)))
  }, .id = "site_type")
}, .id = "parameter")
write.csv(rep_cv, file.path(out_dir, "replicate_cv.csv"), row.names = FALSE)
print(rep_cv)
