# r4_microbiome_stability_sensitivity.R ------------------------------------------
# Reviewer: thresholds of the microbiome stability definition (change <= 0.10 over two
# consecutive intervals, or theta >= 0.75 at the last time point from 24 h) and the
# difference between stability and return to baseline.
#   1. Re-computes theta (Yue-Clayton) similarity between consecutive time points as in
#      figure4.Rmd and reproduces the main stable / not-stable call.
#   2. Repeats the call over a grid of thresholds and reports the number of stable sites
#      and the agreement with the main call.
#   3. Compares stability with return to baseline (theta between 72 h and T0-Pre >= 0.75).
# Outputs: scripts/revision/microbiome_stability_results/. Run from the project root.
# Rebuilt on 16 Dec 2026 (the first version was on the Windows computer).
# ------------------------------------------------------------------------------
pacman::p_load(tidyverse, here, vegan, reshape2, conflicted)
conflicted::conflict_prefer_all("dplyr", quiet = TRUE)

out_dir <- here("scripts", "revision", "microbiome_stability_results")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
load(here("data", "taxa_lvmh_all.RData"))
load(here("data", "metadata_final.Rdata"))
tp_levels <- c("T0-Pre", "T0-Post", "T1", "T2", "T3", "T4")

meta <- metadata_all_final %>% ungroup() %>% filter(!is.na(side)) %>%
  select(library_id, subject_id, side, age_g, timepoints) %>%
  mutate(timepoints = as.character(timepoints))
fn <- t(tax.s.profile.bracken.fil.renorm[, meta$library_id])
yc <- as.matrix(vegan::designdist(fn, method = "J/(A+B-J)", terms = "quadratic", abcd = FALSE))  # as figure4.Rmd

lib <- function(s, sd, tp) meta$library_id[meta$subject_id == s & meta$side == sd & meta$timepoints == tp]
series <- meta %>% distinct(subject_id, side, age_g)

# Theta to the previous time point (T0-Post ... T4) and to T0-Pre at 72 h
site_vals <- series %>%
  crossing(i = 2:6) %>%
  mutate(tp = tp_levels[i],
         yc_prev = pmap_dbl(list(subject_id, side, i), function(s, sd, i) {
           a <- lib(s, sd, tp_levels[i - 1]); b <- lib(s, sd, tp_levels[i])
           if (length(a) == 1 && length(b) == 1) yc[a, b] else NA_real_
         }),
         subside = paste(subject_id, side, sep = "_")) %>%
  arrange(subside, i)

baseline_72 <- series %>%
  mutate(yc_to_baseline = map2_dbl(subject_id, side, function(s, sd) {
    a <- lib(s, sd, "T0-Pre"); b <- lib(s, sd, "T4")
    if (length(a) == 1 && length(b) == 1) yc[a, b] else NA_real_
  }), subside = paste(subject_id, side, sep = "_"))

# Stable / not stable at a given set of thresholds (the main call: 0.10, 0.75, 2 intervals)
call_stable <- function(change = 0.10, endpoint = 0.75, n_consec = 2, use_endpoint = TRUE) {
  site_vals %>% group_by(subside) %>%
    mutate(yc = round(yc_prev, 2),
           diff_ok = abs(yc - lag(yc)) <= change + 1e-9,
           run_ok = if (n_consec == 2) diff_ok & lag(diff_ok) else diff_ok & lag(diff_ok) & lag(diff_ok, 2),
           time_num = row_number(),
           endpoint_ok = use_endpoint & dplyr::last(yc) >= endpoint - 1e-9 & time_num >= 3,
           stable_tp = coalesce(run_ok, FALSE) | endpoint_ok) %>%
    summarise(stable = any(stable_tp),
              first_stable = if (any(stable_tp)) tp[which(stable_tp)[1]] else NA_character_, .groups = "drop")
}

main <- call_stable()
cat("Main definition:", sum(main$stable), "of", nrow(main), "sites stable\n")
saved_file <- here("results", "new_recovery_results", "microbiome_recovery_yc.csv")
if (file.exists(saved_file)) {
  saved <- read_csv(saved_file, show_col_types = FALSE) %>% mutate(subside = paste(subject_id, side, sep = "_"))
  chk <- main %>% left_join(saved, by = "subside")
  cat("Agreement with microbiome_recovery_yc.csv:", sum(chk$stable == (chk$rec == "Yes")), "of", nrow(chk), "\n")
} else warning("microbiome_recovery_yc.csv not found (knit figure4.Rmd first); skipping the reproduction check")

grid <- bind_rows(
  tibble(change = c(0.05, 0.10, 0.15, 0.20), endpoint = 0.75, n_consec = 2, use_endpoint = TRUE),
  tibble(change = 0.10, endpoint = c(0.60, 0.70, 0.80, 0.90), n_consec = 2, use_endpoint = TRUE),
  tibble(change = 0.10, endpoint = 0.75, n_consec = 3, use_endpoint = TRUE),
  tibble(change = c(0.05, 0.10, 0.15, 0.20), endpoint = NA, n_consec = 2, use_endpoint = FALSE)
)
sens <- grid %>% mutate(res = pmap(list(change, endpoint, n_consec, use_endpoint), function(a, b, c, d)
  call_stable(a, ifelse(is.na(b), 1, b), c, d))) %>%
  mutate(n_stable = map_int(res, ~ sum(.x$stable)),
         pct_stable = round(100 * n_stable / nrow(main), 1),
         agreement_with_main = map_dbl(res, ~ round(100 * mean(.x$stable == main$stable), 1))) %>%
  select(-res)
write.csv(sens, file.path(out_dir, "stability_threshold_sensitivity.csv"), row.names = FALSE)
print(sens)

# Stability vs return to baseline
cmp <- main %>% left_join(baseline_72, by = "subside") %>%
  mutate(returned = yc_to_baseline >= 0.75)
vs <- cmp %>% count(stable, returned)
write.csv(vs, file.path(out_dir, "stability_vs_return_to_baseline.csv"), row.names = FALSE)
print(vs)
write.csv(main %>% left_join(series %>% mutate(subside = paste(subject_id, side, sep = "_")), by = "subside"),
          file.path(out_dir, "stability_main_call.csv"), row.names = FALSE)
