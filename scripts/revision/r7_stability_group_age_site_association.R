# r7_stability_group_age_site_association.R -----------------------------------
# Reviewer 2, comment 5: the text says the six stability trajectories are
# independent of age and site, but Supplementary Figure 12 shows clear enrichment
# (e.g. U-H young/dorsal). Quantify the association between stability group and
# age group / body site so that the residual overlap between age-driven baseline
# composition and trajectory membership is transparent.
#
# Unit of analysis: one site-level stability series per subject and side
# (36 subjects x 2 sides = 72). This is the same unit that was clustered in
# Fig. 4A and counted in Supp. Fig. 12. Blank controls carry no group and are dropped.
#
# Tests (all two-sided), for the six groups and for the three broad types
# (Unperturbed U-*, Improved IS-*, Reduced RS-*), each against age group, body
# site and the four age-site combinations:
#   1. Pearson chi-square. Reported for completeness only: with 72 series most
#      expected counts are < 5, so the asymptotic p-value is not the primary result.
#   2. Fisher-Freeman-Halton exact test by Monte Carlo (fisher.test with
#      simulate.p.value = TRUE).
#   3. Subject-aware permutation test on the chi-square statistic. The two sides
#      of a subject are not independent, so age labels are permuted BETWEEN
#      subjects (a subject's two series always stay together) and site labels
#      are swapped WITHIN subjects. This is the p-value to quote.
#   Effect size: Cramer's V.
# Post hoc (which groups drive the association):
#   one-vs-rest Fisher tests per group x age-site cell (24 tests, BH-FDR) and per
#   group x age / x site (12 tests, BH-FDR).
#
# Nothing existing is modified: it reads results/metadata.withgrp.Apr15.RDS and
# writes to scripts/revision/reviewer2_age_site_results/.
# Quick test run: set the environment variable R7_B=2000 before running
# (default is 100000 replicates / permutations).
#
# Outputs:
#   supp_table_cluster_by_age_site.csv   6 x 4 counts + age / site / total margins
#   association_tests.csv                one row per test (chi-square, FFH, permutation, V)
#   posthoc_group_by_age_site_cell.csv   24 one-vs-rest tests, BH-FDR
#   posthoc_group_by_age_or_site.csv     12 one-vs-rest tests, BH-FDR
#   std_residuals_group_by_age_site.csv  Pearson standardised residuals (6 x 4)
#   summary.txt                          numbers formatted for the manuscript text
#   sessionInfo.txt
# ------------------------------------------------------------------------------

for (p in "here") if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(here)

set.seed(100)
B <- as.integer(Sys.getenv("R7_B", unset = "100000"))
res_dir <- here("scripts", "revision", "reviewer2_age_site_results")
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

# ---- Data (as in figure4.Rmd) -------------------------------------------------
group_levels <- c("U-H", "U-L", "IS-H", "IS-L", "RS-H", "RS-L")
status_to_group <- c("1" = "U-H", "6" = "U-L", "3" = "IS-H", "2" = "IS-L", "4" = "RS-H", "5" = "RS-L")
type_of_group <- c("U-H" = "Unperturbed", "U-L" = "Unperturbed",
                   "IS-H" = "Improved", "IS-L" = "Improved",
                   "RS-H" = "Reduced", "RS-L" = "Reduced")

lab <- as.data.frame(readRDS(here("results", "metadata.withgrp.Apr15.RDS")))
lab <- lab[!is.na(lab$status) & !is.na(lab$side), ]          # drops blank controls
lab$group <- factor(unname(status_to_group[as.character(lab$status)]), levels = group_levels)
stopifnot(!anyNA(lab$group))

# One row per subject-side (the group is constant across a series' libraries)
ss <- unique(lab[, c("subject_id", "side", "age_g", "group")])
stopifnot(!anyDuplicated(ss[, c("subject_id", "side")]))

ss$subject_id <- as.character(ss$subject_id)
ss$age_g <- factor(as.character(ss$age_g), levels = c("Young", "Old"))
ss$side <- factor(as.character(ss$side), levels = c("Dorsal", "Ventral"))
stopifnot(!anyNA(ss$age_g), !anyNA(ss$side))
ss$age_site <- factor(paste(ss$age_g, ss$side, sep = "-"),
                      levels = c("Young-Dorsal", "Young-Ventral", "Old-Dorsal", "Old-Ventral"))
ss$type <- factor(unname(type_of_group[as.character(ss$group)]),
                  levels = c("Unperturbed", "Improved", "Reduced"))

subj <- as.integer(factor(ss$subject_id))
n_subj <- max(subj)
# Design checks the permutation relies on: one age group per subject, two different sides per subject
stopifnot(all(tapply(as.integer(ss$age_g), subj, function(z) length(unique(z))) == 1),
          all(tapply(as.integer(ss$side), subj, function(z) length(unique(z))) == 2))

cat(sprintf("%d site-level series from %d subjects (%s)\n", nrow(ss), n_subj,
            paste(names(table(ss$age_g)), table(ss$age_g) / 2, sep = " = ", collapse = ", ")))
cat(sprintf("Monte Carlo / permutation replicates: B = %d\n\n", B))

# ---- Helpers ------------------------------------------------------------------
age_code <- as.integer(ss$age_g)       # 1 = Young, 2 = Old
side_code <- as.integer(ss$side)       # 1 = Dorsal, 2 = Ventral
subj_age <- as.integer(tapply(age_code, subj, function(z) z[1]))   # one age per subject

# Pearson chi-square statistic from integer codes (fast enough for 1e5 permutations)
chi_stat <- function(cl, fx, kc, kf) {
  tab <- matrix(tabulate(cl + kc * (fx - 1L), kc * kf), nrow = kc)
  e <- outer(rowSums(tab), colSums(tab)) / sum(tab)
  sum((tab - e)^2 / e)
}
k_factor <- c(age = 2L, side = 2L, age_side = 4L)
factor_code <- function(vary, a, s) switch(vary, age = a, side = s, age_side = (a - 1L) * 2L + s)

# Subject-aware permutation p-value for the chi-square statistic
perm_test <- function(cl, kc, vary, B) {
  kf <- k_factor[[vary]]
  obs <- chi_stat(cl, factor_code(vary, age_code, side_code), kc, kf)
  hits <- 0L
  for (b in seq_len(B)) {
    a <- if (vary != "side") subj_age[sample.int(n_subj)][subj] else age_code       # permute age between subjects
    s <- if (vary != "age") {                                                      # swap sides within subjects
      flip <- runif(n_subj) < 0.5
      ifelse(flip[subj], 3L - side_code, side_code)
    } else side_code
    hits <- hits + (chi_stat(cl, factor_code(vary, a, s), kc, kf) >= obs - 1e-9)
  }
  (hits + 1) / (B + 1)
}

run_assoc <- function(cl, fx, vary, cl_label, fx_label) {
  tab <- table(cl, fx)
  chi <- suppressWarnings(chisq.test(tab, correct = FALSE))
  set.seed(100); ffh <- fisher.test(tab, simulate.p.value = TRUE, B = B)
  set.seed(100); pperm <- perm_test(as.integer(cl), nlevels(cl), vary, B)
  data.frame(
    clusters = cl_label, factor = fx_label, n_series = sum(tab),
    chisq = unname(chi$statistic), df = unname(chi$parameter), p_chisq = chi$p.value,
    cramers_v = sqrt(unname(chi$statistic) / (sum(tab) * (min(dim(tab)) - 1))),
    n_cells_expected_lt5 = sum(chi$expected < 5), n_cells = length(tab),
    p_fisher_freeman_halton_mc = ffh$p.value, p_perm_subject_aware = pperm
  )
}

# ---- Association tests --------------------------------------------------------
cluster_sets <- list(list(cl = ss$group, label = "Six groups"),
                     list(cl = ss$type, label = "Three types"))
factor_sets <- list(list(fx = ss$age_g, vary = "age", label = "Age group"),
                    list(fx = ss$side, vary = "side", label = "Body site"),
                    list(fx = ss$age_site, vary = "age_side", label = "Age group x body site"))

assoc <- do.call(rbind, lapply(cluster_sets, function(cs)
  do.call(rbind, lapply(factor_sets, function(fs)
    run_assoc(cs$cl, fs$fx, fs$vary, cs$label, fs$label)))))
rownames(assoc) <- NULL
print(assoc, digits = 3)

# ---- Post hoc: which groups drive the association? ---------------------------------
onevsrest <- function(in_group, in_level) {
  m <- matrix(c(sum(in_group & in_level), sum(in_group & !in_level),
                sum(!in_group & in_level), sum(!in_group & !in_level)), nrow = 2, byrow = TRUE)
  ft <- fisher.test(m)
  c(or = unname(ft$estimate), p = ft$p.value)
}

cells <- expand.grid(group = group_levels, cell = levels(ss$age_site), stringsAsFactors = FALSE)
ph_cell <- do.call(rbind, lapply(seq_len(nrow(cells)), function(i) {
  in_g <- ss$group == cells$group[i]; in_l <- ss$age_site == cells$cell[i]
  r <- onevsrest(in_g, in_l)
  data.frame(group = cells$group[i], cell = cells$cell[i], n_group_in_cell = sum(in_g & in_l),
             n_group = sum(in_g), n_cell = sum(in_l), odds_ratio = r[["or"]], p = r[["p"]])
}))
ph_cell$fdr_bh <- p.adjust(ph_cell$p, method = "BH")

# Single factors: group vs rest by age (Young) and by site (Ventral). For two-level
# factors the one-vs-rest p-value is identical for the other level.
single <- rbind(data.frame(group = group_levels, factor = "Age group", level = "Young", stringsAsFactors = FALSE),
                data.frame(group = group_levels, factor = "Body site", level = "Ventral", stringsAsFactors = FALSE))
ph_single <- do.call(rbind, lapply(seq_len(nrow(single)), function(i) {
  in_g <- ss$group == single$group[i]
  in_l <- if (single$factor[i] == "Age group") ss$age_g == single$level[i] else ss$side == single$level[i]
  r <- onevsrest(in_g, in_l)
  data.frame(single[i, ], n_group_in_level = sum(in_g & in_l), n_group = sum(in_g), n_level = sum(in_l),
             n_total = length(in_l), odds_ratio = r[["or"]], p = r[["p"]],
             direction = c("depleted", "as expected", "enriched")[
               sign(sum(in_g & in_l) / sum(in_g) - sum(in_l) / length(in_l)) + 2])
}))
ph_single$fdr_bh <- p.adjust(ph_single$p, method = "BH")

# ---- Count table for the Supplementary Table + residuals ----------------------------
tab_as <- table(ss$group, ss$age_site)
supp <- data.frame(group = rownames(tab_as), as.data.frame.matrix(tab_as), check.names = FALSE)
supp$Young <- unname(table(ss$group, ss$age_g)[, "Young"])
supp$Old <- unname(table(ss$group, ss$age_g)[, "Old"])
supp$Dorsal <- unname(table(ss$group, ss$side)[, "Dorsal"])
supp$Ventral <- unname(table(ss$group, ss$side)[, "Ventral"])
supp$Total <- unname(rowSums(tab_as))
supp <- rbind(supp, c(list(group = "Total"), as.list(colSums(supp[, -1]))))

std_res <- suppressWarnings(chisq.test(tab_as, correct = FALSE)$stdres)
std_res <- data.frame(group = rownames(std_res), round(as.data.frame.matrix(std_res), 2), check.names = FALSE)

# ---- Write results -------------------------------------------------------------------
write.csv(supp, file.path(res_dir, "supp_table_cluster_by_age_site.csv"), row.names = FALSE)
write.csv(assoc, file.path(res_dir, "association_tests.csv"), row.names = FALSE)
write.csv(ph_cell, file.path(res_dir, "posthoc_group_by_age_site_cell.csv"), row.names = FALSE)
write.csv(ph_single, file.path(res_dir, "posthoc_group_by_age_or_site.csv"), row.names = FALSE)
write.csv(std_res, file.path(res_dir, "std_residuals_group_by_age_site.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(res_dir, "sessionInfo.txt"))

# ---- Manuscript-ready summary -------------------------------------------------------
fmt_p <- function(p) if (p <= 1 / (B + 1) + 1e-12) sprintf("< %.0e", 1 / (B + 1)) else sprintf("= %.4f", p)
options(width = 200)
lines <- c(
  sprintf("Stability group x age / site association; %d site-level series from %d subjects; B = %d", nrow(ss), n_subj, B),
  "",
  "Counts (rows = group):", capture.output(print(supp, row.names = FALSE)),
  "",
  "Association tests:",
  sprintf("%s x %s: chi2(%d) = %.1f, Cramer's V = %.2f; chi-square p %s; Fisher-Freeman-Halton (MC) p %s; subject-aware permutation p %s; %d of %d cells with expected count < 5",
          assoc$clusters, assoc$factor, as.integer(assoc$df), assoc$chisq, assoc$cramers_v,
          vapply(assoc$p_chisq, fmt_p, ""), vapply(assoc$p_fisher_freeman_halton_mc, fmt_p, ""),
          vapply(assoc$p_perm_subject_aware, fmt_p, ""), assoc$n_cells_expected_lt5, assoc$n_cells),
  "",
  "Post hoc, group vs rest within an age-site cell (BH-FDR over 24 tests; FDR < 0.10 shown):",
  if (any(ph_cell$fdr_bh < 0.10)) with(ph_cell[ph_cell$fdr_bh < 0.10, ],
    sprintf("%s in %s: %d of %d group series (cell n = %d); p = %.4f; FDR = %.3f", group, cell, n_group_in_cell, n_group, n_cell, p, fdr_bh))
  else "none",
  "",
  "Post hoc, group vs rest by age or site (BH-FDR over 12 tests):",
  with(ph_single, sprintf("%s %s %s: %d of %d (level n = %d of %d); p = %.4f; FDR = %.3f",
                          group, direction, level, n_group_in_level, n_group, n_level, n_total, p, fdr_bh))
)
writeLines(lines, file.path(res_dir, "summary.txt"))
cat("\n", paste(lines, collapse = "\n"), "\n", sep = "")
cat("\nResults written to ", res_dir, "\n", sep = "")
