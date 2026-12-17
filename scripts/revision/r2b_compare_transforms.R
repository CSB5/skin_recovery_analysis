# r2b_compare_transforms.R ------------------------------------------------------
# Runs r2_pathway_maaslin3.R twice - transform = "LOG" and "NONE" (no depth covariate
# in either) - and compares them:
#   * how many pathway models are singular, i.e. a random effect (subject or site
#     series) is estimated as zero, so repeated measures are not accounted for;
#   * how many pathways have a stability-group effect (q <= 0.05) and how many are shared.
# Singularity is read from MaAsLin3's saved random effects (fits/ranef_*.rds): a
# grouping factor whose predicted effects are all ~0 for a pathway had zero variance.
# Output: scripts/revision/reviewer2_transform_comparison/. Run from the project root.
# ------------------------------------------------------------------------------
suppressPackageStartupMessages({ library(tidyverse); library(here) })

for (TRANSFORM in c("LOG", "NONE")) {
  f <- here("scripts", "revision", paste0("reviewer2_pathway_results_", TRANSFORM, "_nodepth"),
            "pathway_results_by_timepoint.csv")
  if (file.exists(f)) { message("Already done: ", TRANSFORM); next }
  source(here("scripts", "revision", "r2_pathway_maaslin3.R"))
}

cmp_dir <- here("scripts", "revision", "reviewer2_transform_comparison")
dir.create(cmp_dir, showWarnings = FALSE)
res_dir <- function(tr) here("scripts", "revision", paste0("reviewer2_pathway_results_", tr, "_nodepth"))

# Share of pathways with a zero-variance (singular) random effect, per model fit
singular_share <- function(fit_dir, model_type) {
  f <- file.path(fit_dir, "fits", paste0("ranef_", model_type, ".rds"))
  if (!file.exists(f)) return(tibble())
  r <- readRDS(f)
  r <- as.matrix(r)
  grp <- if (any(grepl("::", colnames(r)))) sub("::.*", "", colnames(r)) else rep("subject_id", ncol(r))
  map_dfr(unique(grp), function(g) {
    m <- r[, grp == g, drop = FALSE]
    ok <- rowSums(!is.na(m)) > 0
    zero <- apply(abs(m[ok, , drop = FALSE]), 1, max, na.rm = TRUE) < 1e-6
    tibble(model = model_type, random_effect = g, n_fitted = sum(ok), n_singular = sum(zero),
           pct_singular = round(100 * mean(zero), 1))
  })
}

fit_dirs <- c(ModelA = "modelA_series_all_timepoints",
              setNames(paste0("modelB_", c("t0_pre", "t0_post", "t1", "t2", "t3", "t4")),
                       paste0("ModelB_", c("T0-Pre", "T0-Post", "T1", "T2", "T3", "T4"))))

sing <- map_dfr(c("LOG", "NONE"), function(tr) {
  map_dfr(names(fit_dirs), function(nm) {
    d <- file.path(res_dir(tr), fit_dirs[[nm]])
    bind_rows(singular_share(d, "linear"), singular_share(d, "logistic")) %>%
      mutate(transform = tr, fit = nm, .before = 1)
  })
})
write.csv(sing, file.path(cmp_dir, "singular_fits_by_transform.csv"), row.names = FALSE)
print(sing %>% filter(model == "linear"), n = Inf)

# Significant pathways (stability-group effect, q <= 0.05) under each transform
sig_A <- map(c(LOG = "LOG", NONE = "NONE"), ~ read.csv(file.path(res_dir(.x), "modelA_series_group_effect.csv")) %>%
               filter(!is.na(q), q <= 0.05) %>% distinct(feature) %>% pull(feature))
sig_B <- map(c(LOG = "LOG", NONE = "NONE"), ~ read.csv(file.path(res_dir(.x), "modelB_group_effect_by_timepoint.csv")) %>%
               filter(!is.na(q), q <= 0.05) %>% distinct(feature, timepoint))
overlap_tr <- bind_rows(
  tibble(model = "A (all time points)", LOG = length(sig_A$LOG), NONE = length(sig_A$NONE),
         shared = length(intersect(sig_A$LOG, sig_A$NONE))),
  map_dfr(unique(sig_B$LOG$timepoint), function(tp) {
    l <- sig_B$LOG$feature[sig_B$LOG$timepoint == tp]; n <- sig_B$NONE$feature[sig_B$NONE$timepoint == tp]
    tibble(model = paste("B", tp), LOG = length(l), NONE = length(n), shared = length(intersect(l, n)))
  }))
write.csv(overlap_tr, file.path(cmp_dir, "significant_pathways_by_transform.csv"), row.names = FALSE)
print(overlap_tr)
