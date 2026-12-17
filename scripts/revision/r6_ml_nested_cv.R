# r6_ml_nested_cv.R --------------------------------------------------------------
# Reviewer response: grouped nested cross-validation of the 72 h (T4) prediction
# pipeline in scripts/ml/ (Supplementary Figures 16-17, Figure 4F).
#
# What changes compared with ml_models.Rmd
#   * Only features measured at T0-Pre to T3 are used (no 72 h features), in both
#     the Combination and the Temporal strategy.
#   * Validation is grouped by subject: the dorsal and ventral samples of a subject
#     are always in the same fold.
#   * Nested CV. Outer loop: 6 grouped folds x 2 repeats, used only to estimate error.
#     Inner loop: 4 grouped folds on the outer-training subjects, used for every
#     choice - random-forest feature ranking, best-subset search, learner and strategy.
#   * Candidate models per outer fold (same search space as the original):
#       Combination  1,023 subsets of the top 10 features x 3 learners = 3,069
#       Temporal     15 category sets x 5 cumulative time points x 3 learners = 225
#       Single       one feature at a time x 3 learners (120 features -> 360)
#     The candidate with the lowest inner-CV MAE (and inner test - train MAE <= 0.1,
#     as in the original overfitting rule) is refitted on the outer-training subjects
#     and scored on the held-out subjects.
#   * Baselines on the same outer folds: predicting the training mean, and a linear
#     model on the same parameter's T0-Pre value.
#   * Learner settings are lighter than the original to keep the run time manageable:
#     randomForest 100 trees; gbm 100 trees, depth 2, shrinkage 0.05.
#   * variant "physio" repeats the analysis without microbial features, to test
#     whether microbial features improve prediction.
#
# Rebuilt on 16 Dec 2026 (the first version was on the Windows computer).
# Run time: about 20-40 min in total. Results go to results/ml_nested_cv/:
#   nested_cv_per_fold.csv        selected model and held-out MAE per outer fold
#   nested_cv_summary.csv         mean +- SD per parameter, strategy and reference model
#   nested_cv_top10_per_fold.csv  random-forest top 10 features in each outer training set
#   nested_cv_all_candidates.csv  inner-CV MAE of every candidate model in every outer fold
# ------------------------------------------------------------------------------
rm(list=ls())
pacman::p_load(tidyverse, here, conflicted, caret, randomForest, gbm, future, future.apply)
conflicted::conflict_prefer_all("dplyr", quiet = TRUE)

figsfoldername <- "figs"; editablepptfname <- "figppts"   # needed by helper scripts
source(here("scripts", "ml", "ml_functions.R"))           # prepare_wide_table(), min_max_scale()

out_dir <- here("results", "ml_nested_cv")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
plan(multisession, workers = max(1, parallel::detectCores() - 1))

TPS <- c("T0_Pre", "T0_Post", "T1", "T2", "T3")
PHYS <- c("tewl_mean", "hydration_mean", "elasticity_mean", "sc_thickness_mean")
targets <- c(TEWL = "tewl_mean_T4", SC = "sc_thickness_mean_T4", Hydration = "hydration_mean_T4")

# ---- Feature table ---------------------------------------------------------------
wide <- prepare_wide_table(
  read.csv(here("data", "ml", "wide_df_with_org.csv")),
  read.csv(here("data", "ml", "wide_df_alphaparam.csv"))
)
tp_of <- function(x) str_match(x, "_(T0_Pre|T0_Post|T1|T2|T3)$")[, 2]
ftype <- function(x) case_when(
  startsWith(x, "tewl_mean") ~ "tewl", startsWith(x, "hydration_mean") ~ "hydration",
  startsWith(x, "sc_thickness") ~ "sc", startsWith(x, "elasticity") ~ "other", TRUE ~ "microbial")

groups <- wide$subject_id
scaled <- wide %>%
  select(where(is.numeric)) %>%
  min_max_scale() %>%                                       # 0-1 scaling, as in the original
  mutate(age_g = as.numeric(wide$age_g == "Old"), side = as.numeric(wide$side == "Ventral"))

# ---- Learners ----------------------------------------------------------------------
fit_learner <- function(learner, X, y) {
  d <- data.frame(X, .y = y, check.names = FALSE)
  names(d) <- make.names(names(d))
  f <- reformulate(setdiff(names(d), ".y"), ".y")
  set.seed(100)
  switch(learner,
    lm  = lm(f, data = d),
    rf  = randomForest(f, data = d, ntree = 100),
    gbm = gbm(f, data = d, distribution = "gaussian", n.trees = 100, interaction.depth = 2,
              shrinkage = 0.05, n.minobsinnode = 5, bag.fraction = 1, verbose = FALSE))
}
pred_learner <- function(model, X) {
  d <- data.frame(X, check.names = FALSE); names(d) <- make.names(names(d))
  if (inherits(model, "gbm")) predict(model, d, n.trees = model$n.trees) else predict(model, d)
}
mae <- function(a, b) mean(abs(a - b))

# Inner-CV MAE (test and train) of one candidate
cv_score <- function(cols, learner, y, X, inner) {
  r <- sapply(inner, function(te) {
    m <- fit_learner(learner, X[-te, cols, drop = FALSE], y[-te])
    c(test = mae(y[te], pred_learner(m, X[te, cols, drop = FALSE])),
      train = mae(y[-te], pred_learner(m, X[-te, cols, drop = FALSE])))
  })
  rowMeans(r)
}

# Candidate list, built from outer-training data only
make_candidates <- function(feats, X, y, variant) {
  set.seed(100)
  rf <- randomForest(x = X[, feats], y = y, ntree = 300, importance = TRUE)
  top <- names(sort(importance(rf, type = 2)[, 1], decreasing = TRUE))[1:10]
  cands <- list()
  for (k in seq_along(top)) for (s in combn(top, k, simplify = FALSE)) for (L in c("lm", "rf", "gbm"))
    cands[[length(cands) + 1]] <- list(strategy = "Combination", label = paste(s, collapse = " + "), cols = s, learner = L)
  types <- if (variant == "all") c("tewl", "sc", "microbial", "hydration") else c("tewl", "sc", "hydration")
  for (k in seq_along(types)) for (cs in combn(types, k, simplify = FALSE)) for (j in seq_along(TPS)) {
    cols <- c(feats[ftype(feats) %in% cs & match(tp_of(feats), TPS) <= j], "age_g", "side")
    for (L in c("lm", "rf", "gbm"))
      cands[[length(cands) + 1]] <- list(strategy = "Temporal", label = paste0(paste(sort(cs), collapse = "+"), ": ", TPS[j]), cols = cols, learner = L)
  }
  for (f in feats) for (L in c("lm", "rf", "gbm"))
    cands[[length(cands) + 1]] <- list(strategy = "Single", label = f, cols = f, learner = L)
  list(cands = cands, top = top)
}

# ---- Nested grouped CV ------------------------------------------------------------
run_nested <- function(target, variant = "all", repeats = 2) {
  feats <- names(scaled)[!is.na(tp_of(names(scaled)))]
  if (variant == "physio") feats <- feats[Reduce(`|`, lapply(PHYS, function(p) startsWith(feats, p)))]
  X <- as.matrix(scaled[, c(feats, "age_g", "side")]); y <- scaled[[target]]
  subjects <- unique(groups)
  out <- list(); top10_out <- list(); cand_out <- list()
  for (rep in seq_len(repeats)) {
    set.seed(100 + rep)
    fold_of <- setNames(sample(rep(1:6, length.out = length(subjects))), subjects)
    for (f in 1:6) {
      te <- which(fold_of[groups] == f); tr <- setdiff(seq_along(y), te)
      set.seed(200 + 10 * rep + f)
      in_subj <- unique(groups[tr])
      in_fold <- setNames(sample(rep(1:4, length.out = length(in_subj))), in_subj)
      inner <- lapply(1:4, function(k) which(in_fold[groups[tr]] == k))
      cl <- make_candidates(feats, X[tr, ], y[tr], variant)
      sc <- future_lapply(cl$cands, function(c) cv_score(c$cols, c$learner, y[tr], X[tr, , drop = FALSE], inner),
                          future.seed = TRUE)
      tab <- tibble(i = seq_along(cl$cands),
                    strategy = map_chr(cl$cands, "strategy"), label = map_chr(cl$cands, "label"),
                    learner = map_chr(cl$cands, "learner"), n = map_int(cl$cands, ~ length(.x$cols)),
                    cv = map_dbl(sc, "test"), train = map_dbl(sc, "train")) %>%
        mutate(overfit = cv - train > 0.1)
      pool <- if (any(!tab$overfit)) filter(tab, !overfit) else tab
      score_best <- function(p) {
        b <- arrange(p, cv, n)[1, ]; c <- cl$cands[[b$i]]
        m <- fit_learner(c$learner, X[tr, c$cols, drop = FALSE], y[tr])
        list(row = b, outer = mae(y[te], pred_learner(m, X[te, c$cols, drop = FALSE])))
      }
      best <- score_best(pool)
      per <- map(c(Combination = "Combination", Temporal = "Temporal", Single = "Single"), function(s) {
        p <- filter(pool, strategy == s)
        if (nrow(p) == 0) NA_real_ else score_best(p)$outer
      })
      b0 <- sub("_T4$", "_T0_Pre", target)
      lm0 <- lm(y ~ x, data = data.frame(y = y[tr], x = X[tr, b0]))
      out[[length(out) + 1]] <- tibble(
        target = target, variant = variant, rep = rep, fold = f, n_candidates = nrow(tab),
        selected_strategy = best$row$strategy, selected = best$row$label, learner = best$row$learner,
        n_features = best$row$n, inner_cv_mae = best$row$cv, outer_mae = best$outer,
        outer_combination = per$Combination, outer_temporal = per$Temporal, outer_single = per$Single,
        baseline_mean = mae(y[te], mean(y[tr])),
        baseline_T0pre_lm = mae(y[te], predict(lm0, data.frame(x = X[te, b0]))))
      top10_out[[length(top10_out) + 1]] <- tibble(target = target, variant = variant, rep = rep, fold = f,
                                                    rank = seq_along(cl$top), feature = cl$top)
      cand_out[[length(cand_out) + 1]] <- tab %>%
        transmute(target = target, variant = variant, rep = rep, fold = f, strategy, label, learner,
                  n_features = n, inner_cv_mae = cv, inner_train_mae = train, overfit)
      message(target, " ", variant, " rep ", rep, " fold ", f, ": outer MAE ", round(best$outer, 4))
    }
  }
  list(per_fold = bind_rows(out), top10 = bind_rows(top10_out), candidates = bind_rows(cand_out))
}

# Each parameter/variant is saved as soon as it finishes, so a crash or an
# interrupted session does not lose the runs that are already done.
runs <- tidyr::expand_grid(param = names(targets), variant = c("all", "physio"))
for (i in seq_len(nrow(runs))) {
  p <- runs$param[i]; v <- runs$variant[i]
  f <- file.path(out_dir, paste0("nested_cv_", p, "_", v, ".csv"))
  if (file.exists(f)) { message("Already done: ", f); next }
  r <- run_nested(targets[[p]], v, repeats = if (v == "all") 2 else 1)
  write.csv(r$per_fold, f, row.names = FALSE)
  write.csv(r$top10, file.path(out_dir, paste0("top10_", p, "_", v, ".csv")), row.names = FALSE)
  write.csv(r$candidates, file.path(out_dir, paste0("candidates_", p, "_", v, ".csv")), row.names = FALSE)
}

nested_res <- list.files(out_dir, pattern = "^nested_cv_.*_(all|physio)\\.csv$", full.names = TRUE) %>%
  map(read.csv) %>%
  list_rbind()
stopifnot("No nested CV results found - check that the runs above printed 'fold' messages" =
            nrow(nested_res) > 0 && all(c("target", "variant") %in% names(nested_res)))
write.csv(nested_res, file.path(out_dir, "nested_cv_per_fold.csv"), row.names = FALSE)

# Top 10 features per outer fold (Combination strategy) and inner-CV scores of every candidate
combine <- function(prefix) list.files(out_dir, pattern = paste0("^", prefix, "_.*_(all|physio)\\.csv$"), full.names = TRUE) %>%
  map(read.csv) %>% list_rbind()
write.csv(combine("top10"), file.path(out_dir, "nested_cv_top10_per_fold.csv"), row.names = FALSE)
write.csv(combine("candidates"), file.path(out_dir, "nested_cv_all_candidates.csv"), row.names = FALSE)

# ---- Summary (MAE as % of each parameter's range) -----------------------------------
summary_tab <- nested_res %>%
  group_by(target, variant) %>%
  summarise(across(c(outer_mae, outer_combination, outer_temporal, outer_single,
                     baseline_mean, baseline_T0pre_lm),
                   list(mean = ~ 100 * mean(.x), sd = ~ 100 * sd(.x))),
            candidates_per_fold = median(n_candidates), .groups = "drop")
write.csv(summary_tab, file.path(out_dir, "nested_cv_summary.csv"), row.names = FALSE)
print(summary_tab)

# How often each strategy / learner was selected in the outer folds
nested_res %>% count(target, variant, selected_strategy, learner) %>%
  write.csv(file.path(out_dir, "nested_cv_selected_models.csv"), row.names = FALSE)
