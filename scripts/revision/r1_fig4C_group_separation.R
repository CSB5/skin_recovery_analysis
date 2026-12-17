# r1_fig4C_group_separation.R ---------------------------------------------------
# Reviewer 1, Figure 4: "The 6 types look so distinct ... are there samples that are
# in between these types? ... a PCoA plot to verify that there are 6 subtypes."
#
# The six groups are defined on the theta (Yue-Clayton) stability time series using a
# Global Alignment Kernel (GAK) distance, so the direct test is in that space:
#   A  PCoA of the GAK distance matrix, coloured by group (saved labels)
#   B  per-series silhouette width (negative / low = in between groups)
#   C  k = 2..10: normalised silhouette, Dunn and Davies-Bouldin and their mean (tsclust, GAK,
#      median centroid; needs dtwclust), i.e. the criterion in Methods; is 6 the optimum?
#   D  PCoA of Bray-Curtis composition (all 432 libraries), for comparison only:
#      groups were NOT defined on composition
# plus: dorsal/ventral concordance (n of 36 subjects) with a permutation null,
#       sensitivity of silhouette to the GAK bandwidth, and (if dtwclust is installed)
#       ARI / Jaccard stability over 500 random 80% subsamples (tsclust, GAK, median centroid, k = 6).
#
# The saved labels (results/metadata.withgrp.Apr15.RDS) are used throughout so the
# groups match the manuscript. If dtwclust is available it computes the distance
# (same as the clustering); otherwise a built-in GAK (Cuturi 2011) is used.
# Run from the project root; needs r1_fig4C_common.R.
# ------------------------------------------------------------------------------
rm(list=ls())
source(here::here("scripts", "revision", "r1_fig4C_common.R"))
set.seed(123)
n_boot <- as.integer(Sys.getenv("R1_NBOOT", unset = 500))   # subsampling repeats
prop <- 0.8                                                 # fraction of series per subsample
have_dtwclust <- requireNamespace("dtwclust", quietly = TRUE)
test_fallback <- Sys.getenv("R1_TEST_FALLBACK") == "1"      # code-path test only (PAM stand-in); never use for results
if (test_fallback) have_dtwclust <- FALSE
cat("dtwclust available:", have_dtwclust, "\n")

# ---- series, labels, theta matrix ------------------------------------------------
lab <- meta %>% distinct(series, subject_id, side, age_g, group)
X <- as.matrix(data_wide)
stopifnot(setequal(rownames(X), lab$series))
lab <- lab[match(rownames(X), lab$series), ]
grp <- lab$group

# ---- GAK distance ----------------------------------------------------------------------
gak_kernel <- function(x, y, sigma) {
  n <- length(x); m <- length(y)
  loc <- function(d) { k <- exp(-d^2 / (2 * sigma^2)); k / (2 - k) }
  M <- matrix(0, n + 1, m + 1); M[1, 1] <- 1
  for (i in seq_len(n)) for (j in seq_len(m))
    M[i + 1, j + 1] <- loc(x[i] - y[j]) * (M[i, j + 1] + M[i + 1, j] + M[i, j])
  M[n + 1, m + 1]
}
gak_dist_matrix <- function(X, sigma) {
  n <- nrow(X); self <- sapply(seq_len(n), function(i) gak_kernel(X[i, ], X[i, ], sigma))
  D <- matrix(0, n, n, dimnames = list(rownames(X), rownames(X)))
  for (i in seq_len(n - 1)) for (j in (i + 1):n)
    D[i, j] <- D[j, i] <- 1 - gak_kernel(X[i, ], X[j, ], sigma) / sqrt(self[i] * self[j])
  D
}
vals <- as.vector(X); pr <- cbind(sample(vals, 1e5, TRUE), sample(vals, 1e5, TRUE))
base_sigma <- median(abs(pr[, 1] - pr[, 2]))   # typical difference between two theta values
D_by_sigma <- lapply(c(0.5, 1, 2), function(f) gak_dist_matrix(X, base_sigma * f)); names(D_by_sigma) <- c("0.5x", "1x", "2x")
ts_list <- lapply(seq_len(nrow(X)), function(i) as.numeric(X[i, ])); names(ts_list) <- rownames(X)
D <- NULL
if (have_dtwclust) {
  D <- tryCatch({ Dm <- as.matrix(proxy::dist(ts_list, method = "gak")); dimnames(Dm) <- list(rownames(X), rownames(X)); Dm },
                error = function(e) { message("dtwclust GAK distance failed (", conditionMessage(e), "); using built-in GAK"); NULL })
  if (!is.null(D)) dist_source <- "dtwclust GAK (default bandwidth)"
}
if (is.null(D)) {
  D <- D_by_sigma[["1x"]]
  dist_source <- sprintf("built-in GAK, sigma = %.3f (median |theta_i - theta_j|)", base_sigma)
}
saveRDS(D, file.path(res_dir, "gak_distance_matrix.rds"))   # re-used by r1_fig4C_cluster_validity.R
cat("Distance:", dist_source, "\n")

# ---- A: PCoA of the GAK distances ------------------------------------------------------
pc <- cmdscale(as.dist(D), k = 2, eig = TRUE)
ve <- 100 * pc$eig[1:2] / sum(pc$eig[pc$eig > 0])
dfA <- tibble(series = rownames(D), PC1 = pc$points[, 1], PC2 = pc$points[, 2]) %>% left_join(lab, by = "series")
pA <- ggplot(dfA, aes(PC1, PC2, colour = group, shape = side)) +
  stat_ellipse(aes(group = group), type = "norm", level = 0.8, linewidth = 0.4, 
               show.legend = FALSE) +
  geom_point(size = 2.2) +
  scale_colour_manual(values = group_colours, name = "Group") +
  scale_shape_manual(values = c(Dorsal = 16, Ventral = 17), name = "Site") +
  labs(x = sprintf("PCo1 (%.0f%%)", ve[1]), y = sprintf("PCo2 (%.0f%%)", ve[2]),
       title = "PCoA of GAK distances between stability trajectories") +
  theme_pubr(legend = "right", border = TRUE, base_size = 12)

pA

ggsave(file.path(res_dir, "Supplementary_Figure_PCoA_GAK.pdf"), pA, width = 6, height = 5)
ggsave(file.path(res_dir, "Supplementary_Figure_PCoA_GAK.png"), pA, width = 7, height = 5, dpi = 300)
# ---- B: silhouette ----------------------------------------------------------------------
sil <- silhouette(as.integer(grp), as.dist(D))
sil_df <- tibble(series = rownames(D), sil_width = sil[, "sil_width"],
                 neighbour = factor(levels(grp)[sil[, "neighbor"]], levels = group_levels)) %>% left_join(lab, by = "series") %>%
  mutate(flag = case_when(sil_width < 0 ~ "negative (closer to another group)",
                          sil_width < 0.25 ~ "weak (<0.25)", TRUE ~ "clear (>=0.25)"))
sil_df <- sil_df %>% arrange(group, desc(sil_width)) %>% mutate(order = row_number())
pB <- ggplot(sil_df, aes(order, sil_width, fill = group)) + geom_col(width = 1) +
  geom_hline(yintercept = 0, linewidth = 0.3) + geom_hline(yintercept = 0.25, linetype = "dashed", linewidth = 0.3) +
  scale_fill_manual(values = group_colours, guide = "none") + facet_grid(~group, scales = "free_x", space = "free_x") +
  labs(x = "Site series", y = "Silhouette width", title = "B  Per-series silhouette (<0 = nearer another group)") +
  theme_pubr(border = TRUE, base_size = 9) + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
sil_summary <- sil_df %>% group_by(group) %>%
  summarise(n = n(), mean_silhouette = mean(sil_width), n_negative = sum(sil_width < 0), n_weak_lt_0.25 = sum(sil_width < 0.25),
            most_common_neighbour = names(sort(table(neighbour), decreasing = TRUE))[1], .groups = "drop")
overall_sil <- mean(sil_df$sil_width)

# ---- C: how was k chosen? Normalised silhouette, Dunn and Davies-Bouldin (as in Methods) ------------
# Same procedure as numclust_tsclustsbd(): for each k, tsclust (partitional, GAK, median centroid,
# seed 123 = the method that produced the saved groups), then dtwclust::cvi(). Each index is min-max
# normalised across k (Sil and Dunn: higher is better; DB: lower is better) and the three are averaged.
# Dunn is normalised from the Dunn index itself (cvi "D"), not from the silhouette.
min_max <- function(x, higher_better = TRUE) {
  r <- if (higher_better) x - min(x) else max(x) - x
  r / (max(x) - min(x))
}
k_tab <- NULL
if (have_dtwclust) {
  cvi_raw <- do.call(rbind, lapply(2:10, function(k) {
    cl <- dtwclust::tsclust(ts_list, type = "partitional", k = k, distance = "gak", centroid = "median", seed = 123)
    v <- dtwclust::cvi(cl, type = c("Sil", "D", "DB"))
    tibble(k = k, Sil = unname(v["Sil"]), Dunn = unname(v["D"]), DB = unname(v["DB"]))
  }))
  k_tab <- cvi_raw %>% mutate(
    Sil_norm = min_max(Sil), Dunn_norm = min_max(Dunn), DB_norm = min_max(DB, higher_better = FALSE),
    combined = (Sil_norm + Dunn_norm + DB_norm) / 3)
  best_k <- k_tab$k[which.max(k_tab$combined)]
  cat("k with the highest mean normalised index:", best_k, "\n"); print(as.data.frame(k_tab), digits = 3)
  write.csv(k_tab, file.path(res_dir, "cluster_number_indices.csv"), row.names = FALSE)
  k_long <- k_tab %>% select(k, `Silhouette (norm.)` = Sil_norm, `Dunn (norm.)` = Dunn_norm, `Davies-Bouldin (norm.)` = DB_norm, `Mean of three` = combined) %>%
    pivot_longer(-k, names_to = "index", values_to = "value") %>% mutate(index = factor(index, levels = unique(index)))
  pC <- ggplot(k_long, aes(k, value, colour = index, linewidth = index == "Mean of three")) + geom_line() + geom_point(size = 1.4) +
    geom_vline(xintercept = 6, linetype = "dashed", colour = "#AA3377") +
    scale_linewidth_manual(values = c(`TRUE` = 1.1, `FALSE` = 0.5), guide = "none") +
    scale_colour_manual(values = c("#0072B2", "#009E73", "#E69F00", "black"), name = NULL) +
    scale_x_continuous(breaks = 2:10) +
    labs(x = "Number of clusters (k)", y = "Normalised index (0-1, higher = better)",
         title = "Cluster-number indices (tsclust, GAK, median)") +
    theme_pubr(legend = "bottom", border = TRUE, base_size = 12)
  
} else {
  warning("dtwclust not installed: panel C falls back to mean silhouette of PAM on the GAK distance; NOT the index used in Methods.")
  k_tab <- tibble(k = 2:10) %>% mutate(
    mean_silhouette_PAM = sapply(k, function(k) mean(silhouette(pam(as.dist(D), k, diss = TRUE)$clustering, as.dist(D))[, "sil_width"])))
  pC <- ggplot(k_tab, aes(k, mean_silhouette_PAM)) + geom_line() + geom_point() +
    geom_hline(yintercept = overall_sil, linetype = "dashed", colour = "#AA3377") +
    scale_x_continuous(breaks = 2:10) +
    labs(x = "Number of clusters (k)", y = "Mean silhouette (PAM on GAK distance; stand-in)", title = "C  Cluster-number check (stand-in)") +
    theme_pubr(border = TRUE, base_size = 9)
}
ggsave(file.path(res_dir, "Supplementary_Figure_cluster_indices.pdf"), pC, width = 6, height = 5)
ggsave(file.path(res_dir, "Supplementary_Figure_cluster_indices.png"), pC, width = 6, height = 5, dpi = 300)
# ---- D: composition PCoA (comparison only) -----------------------------------------------
Pm <- as.matrix(tax_woblank)[, meta$library_id]
bc <- vegdist(t(Pm), method = "bray")
pcb <- cmdscale(bc, k = 2, eig = TRUE); veb <- 100 * pcb$eig[1:2] / sum(pcb$eig[pcb$eig > 0])
dfD <- tibble(library_id = meta$library_id, PC1 = pcb$points[, 1], PC2 = pcb$points[, 2]) %>% left_join(meta, by = "library_id")
pD <- ggplot(dfD, aes(PC1, PC2, colour = group)) + geom_point(size = 0.9, alpha = 0.7) +
  scale_colour_manual(values = group_colours, name = "Group") +
  labs(x = sprintf("PCo1 (%.0f%%)", veb[1]), y = sprintf("PCo2 (%.0f%%)", veb[2]),
       title = "D  PCoA of Bray-Curtis composition (432 libraries; groups not defined on composition)") +
  theme_pubr(legend = "right", border = TRUE, base_size = 9)


fig <- (pA | pC) / pB / pD + plot_layout(heights = c(1, 0.7, 1))
ggsave(file.path(res_dir, "Supplementary_Figure_group_separation.pdf"), fig, width = 10, height = 13)
ggsave(file.path(res_dir, "Supplementary_Figure_group_separation.png"), fig, width = 10, height = 13, dpi = 200)
write.csv(sil_df %>% select(series, subject_id, side, age_g, group, sil_width, nearest_other_group = neighbour, flag),
          file.path(res_dir, "silhouette_per_series.csv"), row.names = FALSE)
write.csv(sil_summary, file.path(res_dir, "silhouette_per_group.csv"), row.names = FALSE)
if (!have_dtwclust) write.csv(k_tab, file.path(res_dir, "silhouette_vs_k.csv"), row.names = FALSE)

# ---- Sensitivity of silhouette to GAK bandwidth ---------------------------------------------
sens <- tibble(bandwidth = names(D_by_sigma), mean_silhouette = sapply(D_by_sigma, function(Dm) mean(silhouette(as.integer(grp), as.dist(Dm))[, "sil_width"])),
               n_negative = sapply(D_by_sigma, function(Dm) sum(silhouette(as.integer(grp), as.dist(Dm))[, "sil_width"] < 0)))
write.csv(sens, file.path(res_dir, "silhouette_bandwidth_sensitivity.csv"), row.names = FALSE)

# ---- Dorsal/ventral concordance (n of 36) with permutation null ---------------------------------
conc_n <- function(g) { w <- lab %>% mutate(g = g) %>% select(subject_id, side, g) %>% pivot_wider(names_from = side, values_from = g); sum(w$Dorsal == w$Ventral) }
obs <- conc_n(as.character(grp))
perm <- replicate(10000, conc_n(sample(as.character(grp))))
conc <- tibble(n_subjects = n_distinct(lab$subject_id), same_group_dorsal_ventral = obs,
               expected_by_chance = mean(perm), perm_p_ge_observed = (sum(perm >= obs) + 1) / (length(perm) + 1))
write.csv(conc, file.path(res_dir, "dorsal_ventral_concordance.csv"), row.names = FALSE)

# ---- Group x age / site (for R2 comment 5, same labels) ------------------------------------------
cat("\nGroup x age:\n"); print(table(lab$group, lab$age_g)); cat("Group x site:\n"); print(table(lab$group, lab$side))

# ---- Stability of the clustering: ARI and Jaccard over repeated 80% subsamples -----------------------------
# Design: reference = the saved groups; each repeat clusters a random
# 80% of the series (without replacement) with tsclust (GAK distance, median centroid, k = 6) and compares with
# the reference on the series that were sampled. Jaccard = best-matching subsample cluster for each reference
# cluster, with the reference cluster restricted to the sampled series (so the maximum is 1).
# The same subsample assignments are saved and re-used for the consensus heatmap in r1_fig4C_cluster_validity.R.
ari <- function(a, b) { tab <- table(a, b); cn2 <- function(x) x * (x - 1) / 2
  s <- sum(cn2(tab)); ra <- sum(cn2(rowSums(tab))); cb <- sum(cn2(colSums(tab))); e <- ra * cb / cn2(sum(tab)); (s - e) / ((ra + cb) / 2 - e) }
ref_saved <- as.integer(grp)                       # 1..6 in the order of group_levels
boot_summary <- NULL
if (have_dtwclust || test_fallback) {
  fit_labels <- if (have_dtwclust) {
    function(ids, seed) dtwclust::tsclust(ts_list[ids], type = "partitional", k = 6, distance = "gak", centroid = "median", seed = seed)@cluster
  } else {
    warning("TEST MODE: PAM stand-in, results are not valid")
    function(ids, seed) cluster::pam(as.dist(D[ids, ids]), 6, diss = TRUE)$clustering
  }
  rerun <- fit_labels(seq_len(n <- length(ts_list)), 123)
  repro <- ari(rerun, ref_saved); cat("ARI between a re-run with seed 123 and the saved groups:", round(repro, 3), "\n")
  assignments <- matrix(NA_integer_, n, n_boot, dimnames = list(rownames(X), NULL))
  ari_b <- numeric(n_boot); jac_b <- matrix(NA_real_, 6, n_boot, dimnames = list(levels(grp), NULL))
  for (b in seq_len(n_boot)) {
    ids <- sort(sample(n, floor(prop * n))); cl <- fit_labels(ids, 1000 + b)
    assignments[ids, b] <- cl
    ari_b[b] <- ari(ref_saved[ids], cl)
    for (g in 1:6) {
      ref_set <- ids[ref_saved[ids] == g]; if (!length(ref_set)) next
      jac_b[g, b] <- max(sapply(unique(cl), function(h) { s2 <- ids[cl == h]; length(intersect(ref_set, s2)) / length(union(ref_set, s2)) }))
    }
    if (b %% 50 == 0) message("subsample ", b, " / ", n_boot)
  }
  saveRDS(assignments, file.path(res_dir, "subsample_assignments_k6_tsclust.rds"))
  # Hennig (2007) clusterboot convention: Jaccard > 0.75 stable, 0.6-0.75 pattern present, < 0.6 unstable
  interp <- function(j) ifelse(j > 0.75, "stable", ifelse(j >= 0.6, "pattern present, not highly stable", "unstable"))
  jm <- rowMeans(jac_b, na.rm = TRUE)
  boot_summary <- tibble(metric = c("ARI (all groups)", paste0("Jaccard ", levels(grp))),
                         mean = c(mean(ari_b), jm), sd = c(sd(ari_b), apply(jac_b, 1, sd, na.rm = TRUE)),
                         q2.5 = c(quantile(ari_b, 0.025), apply(jac_b, 1, quantile, 0.025, na.rm = TRUE)),
                         q97.5 = c(quantile(ari_b, 0.975), apply(jac_b, 1, quantile, 0.975, na.rm = TRUE)),
                         interpretation = c(NA, interp(jm)), n_repeats = n_boot, subsample = prop,
                         ARI_rerun_seed123_vs_saved = c(repro, rep(NA, 6)))
  write.csv(boot_summary, file.path(res_dir, "bootstrap_ARI_Jaccard.csv"), row.names = FALSE)
  write.csv(tibble(repeat_id = seq_len(n_boot), ARI = ari_b) %>% bind_cols(as_tibble(t(jac_b))), file.path(res_dir, "bootstrap_per_repeat.csv"), row.names = FALSE)
  pS1 <- ggplot(tibble(ARI = ari_b), aes(ARI)) + geom_histogram(bins = 25, fill = "grey70", colour = "white") + geom_vline(xintercept = mean(ari_b), colour = "#AA3377") +
    labs(x = "Adjusted Rand index vs saved groups", y = "Repeats", title = sprintf("A  ARI over %d subsamples (mean %.2f)", n_boot, mean(ari_b))) + theme_pubr(border = TRUE, base_size = 9)
  jl <- as_tibble(t(jac_b)) %>% pivot_longer(everything(), names_to = "group", values_to = "Jaccard") %>% mutate(group = factor(group, levels = group_levels))
  pS2 <- ggplot(jl, aes(group, Jaccard, fill = group)) + geom_boxplot(outlier.size = 0.5) + scale_fill_manual(values = group_colours, guide = "none") +
    geom_hline(yintercept = c(0.6, 0.75), linetype = "dashed", linewidth = 0.3) + coord_cartesian(ylim = c(0, 1)) +
    labs(x = NULL, y = "Best-match Jaccard", title = "B  Cluster stability (dashed: 0.6 and 0.75)") + theme_pubr(border = TRUE, base_size = 9)
  ggsave(file.path(res_dir, "Supplementary_Figure_bootstrap_stability.png"), pS1 | pS2, width = 9, height = 3.6, dpi = 200)
  ggsave(file.path(res_dir, "Supplementary_Figure_bootstrap_stability.pdf"), pS1 | pS2, width = 9, height = 3.6)
  print(boot_summary, width = Inf)
} else message("dtwclust not installed: skipped ARI/Jaccard. install.packages('dtwclust') and re-run.")

cat("\nOverall mean silhouette (saved groups):", round(overall_sil, 3), "\n"); print(sil_summary, width = Inf)
print(table(sil_df$flag)); print(k_tab); print(sens); print(conc)
