# r1_fig4C_cluster_validity.R ---------------------------------------------------
# Reviewer 1, Figure 4: are there really six groups, and are there in-between series?
# Complements r1_fig4C_group_separation.R (silhouette) with
#   1  consensus clustering: 500 x 80% subsamples, co-clustering heatmap, per-series
#      "own group" vs "nearest competing group" consensus
#   2  stability across k = 2..10 (consensus CDF, proportion of ambiguous pairs, PAC)
#   3  null test (SigClust-style): is the six-group fit tighter than a structureless
#      Gaussian continuum with the same spread? Also repeated without U-H.
#   4  every individual trajectory behind each group mean
# Consensus at k = 6 uses the 500 subsample clusterings made with the original method
# (tsclust, GAK, median centroid) by r1_fig4C_group_separation.R when its output exists;
# otherwise, and for the k = 2..10 scan, PAM (k-medoids) on the GAK distance is used
# (agreement of PAM k = 6 with the saved groups is reported). Run group_separation first. Saved labels
# (results/metadata.withgrp.Apr15.RDS) define the groups throughout.
# Run from the project root; needs r1_fig4C_common.R.
# ------------------------------------------------------------------------------
rm(list=ls())
source(here::here("scripts", "revision", "r1_fig4C_common.R"))
set.seed(123)
B <- as.integer(Sys.getenv("R1_B", 500)); frac <- 0.8; n_null <- as.integer(Sys.getenv("R1_NNULL", 1000))

lab <- meta %>% distinct(series, subject_id, side, age_g, group)
X <- as.matrix(data_wide); lab <- lab[match(rownames(X), lab$series), ]
grp <- lab$group; n <- nrow(X)

# ---- GAK distance (same as r1_fig4C_group_separation.R) ----------------------------
gak_kernel <- function(x, y, sigma) {
  nn <- length(x); mm <- length(y); loc <- function(d) { k <- exp(-d^2 / (2 * sigma^2)); k / (2 - k) }
  M <- matrix(0, nn + 1, mm + 1); M[1, 1] <- 1
  for (i in seq_len(nn)) for (j in seq_len(mm)) M[i + 1, j + 1] <- loc(x[i] - y[j]) * (M[i, j + 1] + M[i + 1, j] + M[i, j])
  M[nn + 1, mm + 1]
}
gak_dist_matrix <- function(X, sigma) {
  n <- nrow(X); self <- sapply(seq_len(n), function(i) gak_kernel(X[i, ], X[i, ], sigma))
  D <- matrix(0, n, n, dimnames = list(rownames(X), rownames(X)))
  for (i in seq_len(n - 1)) for (j in (i + 1):n) D[i, j] <- D[j, i] <- 1 - gak_kernel(X[i, ], X[j, ], sigma) / sqrt(self[i] * self[j])
  D
}
vals <- as.vector(X); pr <- cbind(sample(vals, 1e5, TRUE), sample(vals, 1e5, TRUE))
base_sigma <- median(abs(pr[, 1] - pr[, 2]))
D_list <- lapply(c(0.5, 1, 2), function(f) gak_dist_matrix(X, base_sigma * f)); names(D_list) <- c("0.5x", "1x", "2x")
D <- D_list[["1x"]]
dist_file <- file.path(res_dir, "gak_distance_matrix.rds")   # written by r1_fig4C_group_separation.R (dtwclust GAK if installed)
if (file.exists(dist_file)) { Dsaved <- readRDS(dist_file); if (setequal(rownames(Dsaved), rownames(X))) { D <- Dsaved[rownames(X), rownames(X)]; D_list[["1x"]] <- D; cat("Using saved distance matrix\n") } }

ari <- function(a, b) { tab <- table(a, b); cn2 <- function(x) x * (x - 1) / 2
  s <- sum(cn2(tab)); ra <- sum(cn2(rowSums(tab))); cb <- sum(cn2(colSums(tab))); e <- ra * cb / cn2(sum(tab)); (s - e) / ((ra + cb) / 2 - e) }

# ---- 1/2. Consensus clustering ----------------------------------------------------------
consensus <- function(Dm, k, B, frac) {
  n <- nrow(Dm); tog <- both <- matrix(0, n, n)
  for (b in seq_len(B)) {
    idx <- sort(sample(n, round(frac * n)))
    cl <- cluster::pam(as.dist(Dm[idx, idx]), k, diss = TRUE)$clustering
    both[idx, idx] <- both[idx, idx] + 1; tog[idx, idx] <- tog[idx, idx] + outer(cl, cl, "==")
  }
  M <- tog / both; diag(M) <- 1; dimnames(M) <- dimnames(Dm); M
}
pac <- function(M, lo = 0.1, hi = 0.9) { v <- M[upper.tri(M)]; mean(v > lo & v < hi) }

M_k <- lapply(2:10, function(k) consensus(D, k, B, frac)); names(M_k) <- 2:10
pac_tab <- tibble(k = 2:10, PAC = sapply(M_k, pac))
consensus_source <- "PAM on GAK distance (stand-in; run r1_fig4C_group_separation.R with dtwclust for the original method)"
asg_file <- file.path(res_dir, "subsample_assignments_k6_tsclust.rds")
if (file.exists(asg_file)) {            # original method: tsclust (GAK, median centroid, k = 6) on 80% subsamples
  A <- readRDS(asg_file); A <- A[rownames(X), , drop = FALSE]
  tog <- both <- matrix(0, nrow(A), nrow(A))
  for (b in seq_len(ncol(A))) { ok <- which(!is.na(A[, b])); both[ok, ok] <- both[ok, ok] + 1; tog[ok, ok] <- tog[ok, ok] + outer(A[ok, b], A[ok, b], "==") }
  M6a <- tog / both; diag(M6a) <- 1; dimnames(M6a) <- dimnames(D)
  M_k[["6"]] <- M6a; pac_tab$PAC[pac_tab$k == 6] <- pac(M6a)
  consensus_source <- sprintf("tsclust GAK/median, %d subsamples of 80%% (k = 6)", ncol(A))
}
cat("Consensus (k = 6) source:", consensus_source, "\n")
M6 <- M_k[["6"]]
pam6 <- cluster::pam(as.dist(D), 6, diss = TRUE)$clustering
ari_pam_saved <- ari(pam6, as.integer(grp))

# Per-series consensus with own group vs best competing group
gl <- levels(grp)
per_series <- map_dfr(seq_len(n), function(i) {
  m <- sapply(gl, function(g) { j <- which(grp == g & seq_len(n) != i); mean(M6[i, j]) })
  own <- m[as.character(grp[i])]; oth <- m[names(m) != as.character(grp[i])]
  tibble(series = rownames(D)[i], group = grp[i], own_group_consensus = own,
         nearest_other_group = names(which.max(oth)), nearest_other_consensus = max(oth), margin = own - max(oth))
}) %>% left_join(lab %>% select(series, subject_id, side, age_g), by = "series") %>%
  mutate(status = case_when(margin < 0 ~ "closer to another group", margin < 0.1 ~ "in between (margin < 0.1)",
                            own_group_consensus < 0.5 ~ "own group, loosely held (< 0.5)", TRUE ~ "clearly in own group"))
grp_i <- outer(grp, grp, "==") & upper.tri(M6)
per_group <- per_series %>% group_by(group) %>%
  summarise(n = n(), mean_own_consensus = mean(own_group_consensus), mean_best_other = mean(nearest_other_consensus),
            n_in_between_or_other = sum(margin < 0.1), n_closer_to_other = sum(margin < 0), .groups = "drop")
overall <- tibble(consensus_source = consensus_source, within_group_mean_consensus = mean(M6[grp_i]), between_group_mean_consensus = mean(M6[outer(grp, grp, "!=") & upper.tri(M6)]),
                  PAC_k6 = pac(M6), ARI_PAM6_vs_saved = ari_pam_saved)

# Sensitivity to GAK bandwidth
sens <- map_dfr(names(D_list), function(nm) {
  Mb <- consensus(D_list[[nm]], 6, 200, frac)
  tibble(bandwidth = nm, ARI_PAM6_vs_saved = ari(cluster::pam(as.dist(D_list[[nm]]), 6, diss = TRUE)$clustering, as.integer(grp)),
         PAC_k6 = pac(Mb), within_consensus = mean(Mb[grp_i]), between_consensus = mean(Mb[outer(grp, grp, "!=") & upper.tri(Mb)]))
})

# ---- 3. Null test: is the six-group fit tighter than a structureless continuum? ---------------
ci_stat <- function(Y, k) { km <- kmeans(Y, k, nstart = 20); km$tot.withinss / km$totss }
null_test <- function(Dm, ks, n_null) {
  mds <- cmdscale(as.dist(Dm), k = min(nrow(Dm) - 1, 20), eig = TRUE)
  keep <- which(mds$eig[seq_len(ncol(mds$points))] > 1e-8); Y <- mds$points[, keep, drop = FALSE]
  sdv <- sqrt(colSums(Y^2) / (nrow(Y) - 1))                    # spread along each axis
  map_dfr(ks, function(k) {
    obs <- ci_stat(Y, k)
    nul <- replicate(n_null, ci_stat(sapply(sdv, function(s) rnorm(nrow(Y), 0, s)), k))
    tibble(k = k, observed_CI = obs, null_median_CI = median(nul), p = (sum(nul <= obs) + 1) / (n_null + 1))
  }) %>% mutate(n_series = nrow(Dm), axes_used = ncol(Y))
}
nt_all <- null_test(D, 2:8, n_null) %>% mutate(subset = "All 72 series")
noUH <- grp != "U-H"
nt_noUH <- null_test(D[noUH, noUH], 2:7, n_null) %>% mutate(subset = "Without U-H (61 series)")
nt <- bind_rows(nt_all, nt_noUH)

# 3b. Stricter null: simulate 72 trajectories from a multivariate normal fitted to the observed
#     theta series (same means, variances and correlations between timepoints, clipped to
#     [0,1]), then run the SAME pipeline (GAK distance -> PCoA -> k-means cluster index).
#     This respects the bounded, correlated nature of theta that the Gaussian-on-axes null ignores.
n_sim <- as.integer(Sys.getenv("R1_NSIM", 300))
ci_from_D <- function(Dm, ks) {
  mds <- cmdscale(as.dist(Dm), k = min(nrow(Dm) - 1, 20), eig = TRUE)
  keep <- which(mds$eig[seq_len(ncol(mds$points))] > 1e-8); Y <- mds$points[, keep, drop = FALSE]
  sapply(ks, function(k) ci_stat(Y, k))
}
null_pipeline <- function(Xs, ks, n_sim, sigma) {
  obs <- ci_from_D(gak_dist_matrix(Xs, sigma), ks)
  mu <- colMeans(Xs); R <- chol(cov(Xs))
  sim <- replicate(n_sim, { Z <- matrix(rnorm(nrow(Xs) * ncol(Xs)), nrow(Xs)) %*% R + rep(mu, each = nrow(Xs))
                            Z <- pmin(pmax(Z, 0), 1); rownames(Z) <- rownames(Xs); ci_from_D(gak_dist_matrix(Z, sigma), ks) })
  tibble(k = ks, observed_CI = obs, null_median_CI = apply(sim, 1, median),
         p = (rowSums(sim <= obs) + 1) / (n_sim + 1), n_series = nrow(Xs))
}
ntB <- bind_rows(null_pipeline(X, 2:8, n_sim, base_sigma) %>% mutate(subset = "All 72 series"),
                 null_pipeline(X[noUH, ], 2:7, n_sim, base_sigma) %>% mutate(subset = "Without U-H (61 series)")) %>%
  mutate(null = "Null 2: simulated trajectories")
nt <- nt %>% mutate(null = "Null 1: Gaussian on PCoA axes") %>% bind_rows(ntB)
write.csv(ntB, file.path(res_dir, "null_test_pipeline_simulation.csv"), row.names = FALSE)

# ---- 4. Individual trajectories -----------------------------------------------------------------
tj <- as.data.frame(X) %>% rownames_to_column("series") %>% pivot_longer(-series, names_to = "tp", values_to = "theta") %>%
  left_join(lab, by = "series") %>% mutate(tp = factor(tp, levels = colnames(X)))
tj_mean <- tj %>% group_by(group, tp) %>% summarise(theta = mean(theta), .groups = "drop")
n_lab <- lab %>% count(group) %>% mutate(lbl = factor(paste0(group, " (n = ", n, ")"), levels = paste0(group_levels, " (n = ", n[match(group_levels, group)], ")")))
tj <- tj %>% left_join(n_lab %>% select(group, lbl), by = "group"); tj_mean <- tj_mean %>% left_join(n_lab %>% select(group, lbl), by = "group")
pT <- ggplot(tj, aes(tp, theta, group = series, colour = group)) +
  geom_line(alpha = 0.45, linewidth = 0.35) +
  geom_line(data = tj_mean, aes(group = group), linewidth = 1.4, colour = "black") +
  geom_line(data = tj_mean, aes(group = group), linewidth = 0.8) +
  facet_wrap(~lbl, nrow = 1) + scale_colour_manual(values = group_colours, guide = "none") +
  scale_x_discrete(labels = c("T0-Post" = "0h-Post", "T1" = "6h", "T2" = "24h", "T3" = "48h", "T4" = "72h")) +
  labs(x = NULL, y = "Theta vs previous timepoint", title = "Every site series (thin lines) and the group mean (thick line)") +
  theme_pubr(border = TRUE, base_size = 9, x.text.angle = 90)
ggsave(file.path(res_dir, "Supplementary_Figure_individual_trajectories.png"), pT, width = 11, height = 3.4, dpi = 200)
ggsave(file.path(res_dir, "Supplementary_Figure_individual_trajectories.pdf"), pT, width = 11, height = 3.4)

# ---- Figure: consensus heatmap, CDF/PAC, null ----------------------------------------------------------
ord <- per_series %>% arrange(group, desc(own_group_consensus)) %>% pull(series)
hm <- as.data.frame(M6[ord, ord]) %>% rownames_to_column("a") %>% pivot_longer(-a, names_to = "b", values_to = "consensus") %>%
  mutate(a = factor(a, levels = ord), b = factor(b, levels = rev(ord)))
strip <- tibble(series = ord, group = lab$group[match(ord, lab$series)]) %>% mutate(series = factor(series, levels = ord))
pH <- ggplot(hm, aes(a, b, fill = consensus)) + geom_tile() + scale_fill_viridis_c(name = "Co-clustering\nfrequency", limits = c(0, 1)) +
  labs(x = NULL, y = NULL, title = "A  Consensus clustering (k = 6): how often two series are grouped together", subtitle = consensus_source) +
  theme_pubr(legend = "right", border = TRUE, base_size = 9) + theme(axis.text = element_blank(), axis.ticks = element_blank())
pS <- ggplot(strip, aes(series, 1, fill = group)) + geom_tile() + scale_fill_manual(values = group_colours, name = "Saved group") +
  theme_void(base_size = 9) + theme(legend.position = "bottom")
cdf <- map_dfr(names(M_k), function(k) { v <- sort(M_k[[k]][upper.tri(M_k[[k]])]); tibble(k = as.integer(k), x = v, y = seq_along(v) / length(v)) })
pCDF <- ggplot(cdf, aes(x, y, colour = factor(k))) + geom_step(linewidth = 0.5) + scale_colour_viridis_d(name = "k") +
  labs(x = "Consensus value", y = "CDF", title = "B  Consensus CDF, k = 2-10") + theme_pubr(legend = "right", border = TRUE, base_size = 9)
pPAC <- ggplot(pac_tab, aes(k, PAC)) + geom_line() + geom_point() + scale_x_continuous(breaks = 2:10) +
  labs(x = "k", y = "Proportion of ambiguous pairs (PAC)", title = "C  PAC by k (lower = more stable)") + theme_pubr(border = TRUE, base_size = 9)
pN <- ggplot(nt, aes(k)) + geom_col(aes(y = null_median_CI), fill = "grey80", width = 0.7) +
  geom_point(aes(y = observed_CI), size = 2) + geom_text(aes(y = observed_CI, label = ifelse(p < 0.001, "p<0.001", paste0("p=", signif(p, 2)))), vjust = 1.6, size = 2.6) +
  facet_grid(null ~ subset, scales = "free_x", labeller = labeller(null = label_wrap_gen(14))) + scale_x_continuous(breaks = 2:8) +
  labs(x = "k", y = "Cluster index (within / total SS)", title = "D  Observed fit (dots) vs structureless Gaussian continuum (grey, median of 1,000)") +
  theme_pubr(border = TRUE, base_size = 9)
fig <- (pH / pS + plot_layout(heights = c(20, 1))) | ((pCDF / pPAC / pN) + plot_layout(heights = c(1, 1, 1)))
ggsave(file.path(res_dir, "Supplementary_Figure_cluster_validity.png"), fig, width = 14, height = 10, dpi = 200)
ggsave(file.path(res_dir, "Supplementary_Figure_cluster_validity.pdf"), fig, width = 14, height = 10)

write.csv(per_series %>% select(series, subject_id, side, age_g, group, own_group_consensus, nearest_other_group, nearest_other_consensus, margin, status),
          file.path(res_dir, "consensus_per_series.csv"), row.names = FALSE)
write.csv(per_group, file.path(res_dir, "consensus_per_group.csv"), row.names = FALSE)
write.csv(pac_tab, file.path(res_dir, "consensus_PAC_by_k.csv"), row.names = FALSE)
write.csv(nt, file.path(res_dir, "null_test_cluster_index.csv"), row.names = FALSE)
write.csv(sens, file.path(res_dir, "consensus_bandwidth_sensitivity.csv"), row.names = FALSE)
write.csv(overall, file.path(res_dir, "consensus_overall.csv"), row.names = FALSE)
cat("\nOverall:\n"); print(overall); cat("\nPer group:\n"); print(per_group, width = Inf)
cat("\nSeries status:\n"); print(table(per_series$status)); cat("\nPAC by k:\n"); print(pac_tab)
cat("\nNull test:\n"); print(nt, width = Inf); cat("\nBandwidth sensitivity:\n"); print(sens)
