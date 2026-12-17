# r1_fig4C_consensus_heatmap.R -------------------------------------------------
# Reviewer 1, Figure 4: consensus-clustering heatmap (k = 6) with the six groups named on
# BOTH axes. Rebuilds the co-clustering matrix from the 500 saved tsclust subsamples
# (subsample_assignments_k6_tsclust.rds, written by r1_fig4C_group_separation.R), so the slow
# null tests in r1_fig4C_cluster_validity.R are not re-run. Reads results only; writes two new files:
#   Supplementary_Figure_consensus_heatmap.png / .pdf  (in the reviewer1_fig4C_results folder)
# Run from the project root; needs r1_fig4C_common.R.
# ------------------------------------------------------------------------------
source(here::here("scripts", "revision", "r1_fig4C_common.R"))

lab <- meta %>% distinct(series, subject_id, side, age_g, group)
X <- as.matrix(data_wide); lab <- lab[match(rownames(X), lab$series), ]
grp <- lab$group; n <- nrow(X)

# ---- co-clustering frequency over the saved subsamples ----------------------------------
A <- readRDS(file.path(res_dir, "subsample_assignments_k6_tsclust.rds")); A <- A[rownames(X), , drop = FALSE]
tog <- both <- matrix(0, n, n)
for (b in seq_len(ncol(A))) {
  ok <- which(!is.na(A[, b]))
  both[ok, ok] <- both[ok, ok] + 1
  tog[ok, ok]  <- tog[ok, ok] + outer(A[ok, b], A[ok, b], "==")
}
M <- tog / both; diag(M) <- 1; dimnames(M) <- list(rownames(X), rownames(X))

# ---- order: by group, then by how strongly a series holds to its own group ----------------------
own <- sapply(seq_len(n), function(i) mean(M[i, which(grp == grp[i] & seq_len(n) != i)]))
ord_df <- tibble(series = rownames(X), group = grp, own = own) %>% arrange(group, desc(own))
ord <- ord_df$series
cnt <- as.integer(table(factor(ord_df$group, levels = group_levels)))
bounds <- cumsum(cnt); mids <- bounds - cnt / 2 + 0.5          # group edges and centres (in series positions)
brk <- ord[round(mids)]                                         # one axis break per group, at its centre
lbl <- paste0(group_levels, "\n(n = ", cnt, ")")

hm <- as.data.frame(M[ord, ord]) %>% rownames_to_column("a") %>%
  pivot_longer(-a, names_to = "b", values_to = "consensus") %>%
  mutate(a = factor(a, levels = ord), b = factor(b, levels = rev(ord)))

p <- ggplot(hm, aes(a, b, fill = consensus)) + geom_tile() +
  geom_vline(xintercept = bounds[-length(bounds)] + 0.5, colour = "white", linewidth = 0.5) +
  geom_hline(yintercept = n - bounds[-length(bounds)] + 0.5, colour = "white", linewidth = 0.5) +
  scale_fill_viridis_c(name = "Co-clustering\nfrequency", limits = c(0, 1)) +
  scale_x_discrete(breaks = brk, labels = lbl, expand = c(0, 0)) +
  scale_y_discrete(breaks = brk, labels = lbl, expand = c(0, 0)) +
  coord_fixed() +
  labs(x = NULL, y = NULL, title = "Consensus clustering (k = 6): how often two series are grouped together",
       subtitle = sprintf("%d random 80%% subsamples; tsclust, GAK distance, median centroid", ncol(A))) +
  theme_pubr(legend = "right", border = TRUE, base_size = 10)

ggsave(file.path(res_dir, "Supplementary_Figure_consensus_heatmap.png"), p, width = 7.5, height = 6.5, dpi = 300)
ggsave(file.path(res_dir, "Supplementary_Figure_consensus_heatmap.pdf"), p, width = 7.5, height = 6.5)
cat("Saved Supplementary_Figure_consensus_heatmap to", res_dir, "\n")
