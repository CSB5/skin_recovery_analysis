# r1_fig4C_stability_variation.R ----------------------------------------------------
# Reviewer 1, Figure 4C: "How much variation is seen between individuals / body sites
# of series classified in these 6 types?"  -- answered on the STABILITY values
# (Yue-Clayton theta against the previous timepoint) that define the groups.
#
#   (2) spread of theta across site series, per group and timepoint
#   (3) dorsal vs ventral of the SAME person compared with different people
#   (4) share of theta variation due to subject, body site and group
#
# Outputs (reviewer1_fig4C_results/):
#   stability_spread_by_group_timepoint.csv
#   stability_dorsal_vs_ventral.csv, Supplementary_Figure_stability_body_site.png/pdf
#   stability_variance_components.csv
# Run from the project root (open the .Rproj); needs r1_fig4C_common.R (and lme4).
# ------------------------------------------------------------------------------------
source(here::here("scripts", "revision", "r1_fig4C_common.R"))

X <- as.matrix(data_wide)                               # 72 site series x 5 timepoints (theta vs previous timepoint)
lab <- meta %>% distinct(series, subject_id, side, group)
lab <- lab[match(rownames(X), lab$series), ]
tj <- as.data.frame(X) %>% rownames_to_column("series") %>%
  pivot_longer(-series, names_to = "timepoints", values_to = "theta") %>%
  left_join(lab, by = "series") %>%
  mutate(timepoints = factor(timepoints, levels = colnames(X)), tp_label = time_labels[as.character(timepoints)])

# ---- (2) spread across series, per group x timepoint --------------------------------------
spread <- tj %>% group_by(group, timepoints, tp_label) %>%
  summarise(n_series = n(), median = median(theta), Q1 = quantile(theta, .25), Q3 = quantile(theta, .75), IQR = Q3 - Q1,
            min = min(theta), max = max(theta), SD = sd(theta), CV_pct = 100 * SD / mean(theta), .groups = "drop")
write.csv(spread, file.path(res_dir, "stability_spread_by_group_timepoint.csv"), row.names = FALSE)
cat("\nSpread of theta across series (median / IQR), per group:\n")
print(spread %>% group_by(group) %>% summarise(n_series = max(n_series), median_of_medians = median(median), median_IQR = median(IQR),
                                              median_SD = median(SD)))

# ---- (3) same person, other body site vs different people --------------------------------------
w <- tj %>% select(subject_id, side, timepoints, tp_label, theta, group, series) %>%
  pivot_wider(id_cols = c(subject_id, timepoints, tp_label), names_from = side, values_from = c(theta, group))
same_person <- w %>% filter(!is.na(theta_Dorsal), !is.na(theta_Ventral)) %>%
  transmute(timepoints, tp_label, comparison = "Same person, dorsal vs ventral", diff = abs(theta_Dorsal - theta_Ventral))
n_both <- n_distinct(w$subject_id[!is.na(w$theta_Dorsal) & !is.na(w$theta_Ventral)])

pairs_other <- function(df, same_group) {   # different people, same body site, same timepoint
  df %>% inner_join(df, by = c("timepoints", "tp_label", "side"), suffix = c("_1", "_2"), relationship = "many-to-many") %>%
    filter(subject_id_1 < subject_id_2, if (same_group) group_1 == group_2 else TRUE) %>%
    transmute(timepoints, tp_label, diff = abs(theta_1 - theta_2))
}
d_other_any <- pairs_other(tj, FALSE) %>% mutate(comparison = "Different people, any group")
d_other_grp <- pairs_other(tj, TRUE)  %>% mutate(comparison = "Different people, same group")
dB <- bind_rows(same_person, d_other_grp, d_other_any) %>%
  mutate(comparison = factor(comparison, levels = c("Same person, dorsal vs ventral", "Different people, same group", "Different people, any group")))
sumB <- dB %>% group_by(comparison, timepoints, tp_label) %>%
  summarise(n_pairs = n(), median_abs_diff = median(diff), IQR_abs_diff = IQR(diff), .groups = "drop")
write.csv(sumB, file.path(res_dir, "stability_dorsal_vs_ventral.csv"), row.names = FALSE)
overall <- dB %>% group_by(comparison) %>% summarise(n_pairs = n(), median_abs_diff = median(diff), IQR = IQR(diff))
cat("\nSubjects with both body sites:", n_both, "\n"); print(overall)
p_sp_any <- wilcox.test(dB$diff[dB$comparison == levels(dB$comparison)[1]], dB$diff[dB$comparison == levels(dB$comparison)[3]])$p.value
cat("Wilcoxon same person vs different people (any group):", signif(p_sp_any, 3), "\n")

# Pairwise Wilcoxon tests per timepoint, BH-adjusted over all 15 tests.
# Caution: pairs share series (one person appears in many pairs), so pairs are not independent and the p-values are descriptive.
lv <- levels(dB$comparison)
cmp <- list(c(1, 2), c(1, 3), c(2, 3))
tests <- map_dfr(intersect(time_labels, unique(dB$tp_label)), function(tl) {
  d <- dB %>% filter(tp_label == tl)
  map_dfr(cmp, function(k) tibble(tp_label = tl, group1 = lv[k[1]], group2 = lv[k[2]],
    p = wilcox.test(d$diff[d$comparison == lv[k[1]]], d$diff[d$comparison == lv[k[2]]])$p.value))
}) %>% mutate(p_BH = p.adjust(p, "BH"),
              p.signif = cut(p_BH, c(-Inf, 0.001, 0.01, 0.05, Inf), labels = c("***", "**", "*", "ns")),
              y.position = rep(c(0.99, 1.09, 1.19), times = n() / 3))
write.csv(tests, file.path(res_dir, "stability_dorsal_vs_ventral_tests.csv"), row.names = FALSE)
cat("\nPairwise Wilcoxon (BH):\n"); print(tests %>% select(tp_label, group1, group2, p, p_BH, p.signif), n = 20)

base_theme <- theme_pubr(legend = "top", x.text.angle = 90, border = TRUE, base_size = 10) +
  theme(strip.text = element_text(size = 11, face = "bold"))
dB <- dB %>% mutate(tp_label = factor(tp_label, levels = time_labels))
tests <- tests %>% mutate(tp_label = factor(tp_label, levels = time_labels))
fig <- ggplot(dB, aes(comparison, diff, fill = comparison)) +
  geom_boxplot(outlier.size = 0.4, linewidth = 0.3) + facet_grid(~tp_label) +
  stat_summary(fun = median, geom = "text", aes(label = sprintf("%.2f", after_stat(y))), vjust = -0.6, size = 3, fontface = "bold") +
  scale_fill_manual(values = c("#D55E00", "#0072B2", "grey70"), name = NULL) +
  scale_x_discrete(labels = NULL) + scale_y_continuous(breaks = seq(0, 1, 0.25)) + 
  coord_cartesian(ylim = c(0, 1.02)) +
  labs(x = NULL, y = "Absolute difference in stability",
       title = "Difference in stability between two site series at the same timepoint") +
  base_theme + theme(axis.ticks.x = element_blank(), legend.direction = "horizontal")
fig
ggsave(file.path(res_dir, "Supplementary_Figure_stability_body_site.png"), fig, width = 9, height = 4.8, dpi = 300, bg = "white")
ggsave(file.path(res_dir, "Supplementary_Figure_stability_body_site.pdf"), fig, width = 9, height = 4.8, bg = "white")

# ---- spread of theta per group (every point = one site series) ----------------------------------
tj_plot <- tj %>% mutate(tp_label = factor(tp_label, levels = time_labels), group = factor(as.character(group), levels = levels(meta$group)))
p_spread <- ggplot(tj_plot, aes(tp_label, theta)) +
  geom_boxplot(outlier.shape = NA, fill = "grey92", linewidth = 0.3) +
  geom_jitter(aes(colour = side), width = 0.18, size = 1.1, alpha = 0.8) +
  geom_text(data = tj_plot %>% group_by(group, tp_label) %>% summarise(m = median(theta), .groups = "drop"),
            aes(y = 1.07, label = sprintf("%.2f", m)), size = 2.9, fontface = "bold") +   # medians printed above the boxes
  facet_grid(~group) + scale_colour_manual(values = c(Dorsal = "#D55E00", Ventral = "#0072B2"), name = "Body site") +
  scale_x_discrete(drop = TRUE) + scale_y_continuous(breaks = seq(0, 1, 0.25)) + coord_cartesian(ylim = c(0, 1.1)) +
  labs(x = NULL, y = "Stability (theta vs previous timepoint)",
       title = "Spread of stability across site series in each type (each point = one series; numbers = median)") +
  theme_pubr(legend = "top", x.text.angle = 90, border = TRUE, base_size = 10) + theme(strip.text = element_text(size = 11, face = "bold"))
ggsave(file.path(res_dir, "Supplementary_Figure_theta_spread.png"), p_spread, width = 11, height = 4.8, dpi = 300, bg = "white")
ggsave(file.path(res_dir, "Supplementary_Figure_theta_spread.pdf"), p_spread, width = 11, height = 4.8, bg = "white")

# ---- (4) variance components of theta ------------------------------------------------------------
tj2 <- tj %>% mutate(subject_id = factor(subject_id), side = factor(side), group = factor(as.character(group)))
r2 <- function(f, d) summary(lm(f, d))$r.squared
vc <- tibble(
  term = c("Timepoint alone", "Body site (+ timepoint)", "Subject (+ timepoint)", "Trajectory group (+ timepoint)", "Subject + body site (+ timepoint)"),
  R2 = c(r2(theta ~ timepoints, tj2), r2(theta ~ timepoints + side, tj2), r2(theta ~ timepoints + subject_id, tj2),
         r2(theta ~ timepoints + group, tj2), r2(theta ~ timepoints + subject_id + side, tj2)))
vc <- vc %>% mutate(R2_added_over_timepoint = R2 - R2[1])
if (requireNamespace("lme4", quietly = TRUE)) {
  m <- lme4::lmer(theta ~ timepoints + side + (1 | subject_id), data = tj2)
  v <- as.data.frame(lme4::VarCorr(m))
  icc <- v$vcov[v$grp == "subject_id"] / sum(v$vcov)
  vc <- bind_rows(vc, tibble(term = "ICC: share of theta variance between subjects (after timepoint, body site)", R2 = icc, R2_added_over_timepoint = NA))
}
write.csv(vc, file.path(res_dir, "stability_variance_components.csv"), row.names = FALSE)
cat("\nVariance components of theta:\n"); print(vc)
cat("\nNote: group is derived from theta, so its R2 is descriptive of how much of the stability variation the six types summarise, not a test.\n")
