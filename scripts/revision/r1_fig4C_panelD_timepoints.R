# r1_fig4C_panelD_timepoints.R ---------------------------------------------------
# Reviewer 1, Figure 4C: "how much variation between individuals / body sites of
# series classified in the six groups?"
#
# New panel D. The old panel D pooled all six timepoints into one box per group.
# Here every comparison is done AT THE SAME TIMEPOINT and on the SAME BODY SITE
# (dorsal-dorsal or ventral-ventral), between DIFFERENT subjects, and the result
# is shown per timepoint, with 0h-Pre (baseline) shown on its own.
#
# Question answered: are two subjects in the same trajectory group more similar
# to each other (Bray-Curtis) than to subjects in other groups, and does this
# depend on the timepoint?
# NOTE: groups were defined from the TRAJECTORY of community stability, not from
# composition, so similarity at baseline is not expected by construction. A group
# that is NOT tighter at 0h-Pre means the group reflects dynamics, not pre-existing
# community types. That is a result, not a failure.
#
# Outputs (in reviewer1_fig4C_results/):
#   Supplementary_Figure_panelD_timepoints.png/pdf  (A: per timepoint, B: 0h-Pre only)
#   panelD_within_vs_between_by_timepoint.csv       medians, Wilcoxon p, n pairs
#   panelD_permanova_variance_partition.csv         R2 for subject / body site / group / timepoint
#   panelD_permanova_by_timepoint.csv               R2 of group (+ body site) at each timepoint
# Run from the project root (open the .Rproj); needs r1_fig4C_common.R and vegan.
# ------------------------------------------------------------------------------
source(here::here("scripts", "revision", "r1_fig4C_common.R"))
suppressPackageStartupMessages(library(vegan))

P <- as.matrix(tax_woblank)
P <- P[, meta$library_id]
tp_order <- names(time_labels)
mm <- meta %>% mutate(timepoints = factor(as.character(timepoints), levels = tp_order))

bc <- as.matrix(vegdist(t(P), method = "bray"))
ix <- which(upper.tri(bc), arr.ind = TRUE)
mi <- mm %>% select(library_id, subject_id, side, group, timepoints)
dd <- tibble(l1 = colnames(bc)[ix[, 1]], l2 = colnames(bc)[ix[, 2]], d = bc[ix]) %>%
  left_join(mi %>% rename_with(~ paste0(.x, "_1")), by = c("l1" = "library_id_1")) %>%
  left_join(mi %>% rename_with(~ paste0(.x, "_2")), by = c("l2" = "library_id_2")) %>%
  filter(timepoints_1 == timepoints_2, side_1 == side_2, subject_id_1 != subject_id_2)

# one row per (focal group, pair): within = both in the group; between = one in the group, one not
dD <- bind_rows(
  dd %>% filter(group_1 == group_2) %>% transmute(group = group_1, timepoints = timepoints_1, type = "Within group", d),
  dd %>% filter(group_1 != group_2) %>% transmute(group = group_1, timepoints = timepoints_1, type = "Between groups", d),
  dd %>% filter(group_1 != group_2) %>% transmute(group = group_2, timepoints = timepoints_2, type = "Between groups", d)) %>%
  mutate(type = factor(type, levels = c("Within group", "Between groups")),
         group = factor(as.character(group), levels = levels(meta$group)))

# ---- table: medians and Wilcoxon per group x timepoint ---------------------------------
tab <- dD %>% group_by(group, timepoints) %>%
  summarise(n_within = sum(type == "Within group"), n_between = sum(type == "Between groups"),
            median_within = median(d[type == "Within group"]), median_between = median(d[type == "Between groups"]),
            diff_median = median_between - median_within,
            p_wilcoxon = tryCatch(wilcox.test(d[type == "Within group"], d[type == "Between groups"])$p.value, error = function(e) NA_real_),
            .groups = "drop") %>%
  mutate(p_BH = p.adjust(p_wilcoxon, method = "BH"), timepoint_label = time_labels[as.character(timepoints)])
write.csv(tab, file.path(res_dir, "panelD_within_vs_between_by_timepoint.csv"), row.names = FALSE)
cat("\n0h-Pre (baseline):\n"); print(tab %>% filter(timepoints == "T0-Pre") %>% select(group, median_within, median_between, p_wilcoxon))

# ---- figure ------------------------------------------------------------------------------
base_theme <- theme_pubr(legend = "top", x.text.angle = 90, border = TRUE, base_size = 10) +
  theme(strip.text = element_text(size = 11, face = "bold"))
cols_t <- c("Within group" = "#0072B2", "Between groups" = "grey70")

pD1 <- ggplot(dD, aes(timepoints, d, fill = type)) +
  geom_boxplot(outlier.size = 0.4, linewidth = 0.3, position = position_dodge(0.8)) +
  facet_grid(~group) + scale_fill_manual(values = cols_t, name = NULL) +
  scale_x_discrete(labels = time_labels) + coord_cartesian(ylim = c(0, 1)) +
  labs(x = NULL, y = "Bray-Curtis dissimilarity", title = "A  Within vs between groups at each timepoint") + base_theme

d0 <- dD %>% filter(timepoints == "T0-Pre")
pD2 <- ggplot(d0, aes(group, d, fill = type)) +
  geom_boxplot(outlier.size = 0.4, linewidth = 0.3, position = position_dodge(0.8)) +
  scale_fill_manual(values = cols_t, name = NULL) + coord_cartesian(ylim = c(0, 1)) +
  labs(x = NULL, y = "Bray-Curtis dissimilarity", title = "B  Baseline (0h-Pre) only") + base_theme + theme(axis.text.x = element_text(angle = 0))

figD <- pD1 / pD2 + plot_layout(heights = c(1.2, 1))
ggsave(file.path(res_dir, "Supplementary_Figure_panelD_timepoints.png"), figD, width = 11, height = 8, dpi = 300, bg = "white")
ggsave(file.path(res_dir, "Supplementary_Figure_panelD_timepoints.pdf"), figD, width = 11, height = 8, bg = "white")

# ---- PERMANOVA variance partitioning ------------------------------------------------------
tidy_ad <- function(a, model) {
  as.data.frame(a) %>% rownames_to_column("term") %>% filter(!term %in% c("Residual", "Total")) %>%
    transmute(model, term, Df, R2, F, p_value = `Pr(>F)`)
}
md <- mm %>% mutate(subject_id = factor(subject_id), side = factor(side), group = factor(as.character(group)))
Dall <- as.dist(bc[md$library_id, md$library_id])
set.seed(1)
a_all <- adonis2(Dall ~ subject_id + side + group + timepoints, data = md, by = "margin", permutations = 499)
res <- tidy_ad(a_all, "all 432 libraries (marginal R2)")
# Group is a property of the series (subject x site), so it overlaps with subject. Without subject in the model:
res <- bind_rows(res, tidy_ad(adonis2(Dall ~ side + group + timepoints, data = md, by = "margin", permutations = 499),
                              "all 432 libraries, subject NOT in model (marginal R2)"))
for (tp in tp_order) {
  s <- md %>% filter(timepoints == tp)
  Dt <- as.dist(bc[s$library_id, s$library_id])
  res <- bind_rows(res, tidy_ad(adonis2(Dt ~ side + group, data = s, by = "margin", permutations = 499),
                                paste0(time_labels[tp], " only (marginal R2)")))
}
write.csv(res, file.path(res_dir, "panelD_permanova_variance_partition.csv"), row.names = FALSE)
cat("\nPERMANOVA, all libraries:\n"); print(res %>% filter(grepl("^all", model)))
cat("\nGroup R2 by timepoint:\n"); print(res %>% filter(term == "group") %>% select(model, R2, p_value))
res %>% filter(term %in% c("group", "side")) %>% write.csv(file.path(res_dir, "panelD_permanova_by_timepoint.csv"), row.names = FALSE)
cat("\nNote: libraries from the same subject/series are not independent; p-values are descriptive, R2 is the quantity to report.\n")
