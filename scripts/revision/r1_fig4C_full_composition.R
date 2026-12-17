# r1_fig4C_full_composition.R ---------------------------------------------------
# Reviewer 1, Figure 4C: (1) show the complete composition, not only the marker
# species; (2) state that 4C is a group mean and show how much individual series
# vary around it.
#
# Panels   A  group means, ALL species (4C species keep their 4C colours; other
#             species with group-timepoint mean >= 1% get their own colour; rest "Other")
#          B  every library (72 site series x 6 timepoints), ordered by group
#          C  % of mapped microbial reads covered by the 4C species, per library
#          D  Bray-Curtis dissimilarity within vs between groups (same timepoint,
#             different subjects)
# Tables   Supplementary_Table_Y_coverage_and_variation.csv
#          Supplementary_Data_full_species_by_library.csv   (complete data, all species)
# Run from the project root (open the .Rproj); needs r1_fig4C_common.R.
# ------------------------------------------------------------------------------
source(here::here("scripts", "revision", "r1_fig4C_common.R"))
min_mean_show <- 1   # species with a group-timepoint mean >= 1% get their own colour

# Abundance of ALL species (% of mapped microbial reads, after kitome filtering and
# renormalisation; blanks excluded). Not restricted to the >0.1% taxa used for AUC.
P <- as.matrix(tax_woblank)
P <- P[, meta$library_id]
cat("Column sums of the abundance table (should be ~100):\n"); print(summary(colSums(P)))

long <- as.data.frame(P) %>% rownames_to_column("Species") %>%
  pivot_longer(-Species, names_to = "library_id", values_to = "abundance") %>%
  left_join(meta, by = "library_id")

grp_mean <- long %>% group_by(group, timepoints, Species) %>%
  summarise(mean_abundance = mean(abundance), .groups = "drop")

# ---- Colours: 4C species keep the colour they have in Figure 4C ----------------
other_show <- setdiff(grp_mean %>% filter(mean_abundance >= min_mean_show) %>% pull(Species) %>% unique(), org_levels)
cols4c <- setNames(color_palette[seq_along(org_levels)], org_levels)
spare <- setdiff(color.list.more, color_palette[seq_along(org_levels)])
cols_other <- setNames(rep_len(spare, length(other_show)), other_show)
show_sp <- c(org_levels, sort(other_show))
cols <- c(cols4c, cols_other, Other = "grey88")

collapse_other <- function(df, vars) {
  df %>% mutate(Species = ifelse(Species %in% show_sp, Species, "Other")) %>%
    group_by(across(all_of(c(vars, "Species")))) %>%
    summarise(across(any_of(c("abundance", "mean_abundance")), sum), .groups = "drop") %>%
    mutate(Species = factor(Species, levels = c(rev(show_sp), "Other")))
}
abbr_long <- function(x) vapply(strsplit(x, "_"), function(y) if (length(y) >= 2) paste0(substr(y[1], 1, 1), ". ", paste(y[-1], collapse = " ")) else y[1], character(1))
# Short legend names: genus initial + epithet, with epithets longer than 12 characters cut to 11 + "."; strain codes kept
abbr_short <- function(x, maxlen = 12) vapply(strsplit(x, "_"), function(y) {
  if (length(y) < 2) return(y[1])
  ep <- y[2]; if (nchar(ep) > maxlen) ep <- paste0(substr(ep, 1, maxlen - 1), ".")
  paste0(substr(y[1], 1, 1), ". ", paste(c(ep, y[-(1:2)]), collapse = " "))
}, character(1))
short_map <- setNames(abbr_short(show_sp), show_sp)
dups <- duplicated(short_map) | duplicated(short_map, fromLast = TRUE)           # never let two species share a label
short_map[dups] <- abbr_long(names(short_map)[dups])
abbr <- function(x) unname(ifelse(x %in% names(short_map), short_map[x], x))
write.csv(tibble(species = show_sp, legend_label = unname(short_map[show_sp])), file.path(res_dir, "legend_short_names.csv"), row.names = FALSE)
base_theme <- theme_pubr(legend = "right", x.text.angle = 90, border = TRUE, base_size = 9) +
  theme(strip.text = element_text(size = 12))   # facet titles

out <- here::here("scripts", "revision", "reviewer1_fig4C_results")

# ---- A: group means, all species ------------------------------------------------
dA <- collapse_other(grp_mean, c("group", "timepoints"))

pA <- ggplot(dA, aes(timepoints, mean_abundance, fill = Species)) +
  geom_col(width = 0.9) + facet_grid(~group) +
  scale_fill_manual(values = cols, labels = function(x) ifelse(x == "Other", "Other", abbr(x)), name = NULL) +
  scale_x_discrete(labels = time_labels) +
  labs(x = NULL, y = "Mean abundance (% of mapped reads)") +
  base_theme + guides(fill = guide_legend(ncol = 10, byrow = TRUE)) +
  theme(legend.position = "bottom", legend.key.size = unit(3, "mm"), 
        legend.text = element_text(size = 6, face = "italic"),
        strip.text = element_text(size = 11, face = "bold")  )

# ---- B: every library -------------------------------------------------------------
lib_tbl <- meta %>% arrange(group, subject_id, side, timepoints) %>% group_by(group) %>% mutate(idx = row_number()) %>% ungroup() %>%
  mutate(series_short = paste0(subject_id, ifelse(side == "Dorsal", " D", " V")))
lib_order <- lib_tbl$library_id
dB <- collapse_other(long, c("library_id", "group")) %>% mutate(library_id = factor(library_id, levels = lib_order))
series_mid <- lib_tbl %>% group_by(series) %>% arrange(timepoints) %>% slice(3) %>% ungroup()       # label under the middle of each series
series_sep <- lib_tbl %>% filter(timepoints == "T0-Pre", idx > 1) %>% transmute(group, xint = idx - 0.5)  # boundary between series
pB <- ggplot(dB, aes(library_id, abundance, fill = Species)) +
  geom_col(width = 1) +
  geom_vline(data = series_sep, aes(xintercept = xint), colour = "white", linewidth = 0.5) +
  facet_wrap(~group, ncol = 2, scales = "free_x") +   # 3 rows x 2 columns
  scale_fill_manual(values = cols, guide = "none") +
  scale_x_discrete(breaks = series_mid$library_id, labels = series_mid$series_short) +
  labs(x = "Site series (subject; D = dorsal, V = ventral), each six bars from 0h-Pre to 72h", y = "Abundance (% of mapped reads)", title = "B  Every library") +
  base_theme + 
  theme(axis.text.x = element_text(size = 5, angle = 90, hjust = 1, vjust = 0.5), panel.spacing = unit(1, "mm"),
                     axis.title.x = element_text(size = 8))

# ---- C: share of reads covered by the 4C species -----------------------------------
cov <- long %>%
  left_join(sp4c %>% mutate(in4c = TRUE), by = c("Species" = "Taxon", "group" = "group")) %>%
  group_by(library_id, group, timepoints) %>%
  summarise(pct_covered = sum(abundance[!is.na(in4c)]), pct_total = sum(abundance), .groups = "drop")
pC <- ggplot(cov, aes(timepoints, pct_covered)) +
  geom_boxplot(outlier.size = 0.6, fill = "grey90") + geom_jitter(width = 0.15, size = 0.4, alpha = 0.5) +
  facet_grid(~group) + coord_cartesian(ylim = c(0, 100)) + scale_x_discrete(labels = time_labels) +
  labs(x = "Timepoints", y = "% of mapped reads") +
  base_theme

#title = ""
# ---- D: within- vs between-group Bray-Curtis ----------------------------------------
bc <- as.matrix(vegdist(t(P), method = "bray"))
ix <- which(upper.tri(bc), arr.ind = TRUE)
mm <- meta %>% select(library_id, subject_id, group, timepoints)
dd <- tibble(l1 = colnames(bc)[ix[, 1]], l2 = colnames(bc)[ix[, 2]], d = bc[ix]) %>%
  left_join(mm %>% rename_with(~ paste0(.x, "_1")), by = c("l1" = "library_id_1")) %>%
  left_join(mm %>% rename_with(~ paste0(.x, "_2")), by = c("l2" = "library_id_2")) %>%
  filter(timepoints_1 == timepoints_2, subject_id_1 != subject_id_2)   # same timepoint; drop a subject's own two sites
dD <- bind_rows(
  dd %>% filter(group_1 == group_2) %>% transmute(group = group_1, timepoints = timepoints_1, type = "Within group", d),
  dd %>% filter(group_1 != group_2) %>% transmute(group = group_1, timepoints = timepoints_1, type = "Between groups", d),
  dd %>% filter(group_1 != group_2) %>% transmute(group = group_2, timepoints = timepoints_2, type = "Between groups", d)) %>%
  mutate(type = factor(type, levels = c("Within group", "Between groups")))
pD <- ggplot(dD, aes(group, d, fill = type)) +
  geom_boxplot(outlier.size = 0.4, position = position_dodge(0.8)) +
  scale_fill_manual(values = c("Within group" = "#0072B2", "Between groups" = "grey70"), name = NULL) +
  labs(x = NULL, y = "Bray-Curtis dissimilarity", title = "D  Variation within vs between groups (same timepoint, different subjects)") +
  base_theme + theme(legend.position = "top")

fig <- pA / pB / pC / pD + plot_layout(heights = c(4.6, 8, 2.4, 2.4))
ggsave(file.path(res_dir, "Supplementary_Figure_full_composition.pdf"), fig, width = 11, height = 21)
ggsave(file.path(res_dir, "Supplementary_Figure_full_composition.png"), fig, width = 11, height = 21, dpi = 200)

out <- here::here("scripts", "revision", "reviewer1_fig4C_results")
ggplot2::ggsave(file.path(out, "panel_A_group_means.png"),       pA, width = 13.7, height = 6.5, dpi = 300)
ggplot2::ggsave(file.path(out, "panel_B_every_library.png"),     pB, width = 13.7, height = 8,   dpi = 300)
ggplot2::ggsave(file.path(out, "panel_B_every_library.pdf"),     pB, width = 13.7, height = 8)
ggplot2::ggsave(file.path(out, "panel_C_coverage.png"),          pC, width = 13.7, height = 3.5, dpi = 300)
ggplot2::ggsave(file.path(out, "panel_D_within_vs_between.png"), pD, width = 13.7, height = 3.5, dpi = 300)

# Stand-alone version of panel B (own labels, so it can be used as an independent figure).
# pB itself is unchanged and is still used in the combined figure.
tp_short <- c("T0-Pre" = "Pre", "T0-Post" = "Post", "T1" = "6h", "T2" = "24h", "T3" = "48h", "T4" = "72h")
tp_lab <- lib_tbl %>% transmute(library_id = factor(library_id, levels = lib_order), group, tp = tp_short[as.character(timepoints)])
group_n <- lib_tbl %>% distinct(series, group) %>% count(group) %>% mutate(lbl = paste0(group, " (n = ", n, " site series)"))
pB_solo <- pB +
  facet_wrap(~group, ncol = 2, scales = "free_x", labeller = as_labeller(setNames(group_n$lbl, as.character(group_n$group)))) +  # n per group in the title
  geom_text(data = tp_lab, aes(x = library_id, y = -1.5, label = tp), inherit.aes = FALSE, angle = 90, hjust = 1, size = 1.7) +  # timepoint under every bar
  coord_cartesian(ylim = c(-16, 100)) +
  scale_y_continuous(breaks = seq(0, 100, 25)) +
  labs(title = "Species composition of every library",
       x = "Site series (subject; D = dorsal, V = ventral). Within each series the six bars are 0h-Pre, 0h-Post, 6h, 24h, 48h and 72h") +
  theme(axis.text.x = element_text(size = 6.5, angle = 90, hjust = 1, vjust = 0.5),
        strip.text = element_text(size = 11, face = "bold"))

# Species colour legend on its own (shared by panels A and B), to place next to a panel in PowerPoint
legend_species <- cowplot::get_legend(pA)
ggplot2::ggsave(file.path(out, "legend_species.png"), cowplot::ggdraw(legend_species), width = 13.7, height = 2.0, dpi = 300, bg = "white")
ggplot2::ggsave(file.path(out, "legend_species.pdf"), cowplot::ggdraw(legend_species), width = 13.7, height = 2.0)

# Cleaner species legend: ordered by overall mean abundance (most abundant first, "Other" last),
# filled down the columns, larger keys and text, 6 columns -> readable when pasted into PowerPoint.
sp_order <- c(dA %>% mutate(Species = as.character(Species)) %>% filter(Species != "Other") %>% group_by(Species) %>% summarise(m = mean(mean_abundance)) %>% arrange(desc(m)) %>% pull(Species), "Other")
p_leg <- ggplot(dA %>% mutate(Species = factor(Species, levels = sp_order)), aes(timepoints, mean_abundance, fill = Species)) +
  geom_col() +
  scale_fill_manual(values = cols, labels = function(x) ifelse(x == "Other", "Other", abbr(x)), name = "Species (ordered by mean abundance)", drop = FALSE) +
  guides(fill = guide_legend(ncol = 6, byrow = FALSE, title.position = "top")) +
  theme(legend.position = "bottom", legend.key.size = unit(4, "mm"), legend.key = element_rect(colour = "white", linewidth = 0.4),
        legend.text = element_text(size = 8, face = "italic"), legend.title = element_text(size = 9, face = "bold"),
        legend.spacing.x = unit(2, "mm"), legend.background = element_blank())
legend_clean <- cowplot::get_legend(p_leg)
ggplot2::ggsave(file.path(out, "legend_species_clean.png"), cowplot::ggdraw(legend_clean), width = 10, height = 3.3, dpi = 300, bg = "white")
ggplot2::ggsave(file.path(out, "legend_species_clean.pdf"), cowplot::ggdraw(legend_clean), width = 10, height = 3.3, bg = "white")

# Same legend in 3 columns (21 rows), e.g. to sit beside a panel
legend_3col <- cowplot::get_legend(p_leg + guides(fill = guide_legend(ncol = 3, byrow = FALSE, title.position = "top")))
ggplot2::ggsave(file.path(out, "legend_species_3col.png"), cowplot::ggdraw(legend_3col), width = 5.6, height = 5.2, dpi = 300, bg = "white")
ggplot2::ggsave(file.path(out, "legend_species_3col.pdf"), cowplot::ggdraw(legend_3col), width = 5.6, height = 5.2, bg = "white")

# Panel B with the 3-column legend to its LEFT (legend canvas is as tall as the panel so they line up)
ggplot2::ggsave(file.path(out, "legend_species_3col_left.png"), cowplot::ggdraw(legend_3col), width = 4.6, height = 8, dpi = 300, bg = "white")
ggplot2::ggsave(file.path(out, "legend_species_3col_left.pdf"), cowplot::ggdraw(legend_3col), width = 4.6, height = 8, bg = "white")
pB_legend_left <- cowplot::plot_grid(cowplot::ggdraw(legend_3col), pB_solo, nrow = 1, rel_widths = c(4.6, 13.7))
ggplot2::ggsave(file.path(out, "panel_B_legend_left.png"), pB_legend_left, width = 18.3, height = 8, dpi = 300, bg = "white")
ggplot2::ggsave(file.path(out, "panel_B_legend_left.pdf"), pB_legend_left, width = 18.3, height = 8, bg = "white")

# 2-column legend (31 rows) to the left of panel B
legend_2col <- cowplot::get_legend(p_leg + guides(fill = guide_legend(ncol = 2, byrow = FALSE, title.position = "top")))
ggplot2::ggsave(file.path(out, "legend_species_2col_left.png"), cowplot::ggdraw(legend_2col), width = 3.4, height = 8, dpi = 300, bg = "white")
ggplot2::ggsave(file.path(out, "legend_species_2col_left.pdf"), cowplot::ggdraw(legend_2col), width = 3.4, height = 8, bg = "white")
pB_legend_left2 <- cowplot::plot_grid(cowplot::ggdraw(legend_2col), pB_solo, nrow = 1, rel_widths = c(3.4, 13.7))
ggplot2::ggsave(file.path(out, "panel_B_legend_left_2col.png"), pB_legend_left2, width = 17.1, height = 8, dpi = 300, bg = "white")
ggplot2::ggsave(file.path(out, "panel_B_legend_left_2col.pdf"), pB_legend_left2, width = 17.1, height = 8, bg = "white")

# Legends flush to the top-left of their canvas (same height as panel B), tightly sized, for placing left of the figure
leg_dim <- function(g) c(w = grid::convertWidth(sum(g$widths), "in", valueOnly = TRUE), h = grid::convertHeight(sum(g$heights), "in", valueOnly = TRUE))
leg_topleft <- function(g, cell_w, cell_h) { d <- leg_dim(g)
  cowplot::ggdraw() + cowplot::draw_grob(g, x = 0, y = 1, hjust = 0, vjust = 1, width = d["w"] / cell_w, height = d["h"] / cell_h) }
for (nm in c("2col", "3col")) {
  g <- if (nm == "2col") legend_2col else legend_3col
  cw <- leg_dim(g)["w"] + 0.1
  pl <- leg_topleft(g, cw, 8)
  ggplot2::ggsave(file.path(out, paste0("legend_species_", nm, "_left.png")), pl, width = cw, height = 8, dpi = 300, bg = "white")
  ggplot2::ggsave(file.path(out, paste0("legend_species_", nm, "_left.pdf")), pl, width = cw, height = 8, bg = "white")
  comb <- cowplot::plot_grid(pl, pB_solo, nrow = 1, rel_widths = c(cw, 13.7))
  ggplot2::ggsave(file.path(out, paste0("panel_B_legend_left_", nm, ".png")), comb, width = cw + 13.7, height = 8, dpi = 300, bg = "white")
  ggplot2::ggsave(file.path(out, paste0("panel_B_legend_left_", nm, ".pdf")), comb, width = cw + 13.7, height = 8, bg = "white")
}

# Legend to the RIGHT of panel B, top-aligned. 2-col version is enlarged to be about as tall as the panel (8 in)
p_leg_big <- p_leg + theme(legend.key.size = unit(5.4, "mm"), legend.text = element_text(size = 9, face = "italic"),
                           legend.title = element_text(size = 10, face = "bold"))
legend_right_2col <- cowplot::get_legend(p_leg_big + guides(fill = guide_legend(ncol = 2, byrow = FALSE, title.position = "top")))
legend_right_3col <- legend_3col
for (nm in c("2col", "3col")) {
  g <- if (nm == "2col") legend_right_2col else legend_right_3col
  cw <- leg_dim(g)["w"] + 0.1
  stopifnot(leg_dim(g)["h"] <= 8)  # legend must fit in the 8 in canvas
  pl <- leg_topleft(g, cw, 8)
  ggplot2::ggsave(file.path(out, paste0("legend_species_", nm, "_right.png")), pl, width = cw, height = 8, dpi = 300, bg = "white")
  ggplot2::ggsave(file.path(out, paste0("legend_species_", nm, "_right.pdf")), pl, width = cw, height = 8, bg = "white")
  comb <- cowplot::plot_grid(pB_solo, pl, nrow = 1, rel_widths = c(13.7, cw))
  ggplot2::ggsave(file.path(out, paste0("panel_B_legend_right_", nm, ".png")), comb, width = cw + 13.7, height = 8, dpi = 300, bg = "white")
  ggplot2::ggsave(file.path(out, paste0("panel_B_legend_right_", nm, ".pdf")), comb, width = cw + 13.7, height = 8, bg = "white")
}

# Panel B with the species legend underneath (one file)
pB_with_legend <- cowplot::plot_grid(pB_solo, cowplot::ggdraw(legend_clean), ncol = 1, rel_heights = c(8, 2.6))
ggplot2::ggsave(file.path(out, "panel_B_with_legend.png"), pB_with_legend, width = 13.7, height = 10.6, dpi = 300, bg = "white")
ggplot2::ggsave(file.path(out, "panel_B_with_legend.pdf"), pB_with_legend, width = 13.7, height = 10.6, bg = "white")
# ---- Tables ----------------------------------------------------------------------------
n_series <- meta %>% distinct(series, group) %>% count(group, name = "n_site_series")
tabY <- cov %>% group_by(group) %>%
  summarise(coverage_median = median(pct_covered), coverage_min = min(pct_covered), coverage_max = max(pct_covered), .groups = "drop") %>%
  left_join(dD %>% group_by(group, type) %>% summarise(median_BC = median(d), IQR_BC = IQR(d), .groups = "drop") %>%
              pivot_wider(names_from = type, values_from = c(median_BC, IQR_BC)), by = "group") %>%
  left_join(n_series, by = "group")
write.csv(tabY, file.path(res_dir, "Supplementary_Table_Y_coverage_and_variation.csv"), row.names = FALSE)

write.csv(cov %>% group_by(group, timepoints) %>%
            summarise(median_pct_covered = median(pct_covered), min = min(pct_covered), max = max(pct_covered), .groups = "drop"),
          file.path(res_dir, "coverage_by_group_timepoint.csv"), row.names = FALSE)

full <- as.data.frame(t(P)) %>% rownames_to_column("library_id") %>%
  left_join(meta %>% select(library_id, subject_id, side, age_g, timepoints, group), by = "library_id") %>%
  relocate(subject_id, side, age_g, timepoints, group, .after = library_id)
write.csv(full, file.path(res_dir, "Supplementary_Data_full_species_by_library.csv"), row.names = FALSE)

# Within-group wilcoxon (within vs between) per group, for the response text
wt <- dD %>% group_by(group) %>%
  summarise(p_within_vs_between = wilcox.test(d[type == "Within group"], d[type == "Between groups"])$p.value, .groups = "drop")
write.csv(wt, file.path(res_dir, "within_vs_between_BC_wilcoxon.csv"), row.names = FALSE)
print(tabY, width = Inf); print(wt)
