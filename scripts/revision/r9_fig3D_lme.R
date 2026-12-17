# r9_fig3D_lme.R ------------------------------------------------------
# Figure 3D: linear mixed-effects (LME) model of taxa over time.
#
# Settings:
#   * groups: age group x site, fitted separately
#   * taxa: blanks removed; mean relative abundance > 0.1 % and non-zero in > 50 of
#     the 108 samples of the group
#   * transform: chemometrics::clr(t(x) + 1), as in the original analysis
#   * model: lme_onlytime() from Utility_functions_DA.R
#       fixed = taxon ~ timepoints, random = ~ timepoints | subject
#       contrasts T0-Pre minus each later time point (emmeans)
#   * significance: BH across the five contrasts of each taxon, q < 0.05
#     (as in the original Figure 3D script)
#   * categories (Early/Emergent, Transient, Final) and plot as in
#     the original Figure 3D script; estimate = T0-Pre minus time point
#
# Run from the project root. Takes several minutes (one model per
# taxon and group). Outputs: scripts/revision/fig3D_lme_results/, figppts/.
# ------------------------------------------------------------------------------
rm(list = ls())

pkgs <- c("tidyverse", "here", "nlme", "emmeans", "chemometrics", "ggh4x", "cowplot", "rvg", "officer")
for (p in pkgs) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
suppressPackageStartupMessages({
  library(tidyverse); library(here); library(nlme); library(emmeans)
})
select <- dplyr::select; filter <- dplyr::filter

Q_CUT <- 0.05
out_dir <- here("scripts", "revision", "fig3D_lme_results")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
figsfoldername <- "figs"
editablepptfname <- "figppts"
for (d in c(figsfoldername, editablepptfname)) dir.create(here(d), showWarnings = FALSE)

source(here("scripts", "Utility_functions_DA.R"))   # lme_onlytime()
source(here("scripts", "fig_plot.R"))               # makeedtiableppt()
conflicted_ok <- requireNamespace("conflicted", quietly = TRUE)
if (conflicted_ok) conflicted::conflicts_prefer(base::`%*%`, .quiet = TRUE)

tp_levels <- c("T0-Pre", "T0-Post", "T1", "T2", "T3", "T4")

# ---- Data ----------------------------------------------------------------------
load(here("data", "taxa_lvmh_all.RData"))      # tax.s.profile.bracken.fil.renorm
load(here("data", "metadata_final.Rdata"))     # metadata_all_final
metadata_all_final <- metadata_all_final %>% ungroup()

blanks <- metadata_all_final %>% filter(age_g == "Blank") %>% pull(library_id)
taxa <- tax.s.profile.bracken.fil.renorm[, setdiff(colnames(tax.s.profile.bracken.fil.renorm), blanks)]
taxa <- taxa[rowSums(taxa) != 0, ]

meta <- metadata_all_final %>%
  filter(age_g %in% c("Old", "Young"), !is.na(side)) %>%
  transmute(library_id, sample_id, subject_id = as.character(subject_id), age_g, side,
            timepoints = factor(as.character(timepoints), levels = tp_levels))

# Check: the time point of every sample agrees with its sample ID
id_tp <- case_when(
  grepl("DY0-PRE$", meta$sample_id) ~ "T0-Pre",
  grepl("DY0-POS$", meta$sample_id) ~ "T0-Post",
  grepl("DY0\\+6$", meta$sample_id) ~ "T1",
  grepl("DY1$", meta$sample_id) ~ "T2",
  grepl("DY2$", meta$sample_id) ~ "T3",
  grepl("DY3$", meta$sample_id) ~ "T4"
)
stopifnot(identical(id_tp, as.character(meta$timepoints)))

# ---- One set of LMEs per age group x site ----------------------------------------
groups <- expand_grid(age_g = c("Old", "Young"), side = c("Dorsal", "Ventral"))

run_group <- function(age, site) {
  message("Fitting ", age, " ", site)
  md <- meta %>% filter(age_g == age, side == site)

  # samples in rows, in the same order as md (matched by library ID)
  ab <- as.data.frame(t(taxa[, md$library_id]))
  ab <- ab %>% select(which(colMeans(.) > 0.1 & colSums(. != 0) > 50))

  # transform as in the original analysis
  ab_clr <- data.frame(t(chemometrics::clr(t(ab) + 1)), check.names = TRUE)
  rownames(ab_clr) <- rownames(ab)

  # metadata in the same row order as the abundances: the correction
  md_lme <- md %>%
    slice(match(rownames(ab_clr), library_id)) %>%
    mutate(Subject_ID_new = subject_id) %>%
    as.data.frame()
  stopifnot(identical(md_lme$library_id, rownames(ab_clr)))

  name_map <- tibble(organism = colnames(ab_clr), organism_original = colnames(ab))

  lme_onlytime(ab_clr, md_lme, correlation_AR = FALSE, countData = FALSE,
               method = "lme", nOTU = ncol(ab_clr)) %>%
    left_join(name_map, by = "organism") %>%
    mutate(age_g = age, side = site, n_taxa_tested = ncol(ab_clr))
}

lme_all <- map2_dfr(groups$age_g, groups$side, run_group)
write.csv(lme_all, file.path(out_dir, "lme_all_contrasts.csv"), row.names = FALSE)

# Every fit should be a mixed model; lme_onlytime() falls back to lm() on error
print(count(lme_all, age_g, side, Method))

# ---- Significance as in the original Figure 3D script -------------------------------
needed_pretime <- c("(T0-Pre) - (T0-Post)", "(T0-Pre) - T1", "(T0-Pre) - T2",
                    "(T0-Pre) - T3", "(T0-Pre) - T4")
time_map <- c("T0-Post" = "T0-Post", "T1" = "6h", "T2" = "24h", "T3" = "48h", "T4" = "72h")

sig <- lme_all %>%
  filter(contrast %in% needed_pretime) %>%
  group_by(age_g, side, organism) %>%
  mutate(p.adjusted = p.adjust(p.value, method = "fdr")) %>%
  ungroup() %>%
  filter(p.adjusted < Q_CUT) %>%
  mutate(
    timepoint = str_remove(contrast, "\\(T0-Pre\\) - ") %>% str_remove_all("[()]"),
    contrast_renamed = factor(time_map[timepoint], levels = time_map),
    taxa_short = str_replace(organism_original, "^([A-Za-z])[a-z]+_", "\\1. ") %>%
      str_replace_all("_", " ")
  )

categories <- sig %>%
  group_by(organism_original, taxa_short, age_g, side) %>%
  summarise(tp = list(unique(timepoint)), .groups = "drop") %>%
  filter(!map_lgl(tp, ~ length(.x) == 1 && .x == "T4")) %>%
  rowwise() %>%
  mutate(
    has_early = "T0-Post" %in% tp,
    has_transient = any(tp %in% c("T1", "T2", "T3")),
    has_final = "T4" %in% tp,
    category = case_when(
      has_early ~ "Early/\nEmergent",
      !has_early & has_transient & !has_final ~ "Transient",
      !has_early & has_transient & has_final ~ "Final"
    )
  ) %>%
  ungroup() %>%
  mutate(time_points = map_chr(tp, ~ paste(sort(.x), collapse = ", "))) %>%
  select(-tp)

toplot <- sig %>%
  inner_join(categories %>% select(organism_original, age_g, side, category),
             by = c("organism_original", "age_g", "side"))

summary_tab <- lme_all %>%
  distinct(age_g, side, n_taxa_tested) %>%
  left_join(categories %>% count(age_g, side, name = "n_taxa_significant"), by = c("age_g", "side")) %>%
  mutate(n_taxa_significant = replace_na(n_taxa_significant, 0))
print(summary_tab)
print(categories %>% select(age_g, side, organism_original, category, time_points), n = Inf)

write.csv(sig %>% select(age_g, side, organism = organism_original, timepoint, estimate, SE, df,
                         t.ratio, p.value, p.adjusted, Method),
          file.path(out_dir, "significant_changes.csv"), row.names = FALSE)
write.csv(categories %>% mutate(category = str_replace(category, "\n", "")),
          file.path(out_dir, "taxa_categories.csv"), row.names = FALSE)
write.csv(summary_tab, file.path(out_dir, "summary_per_group.csv"), row.names = FALSE)

# ---- Figure 3D (Figure 3D layout) --------------------------------------------------
global_limit <- if (nrow(toplot) > 0) max(abs(toplot$estimate), na.rm = TRUE) else 1

plot_taxa_heatmap <- function(data, selected_age, selected_side, manual_limit) {
  filtered_data <- data %>% filter(age_g == selected_age, side == selected_side)
  if (nrow(filtered_data) == 0) {
    return(ggplot() +
             annotate("text", x = 0, y = 0, label = "No significant taxa") +
             labs(title = paste(selected_age, selected_side)) +
             theme_void())
  }
  ggplot(filtered_data, aes(x = contrast_renamed, y = taxa_short, fill = estimate)) +
    geom_tile(color = "black", linewidth = 0.5) +
    facet_grid(category ~ age_g + side, scales = "free", space = "free_y") +
    scale_fill_gradient2(low = "#67001f", mid = "white", high = "#053061",
                         midpoint = 0, na.value = "grey90",
                         limits = c(-manual_limit, manual_limit),
                         name = "Estimate\n(T0-Pre minus\ntime point)") +
    theme_bw() +
    theme(axis.text.y = element_text(face = "italic", size = 12),
          axis.text.x = element_text(angle = 90, size = 12),
          legend.position = "none",
          strip.text = element_text(face = "bold"),
          strip.background = element_rect(fill = "white")) +
    ylab("") + xlab("")
}

od <- plot_taxa_heatmap(toplot, "Old", "Dorsal", global_limit)
ov <- plot_taxa_heatmap(toplot, "Old", "Ventral", global_limit)
yd <- plot_taxa_heatmap(toplot, "Young", "Dorsal", global_limit)
yv <- plot_taxa_heatmap(toplot, "Young", "Ventral", global_limit)

old_plot <- cowplot::plot_grid(od, ov)
young_plot <- cowplot::plot_grid(yd, yv)
all_plot <- cowplot::plot_grid(old_plot, young_plot, ncol = 2)
legend_plot <- cowplot::get_legend(od + theme(legend.position = "bottom"))

ggsave(file.path(out_dir, "fig3D_lme.png"), all_plot, width = 16, height = 7, dpi = 300, bg = "white")
makeedtiableppt(all_plot, "fig3D_lme_all.pptx", width = 13, height = 4.5)
makeedtiableppt(old_plot, "fig3D_lme_old.pptx", width = 6, height = 5)
makeedtiableppt(young_plot, "fig3D_lme_young.pptx", width = 6.2, height = 5)
if (!is.null(legend_plot)) {
  makeedtiableppt(cowplot::ggdraw(legend_plot), "fig3D_lme_legend.pptx", width = 4, height = 1.5)
}

message("Done. Results: ", out_dir)
all_plot
