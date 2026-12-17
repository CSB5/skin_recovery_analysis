# r10_fig3D_rawp_fdr_star.R ------------------------------------------------------
# Figure 3D from the LME (r9), shown at unadjusted p < 0.05, with a
# star in every box that is also significant after FDR (q < 0.05).
#
# Input : scripts/revision/fig3D_lme_results/lme_all_contrasts.csv
#         (written by r9_fig3D_lme.R; no models are refitted here)
# Rules :
#   * box coloured     : unadjusted p < P_CUT for the T0-Pre vs time-point contrast
#                        (p recomputed from t.ratio and df, so it is not the
#                         emmeans multiplicity-adjusted p.value column)
#   * star (*) in box  : FDR (BH across the five T0-Pre contrasts of each taxon,
#                        as in r9) < Q_CUT
#   * categories       : as in the original Figure 3D script (Early/Emergent has T0-Post;
#                        Transient has T1-T3 and no T4; Final has T4 plus T1-T3)
#   * estimate         : T0-Pre minus time point
#                        (negative = higher after stress, positive = lower)
#
# Switches (top of the script):
#   KEEP_T4_ONLY   TRUE  = keep taxa whose only hit is T4, as a "Final" row (default)
#                  FALSE = drop them
#   SHOW_ALL_CELLS FALSE = only boxes with p < P_CUT are drawn
#                  TRUE  = all five time points are drawn for each listed taxon,
#                          boxes with p >= P_CUT are pale
#
# Run from the project root. Takes seconds.
# Outputs: scripts/revision/fig3D_rawp_results/ and figppts/.
# ------------------------------------------------------------------------------
rm(list = ls())
figsfoldername <- 'figs'
suppressPackageStartupMessages({
  library(tidyverse); library(here); library(cowplot)
})
select <- dplyr::select; filter <- dplyr::filter

P_CUT <- 0.05
Q_CUT <- 0.05
KEEP_T4_ONLY   <- TRUE    # show taxa whose only hit is at 72 h
SHOW_ALL_CELLS <- FALSE

in_file <- here("scripts", "revision", "fig3D_lme_results", "lme_all_contrasts.csv")
out_dir <- here("scripts", "revision", "fig3D_rawp_results")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
editablepptfname <- "figppts"
dir.create(here(editablepptfname), showWarnings = FALSE)
source(here("scripts", "fig_plot.R"))   # makeedtiableppt()

needed_pretime <- c("(T0-Pre) - (T0-Post)", "(T0-Pre) - T1", "(T0-Pre) - T2",
                    "(T0-Pre) - T3", "(T0-Pre) - T4")
time_map <- c("T0-Post" = "T0-Post", "T1" = "6h", "T2" = "24h", "T3" = "48h", "T4" = "72h")

# ---- Contrasts: raw p and FDR ---------------------------------------------------------
lme_all <- read.csv(in_file, check.names = FALSE)
stopifnot(all(needed_pretime %in% lme_all$contrast))

res <- lme_all %>%
  filter(contrast %in% needed_pretime) %>%
  mutate(p_raw = 2 * pt(-abs(t.ratio), df)) %>%
  group_by(age_g, side, organism) %>%
  mutate(q_fdr = p.adjust(p_raw, method = "BH")) %>%     # across the 5 contrasts per taxon
  ungroup() %>%
  mutate(
    timepoint = str_remove(contrast, "\\(T0-Pre\\) - ") %>% str_remove_all("[()]"),
    contrast_renamed = factor(time_map[timepoint], levels = time_map),
    taxa_short = str_replace(organism_original, "^([A-Za-z])[a-z]+_", "\\1. ") %>%
      str_replace_all("_", " "),
    hit  = p_raw < P_CUT,
    star = q_fdr < Q_CUT
  )

# Check: the FDR set equals r9 (p.adjust on emmeans p.value) when r9 used the same rule
message("Boxes with p < ", P_CUT, ": ", sum(res$hit), " of ", nrow(res),
        " (", round(100 * mean(res$hit), 1), "%; ", round(P_CUT * nrow(res), 1), " expected by chance)")
message("Boxes with FDR < ", Q_CUT, ": ", sum(res$star))

# ---- Categories (same rules as the main Figure 3D panel) -----------------------------------
categories <- res %>%
  filter(hit) %>%
  group_by(organism_original, taxa_short, age_g, side) %>%
  summarise(tp = list(unique(timepoint)), any_star = any(star), .groups = "drop") %>%
  filter(KEEP_T4_ONLY | !map_lgl(tp, ~ length(.x) == 1 && .x == "T4")) %>%
  rowwise() %>%
  mutate(
    has_early = "T0-Post" %in% tp,
    has_transient = any(tp %in% c("T1", "T2", "T3")),
    has_final = "T4" %in% tp,
    category = case_when(
      has_early ~ "Early/\nEmergent",
      has_transient & !has_final ~ "Transient",
      has_transient & has_final ~ "Final",
      has_final ~ "Final"                       # only reached when KEEP_T4_ONLY = TRUE
    )
  ) %>%
  ungroup() %>%
  mutate(time_points = map_chr(tp, ~ paste(sort(.x), collapse = ", "))) %>%
  select(-tp)

cat_levels <- c("Early/\nEmergent", "Transient", "Final")

toplot <- res %>%
  inner_join(categories %>% select(organism_original, age_g, side, category),
             by = c("organism_original", "age_g", "side")) %>%
  mutate(category = factor(category, levels = cat_levels))
if (!SHOW_ALL_CELLS) toplot <- toplot %>% filter(hit)

# ---- Tables ----------------------------------------------------------------------------
summary_tab <- res %>%
  distinct(age_g, side, organism) %>% count(age_g, side, name = "n_taxa_tested") %>%
  left_join(categories %>% count(age_g, side, name = "n_taxa_p_below_cut"), by = c("age_g", "side")) %>%
  left_join(categories %>% filter(any_star) %>% count(age_g, side, name = "n_taxa_with_FDR_star"),
            by = c("age_g", "side")) %>%
  mutate(across(starts_with("n_taxa_p"), ~ replace_na(.x, 0)),
         n_taxa_with_FDR_star = replace_na(n_taxa_with_FDR_star, 0))
print(summary_tab)
print(categories %>% select(age_g, side, organism_original, category, time_points, any_star), n = Inf)

write.csv(res %>% select(age_g, side, organism = organism_original, timepoint, estimate, SE, df,
                         t.ratio, p_raw, q_fdr, hit, star),
          file.path(out_dir, "all_contrasts_rawp_fdr.csv"), row.names = FALSE)
write.csv(res %>% filter(hit) %>%
            select(age_g, side, organism = organism_original, timepoint, estimate, SE, df,
                   t.ratio, p_raw, q_fdr, star),
          file.path(out_dir, "hits_p_below_0.05.csv"), row.names = FALSE)
write.csv(categories %>% mutate(category = str_replace(category, "\n", "")),
          file.path(out_dir, "taxa_categories_rawp.csv"), row.names = FALSE)
write.csv(summary_tab, file.path(out_dir, "summary_per_group.csv"), row.names = FALSE)

# Taxa shared between sites within an age group, and between age groups
shared <- categories %>%
  group_by(organism_original, taxa_short) %>%
  summarise(sites_old   = paste(side[age_g == "Old"], collapse = "+"),
            sites_young = paste(side[age_g == "Young"], collapse = "+"),
            both_sites_old   = sum(age_g == "Old") == 2,
            both_sites_young = sum(age_g == "Young") == 2,
            both_ages = any(age_g == "Old") & any(age_g == "Young"), .groups = "drop") %>%
  filter(both_sites_old | both_sites_young | both_ages)
print(shared, n = Inf)
write.csv(shared, file.path(out_dir, "taxa_shared.csv"), row.names = FALSE)

# ---- Figure 3D --------------------------------------------------------------------------
global_limit <- max(abs(toplot$estimate), na.rm = TRUE)

plot_taxa_heatmap <- function(data, selected_age, selected_side, manual_limit) {
  d <- data %>% filter(age_g == selected_age, side == selected_side)
  if (nrow(d) == 0) {
    return(ggplot() + annotate("text", x = 0, y = 0, label = "No taxa with p < 0.05") +
             labs(title = paste(selected_age, selected_side)) + theme_void())
  }
  ggplot(d, aes(x = contrast_renamed, y = taxa_short, fill = estimate)) +
    geom_tile(aes(alpha = hit), color = "black", linewidth = 0.5) +
    geom_text(data = d %>% filter(star), aes(label = "*"), size = 8, vjust = 0.8) +
    scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.25), guide = "none") +
    facet_grid(category ~ age_g + side, scales = "free", space = "free_y") +
    scale_x_discrete(drop = FALSE) +
    scale_fill_gradient2(low = "#67001f", mid = "white", high = "#053061",
                         midpoint = 0, na.value = "grey90",
                         limits = c(-manual_limit, manual_limit),
                         name = "Estimate\n(T0-Pre minus\ntime point)") +
    theme_bw() +
    theme(axis.text.y = element_text(face = "italic", size = 12),
          axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 12),
          legend.position = "none",
          strip.text = element_text(face = "bold", size=13),
          strip.background = element_rect(fill = "white")) +
    ylab("") + xlab("")
}

od <- plot_taxa_heatmap(toplot, "Old", "Dorsal", global_limit)
ov <- plot_taxa_heatmap(toplot, "Old", "Ventral", global_limit)
yd <- plot_taxa_heatmap(toplot, "Young", "Dorsal", global_limit)
yv <- plot_taxa_heatmap(toplot, "Young", "Ventral", global_limit)

old_plot   <- cowplot::plot_grid(od, ov)
young_plot <- cowplot::plot_grid(yd, yv)
all_plot   <- cowplot::plot_grid(old_plot, young_plot, ncol = 2)
# Vertical colour legend (colour bar on the right)
legend_plot <- cowplot::get_legend(
  od + theme(legend.position = "right",
             legend.title = element_text(size = 12),
             legend.text = element_text(size = 11)) +
    guides(fill = guide_colourbar(direction = "vertical", barheight = 8, barwidth = 1.2))
)
all_plot_legend <- if (!is.null(legend_plot)) {
  cowplot::plot_grid(all_plot, cowplot::ggdraw(legend_plot), ncol = 2, rel_widths = c(1, 0.07))
} else all_plot

ggsave(file.path(out_dir, "fig3D_rawp_fdr_star.png"), all_plot_legend, width = 36, height = 12, dpi = 300, bg = "white")
makeedtiableppt(all_plot_legend, "fig3D_rawp_all.pptx",   width = 14, height = 7.5)
makeedtiableppt(old_plot,        "fig3D_rawp_old.pptx",   width = 14, height = 8)
makeedtiableppt(young_plot,      "fig3D_rawp_young.pptx", width = 14, height = 8)
if (!is.null(legend_plot)) {
  makeedtiableppt(cowplot::ggdraw(legend_plot), "fig3D_rawp_legend.pptx", width = 1.8, height = 4)
}

writeLines(c(
  "Figure 3D. Taxa whose abundance differs from T0-Pre (linear mixed-effects model, subject as random effect,",
  "fitted per age group and body site; emmeans contrasts against T0-Pre). Coloured boxes: unadjusted p < 0.05;",
  "colour = estimate (T0-Pre minus time point; blue = lower, red = higher after stress). * = FDR < 0.05",
  "(Benjamini-Hochberg across the five time points of each taxon). Boxes without * are nominal findings."
), file.path(out_dir, "fig3D_legend_text.txt"))

message("Done. Results: ", out_dir)
all_plot
