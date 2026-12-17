# r6b_plot_ml_nested_cv.R --------------------------------------------------------
# Figures for the nested cross-validation re-analysis (run r6_ml_nested_cv.R first).
#   * Revised Supplementary Figure 16 (A TEWL, B SC, C hydration), in the layout of the
#     original plot_top5(): held-out MAE per strategy for all features and physiology
#     only, plus the two reference models.
#   * Revised Figure 4F: radar plot of the feature composition (modality x stage)
#     of the models selected in the outer folds. Late = 48 h only.
# Reads results/ml_nested_cv/nested_cv_per_fold.csv; does not refit any model.
# Rebuilt on 16 Dec 2026 (the first version was on the Windows computer).
# ------------------------------------------------------------------------------
pacman::p_load(tidyverse, here, conflicted, fmsb, scales, rvg, officer, cowplot)
conflicted::conflict_prefer_all("dplyr", quiet = TRUE)

figsfoldername <- "figs"; editablepptfname <- "figppts"
for (d in c(figsfoldername, editablepptfname)) dir.create(here(d), recursive = TRUE, showWarnings = FALSE)
source(here("scripts", "fig_theme.R"))
source(here("scripts", "fig_plot.R"))   # template_to_save(), makeedtiableppt()

res <- read.csv(here("results", "ml_nested_cv", "nested_cv_per_fold.csv"))
param_lab <- c(tewl_mean_T4 = "TEWL", hydration_mean_T4 = "Hydration", sc_thickness_mean_T4 = "SC thickness")
param_col <- c("Hydration" = "#00AFBB", "SC thickness" = "#E7B800", "TEWL" = "#FC4E07")  # as in the original radar plot

# ---- Supplementary Figure 16 ------------------------------------------------------
# Same layout as the original Supplementary Figure 16 (plot_top5() in ml_functions.R):
# one plot per parameter, horizontal bars of MAE %, faceted by strategy, value labels.
# Bars are the held-out (outer-fold) MAE of the model selected within each strategy,
# with SD across folds, for all features and physiology-only features, plus the two
# reference models.
strategy_long <- res %>%
  select(target, variant, rep, fold, outer_combination, outer_temporal, baseline_T0pre_lm, baseline_mean) %>%
  pivot_longer(c(outer_combination, outer_temporal, baseline_T0pre_lm, baseline_mean),
               names_to = "what", values_to = "mae") %>%
  filter(!(str_starts(what, "baseline") & variant == "physio")) %>%   # reference models from the "all" run
  mutate(
    method = case_when(what == "outer_combination" ~ "Combination",
                       what == "outer_temporal" ~ "Temporal",
                       TRUE ~ "Reference"),
    label = case_when(str_starts(what, "outer") & variant == "all" ~ "All features",
                      str_starts(what, "outer") ~ "Physiology only",
                      what == "baseline_T0pre_lm" ~ "Own pre-stress value",
                      TRUE ~ "Predict the mean"),
    parameter = factor(param_lab[target], levels = c("TEWL", "SC thickness", "Hydration")),
    mae = 100 * mae
  )

mae_summary <- strategy_long %>%
  group_by(parameter, method, label) %>%
  summarise(percentMAE = mean(mae), sd = sd(mae), n_folds = n(), .groups = "drop") %>%
  mutate(
    method = factor(method, levels = c("Combination", "Temporal", "Reference")),
    label = factor(label, levels = rev(c("All features", "Physiology only", "Own pre-stress value", "Predict the mean")))
  )
write.csv(mae_summary, here("results", "ml_nested_cv", "supp_fig16_mae_summary.csv"), row.names = FALSE)
print(mae_summary)

fill_nested <- c("All features" = scales::alpha(color.list.more[1], 0.5),
                 "Physiology only" = scales::alpha(color.list.more[2], 0.5),
                 "Own pre-stress value" = "grey80", "Predict the mean" = "grey92")

plot_nested_supp16 <- function(df, title) {
  ggplot(df, aes(y = label, x = percentMAE, fill = label)) +
    geom_col(width = 0.3, linewidth = 0.65, colour = "black") +
    geom_errorbar(aes(xmin = pmax(percentMAE - sd, 0), xmax = percentMAE + sd),
                  width = 0.12, linewidth = 0.5, orientation = "y") +
    geom_text(aes(label = round(percentMAE, 2)), hjust = 1, vjust = -1.25, size = 5, colour = "black") +
    scale_fill_manual(values = fill_nested, guide = "none") +
    facet_wrap(~method, scales = "free_y") +
    theme_bw() +
    theme(
      axis.text = element_text(size = 14),
      strip.text = element_text(size = 14),
      plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
      axis.title = element_text(size = 14)
    ) +
    scale_x_continuous(breaks = scales::pretty_breaks(n = 6), limits = c(0, NA),
                       expand = expansion(mult = c(0, 0.05))) +
    ggtitle(title) +
    ylab("") +
    xlab("Held-out Mean Absolute Error (MAE) %") +
    coord_cartesian(clip = "off")
}

supp16_plots <- map(levels(mae_summary$parameter), function(p) {
  plot_nested_supp16(filter(mae_summary, parameter == p),
                     title = paste0("T4 prediction (", p, ") - nested cross-validation"))
})
names(supp16_plots) <- levels(mae_summary$parameter)

for (k in seq_along(supp16_plots)) {
  p <- names(supp16_plots)[k]; tag <- c("a", "b", "c")[k]
  fname <- paste0("supp_fig16", tag, "_nested_cv_", str_replace_all(tolower(p), " ", "_"))
  template_to_save(supp16_plots[[p]], paste0(fname, ".png"), width = 30, height = 12)
  makeedtiableppt(supp16_plots[[p]], paste0(fname, ".pptx"), width = 12, height = 5)
}

# ---- Figure 4F: feature composition of the selected models -------------------------
TPS <- c("T0_Pre", "T0_Post", "T1", "T2", "T3")
stage_of <- function(f) case_when(
  str_detect(f, "_T0_Pre$|_T0_Post$") ~ "Baseline",
  str_detect(f, "_T1$|_T2$") ~ "Early",
  str_detect(f, "_T3$") ~ "Late")
type_of <- function(f) case_when(
  str_detect(f, "^sc_thickness") ~ "SC",
  str_detect(f, "^tewl") ~ "TEWL",
  str_detect(f, "^hydration") ~ "Hydration",
  str_detect(f, "^elasticity") ~ "Elasticity",
  TRUE ~ "Microbial")

# Features of one selected model. Temporal models are stored as "<categories>: <time point>"
# and are expanded to the features of those categories up to that time point.
expand_selected <- function(strategy, selected) {
  if (strategy != "Temporal") return(str_trim(str_split(selected, "\\+")[[1]]))
  parts <- str_split(selected, ": ")[[1]]
  cats <- str_split(parts[1], "\\+")[[1]]
  upto <- TPS[seq_len(match(parts[2], TPS))]
  stems <- c(sc = "sc_thickness_mean", tewl = "tewl_mean", hydration = "hydration_mean",
             microbial = "microbial")
  as.vector(outer(stems[cats], upto, paste, sep = "_"))
}

axes <- c("SC_Baseline", "SC_Early", "SC_Late",
          "TEWL_Baseline", "TEWL_Early", "TEWL_Late",
          "Microbial_Baseline", "Microbial_Early", "Microbial_Late",
          "Hydration_Baseline", "Hydration_Early", "Hydration_Late")

# Share of each modality x stage within each selected model, averaged over the outer folds
composition <- res %>%
  filter(variant == "all") %>%
  mutate(feats = map2(selected_strategy, selected, expand_selected)) %>%
  select(target, rep, fold, feats) %>%
  unnest(feats) %>%
  mutate(axis = paste(type_of(feats), stage_of(feats), sep = "_")) %>%
  count(target, rep, fold, axis) %>%
  group_by(target, rep, fold) %>%
  mutate(share = n / sum(n)) %>%
  ungroup() %>%
  complete(nesting(target, rep, fold), axis = axes, fill = list(n = 0, share = 0)) %>%
  filter(axis %in% axes) %>%
  group_by(target, axis) %>%
  summarise(share = mean(share), .groups = "drop") %>%
  mutate(parameter = param_lab[target])
write.csv(composition, here("results", "ml_nested_cv", "fig4f_feature_composition.csv"), row.names = FALSE)

radar_df <- composition %>%
  select(parameter, axis, share) %>%
  pivot_wider(names_from = axis, values_from = share) %>%
  arrange(match(parameter, names(param_col))) %>%
  column_to_rownames("parameter")
radar_df <- radar_df[, axes]
radar_max <- max(0.4, ceiling(max(radar_df) * 10) / 10)   # 0-0.4 as in the original legend, widened if needed
radar_df <- rbind(max = rep(radar_max, length(axes)), min = rep(0, length(axes)), radar_df)

draw_radar <- function() {
  cols <- param_col[rownames(radar_df)[-(1:2)]]
  par(mar = c(1, 1, 1, 1))
  fmsb::radarchart(
    radar_df, pcol = cols, pfcol = scales::alpha(cols, 0.25), plwd = 2, plty = 1,
    cglcol = "grey", cglty = 1, cglwd = 0.8, axistype = 0,   # no axis value labels (0, 0.1, ...)
    vlabels = str_replace(axes, "_", "\n"), vlcex = 0.8
  )
  legend("bottomright", legend = names(cols), col = cols, lwd = 2, bty = "n", cex = 0.9)
}

png(here(figsfoldername, "fig4f_radar_nested_cv.png"), width = 16, height = 15, units = "cm", res = 300)
draw_radar()
dev.off()

officer::read_pptx() %>%
  officer::add_slide() %>%
  officer::ph_with(rvg::dml(code = draw_radar()), officer::ph_location(width = 6, height = 5.6)) %>%
  print(target = here(editablepptfname, "fig4f_radar_nested_cv.pptx"))

draw_radar()  # also show in the plot pane
supp16_plots
