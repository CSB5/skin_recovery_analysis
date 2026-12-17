# r4_plot_microbiome_stability.R --------------------------------------------------
# Plots for r4_microbiome_stability_sensitivity.R (run that first).
#   A: number of stable sites across the thresholds tested (main definition highlighted)
#   B: stability vs return to baseline (theta between 72 h and T0-Pre >= 0.75)
# Rebuilt on 16 Dec 2026 (the first version was on the Windows computer).
# ------------------------------------------------------------------------------
pacman::p_load(tidyverse, here, patchwork, conflicted)
conflicted::conflict_prefer_all("dplyr", quiet = TRUE)
res_dir <- here("scripts", "revision", "microbiome_stability_results")
sens <- read.csv(file.path(res_dir, "stability_threshold_sensitivity.csv"))
vs <- read.csv(file.path(res_dir, "stability_vs_return_to_baseline.csv"))

sens <- sens %>% mutate(
  set = case_when(!use_endpoint ~ "No endpoint rule",
                  n_consec == 3 ~ "3 consecutive intervals",
                  endpoint == 0.75 & n_consec == 2 & change != 0.10 ~ "Change threshold",
                  change == 0.10 & endpoint != 0.75 ~ "Endpoint threshold",
                  TRUE ~ "Main definition"),
  label = case_when(set %in% c("Change threshold", "No endpoint rule") ~ paste0("change <= ", change),
                    set == "Endpoint threshold" ~ paste0("endpoint >= ", endpoint),
                    set == "3 consecutive intervals" ~ "3 intervals",
                    TRUE ~ "change <= 0.10, endpoint >= 0.75"),
  main = set == "Main definition")

pA <- ggplot(sens, aes(x = n_stable, y = fct_reorder(label, n_stable), fill = main)) +
  geom_col(width = 0.6, colour = "black") +
  geom_text(aes(label = paste0(n_stable, " (", agreement_with_main, "%)")), hjust = -0.1, size = 3.5) +
  facet_grid(set ~ ., scales = "free_y", space = "free_y") +
  scale_fill_manual(values = c(`TRUE` = "#3C7FA5", `FALSE` = "grey80"), guide = "none") +
  scale_x_continuous(limits = c(0, 80), expand = expansion(mult = c(0, 0))) +
  labs(x = "Stable sites of 72 (agreement with main definition)", y = NULL, tag = "A") +
  theme_bw() + theme(strip.text.y = element_text(angle = 0, size = 9))

vs <- vs %>% mutate(stable = ifelse(stable, "Stable", "Not stable"),
                    returned = ifelse(returned, "Returned to baseline", "Not returned"))
pB <- ggplot(vs, aes(x = stable, y = n, fill = returned)) +
  geom_col(width = 0.6, colour = "black") +
  geom_text(aes(label = n), position = position_stack(vjust = 0.5), size = 4) +
  scale_fill_manual(values = c("Returned to baseline" = "#9ECAE1", "Not returned" = "#F4A582"), name = NULL) +
  labs(x = NULL, y = "Sites", tag = "B") + theme_bw() + theme(legend.position = "bottom")

fig <- pA + pB + plot_layout(widths = c(2, 1))
ggsave(file.path(res_dir, "stability_sensitivity_and_baseline.png"), fig, width = 26, height = 14, units = "cm", dpi = 300)
fig
