# r2_fig4D_maaslin3_heatmap_by_timepoint.R ---------------------------------------
# Figure 4D and Supplementary Figure 14 redrawn from the per-time-point MaAsLin3 results
# (r2_simple_maaslin3_by_timepoint.R), in the same style as figure4.Rmd.
#
# Which group is a pathway "enriched" in? MaAsLin3 compares each group with U-H, so each
# significant pathway (q <= 0.05 at that time point) is assigned to the group with the
# highest model-estimated abundance: U-H = 0, other groups = their coefficient vs U-H
# (abundance model; prevalence model if only the prevalence test was significant).
# This mirrors LEfSe, which assigns each pathway to the class with the highest mean.
# Superclasses: curated names from lefse/all_pathway_results_frommultitp_custom.csv;
# 16 pathways found only by MaAsLin3 are assigned below (check these).
# ------------------------------------------------------------------------------
pacman::p_load(tidyverse, here, RColorBrewer, cowplot, ggpubr, rvg, officer, conflicted)
conflicted::conflict_prefer_all("dplyr", quiet = TRUE)

figsfoldername <- "figs"; editablepptfname <- "figppts"
source(here("scripts", "fig_theme.R"))
source(here("scripts", "fig_plot.R"))   # makeedtiableppt(), template_to_save()

in_dir  <- here("scripts", "revision", "maaslin3_pathways_by_timepoint")
Q_CUT   <- 0.05
groups  <- c("U-H", "U-L", "IS-H", "IS-L", "RS-H", "RS-L")
fig_order <- c("U-H", "U-L", "RS-H", "RS-L", "IS-H", "IS-L")   # column order of Figure 4D
tp_levels <- c("T0-Pre", "T0-Post", "T1", "T2", "T3", "T4")
group_colours <- c("U-H" = "#E69F00", "U-L" = "#7F7F7F", "IS-H" = "#009E73",   # as in figure4.Rmd
                   "IS-L" = "#0072B2", "RS-H" = "#F0E442", "RS-L" = "#AA3377")

res <- read.csv(file.path(in_dir, "all_timepoints_results.csv")) %>%
  filter(metadata == "stab_group")

# Significant pathways per time point (any group vs U-H; abundance or prevalence)
sig <- res %>%
  filter(qval_joint <= Q_CUT, is.na(error)) %>%
  group_by(timepoint, feature) %>%
  summarise(model_used = ifelse(any(model == "abundance"), "abundance", "prevalence"), .groups = "drop")

# Group with the highest model-estimated abundance
assigned <- sig %>%
  left_join(res %>% select(timepoint, feature, model, value, coef),
            by = c("timepoint", "feature", "model_used" = "model")) %>%
  group_by(timepoint, feature) %>%
  summarise(best_coef = max(coef, na.rm = TRUE),
            best_group = value[which.max(coef)], .groups = "drop") %>%
  mutate(classes = ifelse(best_coef > 0, best_group, "U-H"))

# Superclasses
superclass_names <- read.csv(here("lefse", "all_pathway_results_frommultitp_custom.csv")) %>%
  filter(!is.na(Renamed_Class)) %>%
  distinct(ID, Superclass2 = Renamed_Class) %>%
  distinct(ID, .keep_all = TRUE)   # a few IDs carry two superclasses in the curated file; keep the first
extra_superclass <- c(   # pathways not in the LEfSe results; assigned by analogy with the curated list
  "chitin degradation II (Vibrio)" = "Sugar metabolism",
  "superpathway of glycolysis and the Entner-Doudoroff pathway" = "Sugar metabolism",
  "glycolysis III (from glucose)" = "Sugar metabolism",
  "pentose phosphate pathway" = "Sugar metabolism",
  "pentose phosphate pathway (non-oxidative branch) I" = "Sugar metabolism",
  "pentose phosphate pathway (non-oxidative branch) II" = "Sugar metabolism",
  "superpathway of UDP-glucose-derived O-antigen building blocks biosynthesis" = "Sugar metabolism",
  "inosine-5'-phosphate biosynthesis II" = "Vitamin, Energy Metabolism & Cell Wall Biosynthesis",
  "inosine-5'-phosphate biosynthesis III" = "Vitamin, Energy Metabolism & Cell Wall Biosynthesis",
  "superpathway of coenzyme A biosynthesis I (bacteria)" = "Vitamin, Energy Metabolism & Cell Wall Biosynthesis",
  "NAD salvage pathway II (PNC IV cycle)" = "Vitamin, Energy Metabolism & Cell Wall Biosynthesis",
  "nitrate reduction V (assimilatory)" = "Vitamin, Energy Metabolism & Cell Wall Biosynthesis",
  "C4 photosynthetic carbon assimilation cycle, NAD-ME type" = "Vitamin, Energy Metabolism & Cell Wall Biosynthesis",
  "superpathway of branched chain amino acid biosynthesis" = "Amino acid metabolism",
  "L-glutamine biosynthesis III" = "Amino acid metabolism",
  "2-methylcitrate cycle I" = "Lipid metabolism"
)
superclass_labels <- c("Amino acid metabolism" = "Amino acid", "Lipid metabolism" = "Lipid",
                       "Sugar metabolism" = "Sugar",
                       "Vitamin, Energy Metabolism & Cell Wall Biosynthesis" = "Vitamin")

all_results_maaslin <- assigned %>%
  mutate(ID = str_extract(feature, "(?<=: ).*")) %>%
  left_join(superclass_names, by = "ID") %>%
  mutate(Superclass2 = coalesce(Superclass2, unname(extra_superclass[ID])),
         classes = factor(classes, levels = groups),
         timepoint = factor(timepoint, levels = tp_levels))
if (any(is.na(all_results_maaslin$Superclass2)))
  message("Pathways without a superclass (not shown): ",
          paste(unique(all_results_maaslin$ID[is.na(all_results_maaslin$Superclass2)]), collapse = "; "))
all_results_maaslin <- filter(all_results_maaslin, !is.na(Superclass2))
write.csv(all_results_maaslin, file.path(in_dir, "fig4d_maaslin3_pathways.csv"), row.names = FALSE)

# ---- Figure 4D: distinct pathways per group and superclass (all time points) ------
unique_counts_group <- all_results_maaslin %>%
  group_by(classes, Superclass2) %>%
  summarise(sum_n = n_distinct(ID), .groups = "drop") %>%
  complete(classes = factor(fig_order, levels = fig_order), Superclass2, fill = list(sum_n = 0)) %>%
  mutate(classes = factor(classes, levels = fig_order))
write.csv(unique_counts_group, file.path(in_dir, "fig4d_maaslin3_counts.csv"), row.names = FALSE)
print(unique_counts_group %>% pivot_wider(names_from = classes, values_from = sum_n))

# Square-root colour scale: one large cell (U-H, Vitamin) no longer pushes every other
# count into pale yellow, so the 1-15 range spreads over yellow-orange-red
pathway_hm <- ggplot(unique_counts_group, aes(x = classes, y = Superclass2, fill = sum_n)) +
  geom_tile(color = "white") +
  geom_text(aes(label = sum_n, colour = sum_n > 0.6 * max(sum_n)), size = 5, show.legend = FALSE) +
  scale_colour_manual(values = c(`FALSE` = "black", `TRUE` = "white")) +
  scale_fill_gradientn(colours = brewer.pal(9, "YlOrRd")[1:8], trans = "sqrt",
                       limits = c(0, max(unique_counts_group$sum_n))) +
  scale_y_discrete(labels = superclass_labels) +
  xlab("") + ylab("Superclass") +
  ggpubr::theme_pubr(legend = "bottom", x.text.angle = 90, margin = FALSE, border = TRUE, base_size = 12) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1), legend.position = "none",
        axis.title = element_text(face = "bold"), plot.margin = unit(c(5.5, 5.5, 0, 5.5), "pt"))

template_to_save(pathway_hm, "fig4d_pathway_numbers_maaslin3.png", width = 10, height = 8)
makeedtiableppt(pathway_hm, "fig4d_pathway_numbers_maaslin3.pptx", width = 4.0, height = 3)

# ---- Supplementary Figure 14: per time point --------------------------------------
pathway_tp_counts <- all_results_maaslin %>% count(classes, Superclass2, timepoint)
pathway_tp_totals <- all_results_maaslin %>% count(classes, timepoint) %>%
  complete(classes, timepoint, fill = list(n = 0))

line_plot_met_enrichment <- ggplot(pathway_tp_totals, aes(x = timepoint, y = n, group = classes)) +
  geom_line(aes(color = classes), linewidth = 1) +
  geom_point(aes(color = classes), size = 4) +
  labs(x = NULL, y = "Enriched metabolic potential", color = NULL) +
  ggpubr::theme_pubr(legend = "bottom", x.text.angle = 90, margin = FALSE, border = TRUE, base_size = 12) +
  theme(strip.text = element_text(size = 10, face = "bold"), axis.text.x = element_text(angle = 90, hjust = 1),
        legend.position = "none", axis.title = element_text(face = "bold"),
        strip.background = element_rect(fill = NA, color = "black"), plot.margin = unit(c(5.5, 5.5, 0, 5.5), "pt")) +
  facet_grid(~classes, scales = "free_x") +
  scale_color_manual(values = group_colours) +
  scale_y_continuous(breaks = scales::pretty_breaks(n = 5))

pathway_more_num <- ggplot(pathway_tp_counts, aes(x = timepoint, y = Superclass2, fill = n)) +
  geom_tile(color = "white") +
  geom_text(aes(label = n), size = 5) +
  scale_fill_gradientn(colours = brewer.pal(8, "YlOrRd")) +
  scale_y_discrete(labels = superclass_labels) +
  facet_grid(~classes, scales = "free_x") +
  xlab("") + ylab("Superclass") +
  ggpubr::theme_pubr(legend = "bottom", x.text.angle = 90, margin = FALSE, border = TRUE, base_size = 12) +
  theme(strip.text = element_text(size = 10, face = "bold"), axis.text.x = element_text(angle = 90, hjust = 1),
        legend.position = "none", axis.title = element_text(face = "bold"),
        strip.background = element_rect(fill = NA, color = "black"), plot.margin = unit(c(5.5, 5.5, 0, 5.5), "pt"))

supp14_plot <- cowplot::plot_grid(line_plot_met_enrichment, pathway_more_num,
                                  nrow = 2, align = "v", labels = c("A", "B"))
template_to_save(supp14_plot, "supp14_pathway_enrichment_maaslin3.png", width = 33, height = 14)
makeedtiableppt(supp14_plot, "supp14_pathway_enrichment_maaslin3.pptx", width = 13, height = 5.5)

pathway_hm
supp14_plot
