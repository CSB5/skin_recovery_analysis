# r8_fig3D_maaslin3.R -----------------------------------------------------------
# Figure 3D re-analysis: which taxa change after tape stripping, relative to T0-Pre,
# in each age group x site.
#
#   Model (one per age group x site, as in the main Figure 3D panel):
#     ~ timepoints + (1 | subject_id)      reference = T0-Pre
#     MaAsLin3, TSS normalisation, LOG transform (log2), BH correction.
#   Taxa: same pre-filter as the original LME, within each group
#     (blanks removed; mean relative abundance > 0.1 % and non-zero in > 50 samples).
#   Significant: abundance model, q < 0.05 (MaAsLin3 corrects across all taxa and
#     time points of a group). Prevalence-model results are saved but not plotted.
#   Plot: same layout as the main Figure 3D (original Figure 3D script): taxa x
#     time point, only significant cells filled, rows split into Early/Emergent,
#     Transient and Final with the same rules.
#
# Run from the project root. Needs the Bioconductor package maaslin3.
# Nothing existing is modified; outputs go to scripts/revision/fig3D_maaslin3_results/
# and figppts/.
# ------------------------------------------------------------------------------
rm(list = ls())

pkgs <- c("tidyverse", "here", "ggh4x", "cowplot", "rvg", "officer")
for (p in pkgs) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
if (!requireNamespace("maaslin3", quietly = TRUE)) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install("maaslin3")
}
suppressPackageStartupMessages({ library(tidyverse); library(here); library(maaslin3) })
select <- dplyr::select; filter <- dplyr::filter

set.seed(100)
Q_CUT <- 0.05

# Sign of the plotted value:
#    1 = time point minus T0-Pre (blue = higher than before tape stripping)
#   -1 = T0-Pre minus time point (the convention of the Figure 3D LME panel)
SIGN <- 1

out_dir <- here("scripts", "revision", "fig3D_maaslin3_results")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
figsfoldername <- "figs"
editablepptfname <- "figppts"
for (d in c(figsfoldername, editablepptfname)) dir.create(here(d), showWarnings = FALSE)
source(here("scripts", "fig_plot.R"))   # makeedtiableppt()

tp_levels <- c("T0-Pre", "T0-Post", "T1", "T2", "T3", "T4")
tp_labels <- c("T0-Post" = "T0-Post", "T1" = "6h", "T2" = "24h", "T3" = "48h", "T4" = "72h")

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

# ---- One MaAsLin3 model per age group x site ------------------------------------
groups <- expand_grid(age_g = c("Old", "Young"), side = c("Dorsal", "Ventral"))

run_group <- function(age, site) {
  md <- meta %>% filter(age_g == age, side == site) %>% column_to_rownames("library_id")

  # samples in rows, matched to the metadata by library ID (not by position)
  ab <- as.data.frame(t(taxa[, rownames(md)]))
  stopifnot(identical(rownames(ab), rownames(md)))

  # same taxon filter as the original LME
  keep <- colMeans(ab) > 0.1 & colSums(ab != 0) > 50
  ab <- ab[, keep, drop = FALSE]

  # MaAsLin3 can rewrite feature names, so use plain IDs and map back afterwards
  ids <- tibble(feature = sprintf("taxon_%03d", seq_len(ncol(ab))), organism = colnames(ab))
  colnames(ab) <- ids$feature

  run_dir <- file.path(out_dir, paste(age, site, sep = "_"))
  maaslin3(
    input_data = ab, input_metadata = md, output = run_dir,
    formula = "~ timepoints + (1 | subject_id)",
    reference = c("timepoints,T0-Pre"),
    normalization = "TSS", transform = "LOG",
    min_prevalence = 0, max_significance = Q_CUT, correction = "BH",
    plot_summary_plot = FALSE, plot_associations = FALSE, verbosity = "WARN"
  )

  read.delim(file.path(run_dir, "all_results.tsv"), check.names = FALSE) %>%
    left_join(ids, by = "feature") %>%
    mutate(age_g = age, side = site, n_taxa_tested = ncol(ab))
}

res_all <- map2_dfr(groups$age_g, groups$side, run_group)
write.csv(res_all, file.path(out_dir, "maaslin3_all_results.csv"), row.names = FALSE)

# ---- Significant changes (abundance model) --------------------------------------
sig <- res_all %>%
  filter(model == "abundance", metadata == "timepoints", !is.na(qval_individual),
         qval_individual < Q_CUT) %>%
  transmute(age_g, side, organism, timepoint = value, coef, stderr,
            pval = pval_individual, qval = qval_individual,
            estimate = SIGN * coef,
            taxa_short = str_replace(organism, "^([A-Za-z])[a-z]+_", "\\1. ") %>%
              str_replace_all("_", " "),
            contrast_renamed = factor(tp_labels[timepoint], levels = tp_labels))

# Same categories as the main Figure 3D panel
categories <- sig %>%
  group_by(organism, taxa_short, age_g, side) %>%
  summarise(tp = list(unique(timepoint)), .groups = "drop") %>%
  filter(!map_lgl(tp, ~ length(.x) == 1 && .x == "T4")) %>%   # only 72 h: not shown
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
  inner_join(categories %>% select(organism, age_g, side, category),
             by = c("organism", "age_g", "side"))

write.csv(sig %>% select(-taxa_short, -contrast_renamed),
          file.path(out_dir, "significant_changes.csv"), row.names = FALSE)
write.csv(categories, file.path(out_dir, "taxa_categories.csv"), row.names = FALSE)

# ---- Summary ------------------------------------------------------------------
summary_tab <- res_all %>%
  distinct(age_g, side, n_taxa_tested) %>%
  left_join(sig %>% group_by(age_g, side) %>% summarise(n_taxa_significant = n_distinct(organism),
                                                         .groups = "drop"),
            by = c("age_g", "side")) %>%
  mutate(n_taxa_significant = replace_na(n_taxa_significant, 0))
print(summary_tab)
write.csv(summary_tab, file.path(out_dir, "summary_per_group.csv"), row.names = FALSE)

# Taxa significant in more than one group
shared <- sig %>%
  distinct(organism, age_g, side) %>%
  mutate(group = paste(age_g, side)) %>%
  group_by(organism) %>%
  summarise(n_groups = n(), groups = paste(group, collapse = "; "), .groups = "drop") %>%
  filter(n_groups > 1) %>%
  arrange(desc(n_groups))
print(shared)
write.csv(shared, file.path(out_dir, "taxa_shared_between_groups.csv"), row.names = FALSE)

# ---- Comparison with earlier results -------------------------------------------
# (a) taxa named for Figure 3D in the manuscript text (Results, microbiome section)
manuscript_taxa <- tribble(
  ~organism,                              ~manuscript_text,
  "Cutibacterium_acnes",                  "Old, both sites",
  "Staphylococcus_epidermidis",           "Old, both sites",
  "Staphylococcus_aureus",                "Old, both sites; shared across age groups",
  "Micrococcus_luteus",                   "Old and Young, both sites; shared across age groups",
  "Paracoccus_sanguinis",                 "Old, both sites",
  "Staphylococcus_capitis",               "Young, both sites; shared across age groups",
  "Corynebacterium_tuberculostearicum",   "Young, both sites",
  "Xanthomonas_campestris",               "Young, both sites",
  "Moraxella_osloensis",                  "Young, both sites; shared across age groups"
)

new_hits <- sig %>%
  group_by(organism) %>%
  summarise(maaslin3_groups = paste(unique(paste(age_g, side)), collapse = "; "), .groups = "drop")

# (b) LME with the rows matched (results/lme_model_results.RData), same q < 0.05 rule
#     as the LME analysis (BH across the five contrasts of each taxon)
lme_file <- here("results", "lme_model_results.RData")
lme_hits <- tibble(organism = character(), lme_matched_groups = character())
if (file.exists(lme_file)) {
  lme_env <- new.env()
  load(lme_file, envir = lme_env)
  lme_tabs <- list("Old Dorsal" = "od_lme.log", "Old Ventral" = "ov_lme.log",
                   "Young Dorsal" = "yd_lme.log", "Young Ventral" = "yv_lme.log")
  lme_hits <- imap_dfr(lme_tabs, function(obj, grp) {
    if (!exists(obj, envir = lme_env)) return(NULL)
    get(obj, envir = lme_env) %>%
      filter(contrast %in% lme_env$needed_pretime) %>%
      group_by(organism) %>%
      mutate(p.adjusted = p.adjust(p.value, method = "fdr")) %>%
      ungroup() %>%
      filter(p.adjusted < Q_CUT) %>%
      distinct(organism) %>%
      mutate(group = grp)
  }) %>%
    group_by(organism) %>%
    summarise(lme_matched_groups = paste(group, collapse = "; "), .groups = "drop")
}

comparison <- manuscript_taxa %>%
  full_join(new_hits, by = "organism") %>%
  full_join(lme_hits, by = "organism") %>%
  mutate(across(c(maaslin3_groups, lme_matched_groups), ~ replace_na(.x, "-")),
         manuscript_text = replace_na(manuscript_text, "-")) %>%
  arrange(manuscript_text == "-", organism)
print(comparison, n = Inf)
write.csv(comparison, file.path(out_dir, "comparison_with_lme.csv"), row.names = FALSE)

# ---- Figure 3D (same layout as the main Figure 3D panel) ------------------------------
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
    scale_x_discrete(drop = FALSE) +
    scale_fill_gradient2(low = "#67001f", mid = "white", high = "#053061",
                         midpoint = 0, na.value = "grey90",
                         limits = c(-manual_limit, manual_limit),
                         name = if (SIGN == 1) "log2 change\nvs T0-Pre" else "log2 change\nT0-Pre minus time point") +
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

# Legend on its own, for the figure
legend_plot <- cowplot::get_legend(od + theme(legend.position = "bottom"))

ggsave(file.path(out_dir, "fig3D_maaslin3.png"), all_plot, width = 16, height = 7, dpi = 300, bg = "white")
makeedtiableppt(all_plot, "fig3D_maaslin3_all.pptx", width = 13, height = 4.5)
makeedtiableppt(old_plot, "fig3D_maaslin3_old.pptx", width = 6, height = 5)
makeedtiableppt(young_plot, "fig3D_maaslin3_young.pptx", width = 6.2, height = 5)
if (!is.null(legend_plot)) {
  makeedtiableppt(cowplot::ggdraw(legend_plot), "fig3D_maaslin3_legend.pptx", width = 4, height = 1.5)
}

message("Done. Results: ", out_dir, " | slides: ", here(editablepptfname))
all_plot
