# r5_kitome_figures.R -----------------------------------------------------------
# Reproduces all figures and tables of the Supplementary Note on negative controls
# and kitome removal:
#   Figure 1  non-human reads, species richness (all / kitome removed), kitome share
#   Figure 2  read counts and kitome share, panels A-F (3 + 3)
#   Figure 3  library DNA concentration and kitome share
#   Tables    summary statistics, top kitome genera, kitome species list
# Reads data/ only; writes to scripts/revision/kitome_results/.
#
# Definitions
#   kitome species   present in the raw Bracken profile, absent from the filtered
#                    profile, host excluded, and with reads in at least one of the
#                    444 libraries (253 species, 18 genera; matches all_kitomes.csv)
#   kitome share     kitome species as % of the non-human species profile
#   richness (all)   non-human species with abundance > 0 in the raw profile
#   richness (kitome removed)   species with abundance > 0 in the filtered profile
#   negative control library without a body site (side is NA)
# Rebuilt on 16 Dec 2026 (the first version was on the Windows computer).
# ------------------------------------------------------------------------------
rm(list=ls())
pacman::p_load(tidyverse, here, patchwork, conflicted)
conflicted::conflict_prefer_all("dplyr", quiet = TRUE)
res_dir <- here("scripts", "revision", "kitome_results")
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

load(here("data", "taxa_lvmh_all.RData"))   # tax.s.profile.bracken, tax.s.profile.bracken.fil.renorm
load(here("data", "metadata_final.Rdata"))  # metadata_all_final

# ---- Per-library table -----------------------------------------------------------
meta <- metadata_all_final %>% ungroup() %>%
  mutate(
    group = factor(ifelse(is.na(side), "Negative control", "Skin sample"),
                   levels = c("Negative control", "Skin sample")),
    conc = as.numeric(conc_ng_u_l),
    total_qc_reads = as.numeric(after_filtering) * 1e6,   # reads after QC filtering
    nonhuman_reads = as.numeric(microbial_reads) * 1e6,   # microbial (non-human) reads
    human_reads = as.numeric(human_reads),
    pct_microbial = 100 * nonhuman_reads / (nonhuman_reads + human_reads)
  )

raw <- tax.s.profile.bracken[, meta$library_id]
fil <- tax.s.profile.bracken.fil.renorm[, meta$library_id]
kitome   <- setdiff(rownames(tax.s.profile.bracken), c(rownames(tax.s.profile.bracken.fil.renorm), "Homo_sapiens"))
# species dropped only because they are absent from all 444 libraries (zero rows removed upstream) are not kitome
kitome   <- kitome[rowSums(raw[kitome, ]) > 0]
nonhuman <- setdiff(rownames(raw), "Homo_sapiens")

meta$kitome_share  <- 100 * colSums(raw[kitome, ]) / colSums(raw[nonhuman, ])
meta$richness_all  <- colSums(raw[nonhuman, ] > 0)
meta$richness_filt <- colSums(fil > 0)
meta$nonhuman_M    <- meta$nonhuman_reads / 1e6

cat("Kitome species:", length(kitome), " genera:", n_distinct(sub("_.*", "", kitome)), "\n")

# ---- Statistics -------------------------------------------------------------------
wp <- function(var) wilcox.test(meta[[var]] ~ meta$group, exact = FALSE)$p.value
fmt_p <- function(p) ifelse(p < 0.001, "p < 0.001", sprintf("p = %.2f", p))
vars <- c("total_qc_reads", "nonhuman_reads", "human_reads", "pct_microbial",
          "richness_all", "richness_filt", "kitome_share", "conc")
stats_tab <- map_dfr(vars, function(v) {
  tibble(variable = v,
         control_median = median(meta[[v]][meta$group == "Negative control"], na.rm = TRUE),
         skin_median = median(meta[[v]][meta$group == "Skin sample"], na.rm = TRUE),
         p_wilcoxon = wp(v))
})
write.csv(stats_tab, file.path(res_dir, "summary_statistics.csv"), row.names = FALSE)
print(stats_tab)

# ---- Style -----------------------------------------------------------------------
cols <- c("Negative control" = "#E8873B", "Skin sample" = "#3C7FA5")
base <- theme_classic(base_size = 10) + theme(panel.grid.major.y = element_line(colour = "grey90"),
                                              plot.title = element_text(size = 9, face = "bold", hjust = 0.5, lineheight = 0.95))

box_panel <- function(y, ylab, title = NULL, ptxt = NULL, log = FALSE, tag = NULL) {
  p <- ggplot(meta, aes(group, .data[[y]], fill = group, colour = group)) +
    geom_boxplot(alpha = 0.45, colour = "grey30", outlier.shape = NA, width = 0.6) +
    geom_jitter(width = 0.18, size = 0.7, alpha = 0.55, stroke = 0) +
    scale_x_discrete(labels = c("Control\n(n=12)", "Skin\n(n=432)")) +
    scale_fill_manual(values = cols) + scale_colour_manual(values = cols) +
    labs(x = NULL, y = ylab, title = title, tag = tag) +
    base + theme(legend.position = "none")
  if (log) p <- p + scale_y_log10() else p <- p + scale_y_continuous(expand = expansion(mult = c(0.02, 0.15)))  # headroom for p label
  if (!is.null(ptxt)) p <- p + annotate("text", x = 1.5, y = Inf, vjust = 1.5, size = 3, label = ptxt)
  p
}

# ---- Figure 1 --------------------------------------------------------------------
fig1 <- box_panel("nonhuman_M", "Non-human reads (millions)", "Non-human reads", fmt_p(wp("nonhuman_reads"))) |
  box_panel("richness_all", "Species richness", "Species richness\n(all species)", fmt_p(wp("richness_all"))) |
  box_panel("richness_filt", "Species richness", "Species richness\n(kitome removed)", fmt_p(wp("richness_filt"))) |
  box_panel("kitome_share", "Kitome share of profile (%)", "Kitome share of profile", fmt_p(wp("kitome_share")))
ggsave(file.path(res_dir, "Figure1_controls_vs_skin.png"), fig1, width = 24, height = 8, units = "cm", dpi = 300)

# ---- Figure 2 --------------------------------------------------------------------
f_dat <- meta %>% group_by(group) %>% summarise(Kitome = median(kitome_share), .groups = "drop") %>%
  mutate(`Non-kitome` = 100 - Kitome) %>%
  pivot_longer(c(Kitome, `Non-kitome`), names_to = "part", values_to = "pct") %>%
  mutate(part = factor(part, levels = c("Non-kitome", "Kitome")))
pF <- ggplot(f_dat, aes(group, pct, fill = part)) +
  geom_col(width = 0.6, colour = "white") +
  geom_text(aes(label = paste0(round(pct), "%")), position = position_stack(vjust = 0.5),
            colour = "white", fontface = "bold", size = 3.5) +
  scale_fill_manual(values = c("Kitome" = "#C0392B", "Non-kitome" = "#B9BEC3"), name = NULL) +
  scale_x_discrete(labels = c("Control\n(n=12)", "Skin\n(n=432)")) +
  labs(x = NULL, y = "% of non-human profile", title = "Kitome vs non-kitome\nshare (median)", tag = "F") +
  base
fig2 <- (box_panel("total_qc_reads", "Reads per library", "Total reads\n(after QC)", log = TRUE, tag = "A") |
         box_panel("nonhuman_reads", "Reads per library", "Microbial\n(non-human) reads", log = TRUE, tag = "B") |
         box_panel("human_reads", "Reads per library", "Human reads", log = TRUE, tag = "C")) /
        (box_panel("pct_microbial", "% microbial reads", "Microbial vs\nhuman reads", tag = "D") |
         box_panel("kitome_share", "Kitome share of\nnon-human profile (%)", "Kitome share of\nmicrobial community", tag = "E") |
         pF)
ggsave(file.path(res_dir, "Figure2_read_counts_and_kitome.png"), fig2, width = 24, height = 18, units = "cm", dpi = 300)

# ---- Figure 3 --------------------------------------------------------------------
rho_all  <- cor.test(meta$conc, meta$kitome_share, method = "spearman", exact = FALSE)
skin     <- filter(meta, group == "Skin sample")
rho_skin <- cor.test(skin$conc, skin$kitome_share, method = "spearman", exact = FALSE)
cat(sprintf("Spearman rho all = %.2f (p = %.2g); skin only = %.2f (p = %.2g)\n",
            rho_all$estimate, rho_all$p.value, rho_skin$estimate, rho_skin$p.value))

pA3 <- box_panel("conc", "Library DNA concentration\n(ng/µL, log scale)", log = TRUE, tag = "A")
pB3 <- ggplot(meta %>% arrange(desc(group)), aes(conc, kitome_share, colour = group, size = group, alpha = group)) +
  geom_point(stroke = 0) + scale_x_log10() + scale_y_continuous(limits = c(0, 100)) +
  scale_colour_manual(values = cols, name = NULL) +
  scale_size_manual(values = c("Negative control" = 2.6, "Skin sample" = 1.5), guide = "none") +
  scale_alpha_manual(values = c("Negative control" = 0.95, "Skin sample" = 0.5), guide = "none") +
  annotate("text", x = Inf, y = Inf, hjust = 1.02, vjust = 1.3, size = 3,
           label = sprintf("Spearman \u03C1 = %.2f (all libraries)\n\u03C1 = %.2f (skin samples only)",
                           rho_all$estimate, rho_skin$estimate)) +
  labs(x = "Library DNA concentration (ng/µL, log scale)",
       y = "Kitome share of\nnon-human profile (%)", tag = "B") +
  guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
  base + theme(legend.position = c(0.75, 0.68), legend.background = element_blank())
fig3 <- pA3 + pB3 + plot_layout(widths = c(1, 1.6))
ggsave(file.path(res_dir, "Figure3_conc_vs_kitome_share.png"), fig3, width = 18, height = 8.5, units = "cm", dpi = 300)

write.csv(meta %>% select(library_id, group, conc, total_qc_reads, nonhuman_reads, human_reads, pct_microbial,
                          richness_all, richness_filt, kitome_share),
          file.path(res_dir, "per_library_values.csv"), row.names = FALSE)

# ---- Top kitome genera: mean % of non-human profile, controls vs skin ---------------
gen <- sub("_.*", "", kitome)
share_by_genus <- rowsum(as.matrix(raw[kitome, ]), group = gen) %>%
  sweep(2, colSums(raw[nonhuman, ]), "/") * 100
tab <- tibble(genus = rownames(share_by_genus),
              controls = rowMeans(share_by_genus[, meta$group == "Negative control"]),
              skin     = rowMeans(share_by_genus[, meta$group == "Skin sample"])) %>%
  arrange(desc(controls)) %>% slice_head(n = 10) %>% mutate(across(where(is.numeric), ~ round(., 1)))
write.csv(tab, file.path(res_dir, "kitome_top_genera.csv"), row.names = FALSE)
print(tab)

write.csv(tibble(species = sort(kitome), genus = sub("_.*", "", sort(kitome))),
          file.path(res_dir, "kitome_species_list.csv"), row.names = FALSE)
