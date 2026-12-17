# fig_theme.R ------------------------------------------------------------------
# Colour palettes and the ggplot2 theme used for all figures.
# ------------------------------------------------------------------------------

library(ggplot2)
library(cowplot)

# ---- Colour palettes ---------------------------------------------------------

color.list <- c(
  "#E64B35FF", "#4DBBD5FF", "#00A087FF", "#3C5488FF", "#F39B7FFF", "#8491B4FF",
  "#91D1C2FF", "#B09C85FF", "#FAFD7CFF", "#82491EFF", "#B7E4F9FF", "#FB6467FF",
  "#526E2DFF", "#E762D7FF", "#FAE48BFF", "#A6EEE6FF", "#95CC5EFF"
)

color.list.more <- c(
  "#E5E775", "#D74B86", "#1F77B4", "#E5C77A", "#E64B35FF", "#4DBBD5FF",
  "#EAE9B8", "#64A28D", "#A3E871", "#82491EFF", "#843FE8",
  "#E48DC6", "#A4A165", "#3C5488FF", "#C2E699", "#58E478",
  "#96A5A8", "#DEEBDF",
  "#CFEA3D", "#EAAB30", "#E38D65",
  "#6D6A9A", "#E25249", "#916F76", "#5BECDB", "#A4C49B", "#E54AE1",
  "#4DBF93", "#B0CDE7", "#7AA6E6", "#67C8D9", "#96A5A8", "#D971D7", "#647CDA",
  "#E5C2A6", "#8C5DDF", "#DD9AA5", "#84EBA3", "#DEEBDF", "#BD94E7", "#E5D4E2",
  "#76EA3C", "#CDB4E0", "#A4E9E4", "#98B63C", "#53B2E0", "#AFF0C9",
  "#82491EFF", "#FF7F0E", "#7B4173", "#FAFD7CFF", "#66C2A5", "#FFBB78",
  "#393B79", "#E78AC3", "#A6D854", "#E64B35FF", "#4DBBD5FF", "#00A087FF",
  "#C5B0D5", "#A8DDB5"
)

# Colour-blind friendly palette
color_palette <- c(
  "#1F77B4", "#393B79", "#B5CF6B", "#D62728",
  "#AEC7E8", "#FF7F0E", "#843C39", "#D6616B",
  "#FFBB78", "#2CA02C", "#98DF8A", "#FF9896",
  "#9467BD", "#A6D854", "#8C564B", "#C49C94",
  "#E377C2", "#7ECEFD", "#7F7F7F", "#C7C7C7",
  "#BCBD22", "#DBDB8D", "#17BECF", "#9EDAE5",
  "#637939", "#AED581", "#7B4173",
  "#8C6D31", "#BD9E39",
  "#FF9896", "#C5B0D5", "#A8DDB5",
  "#D9D9D9", "#F7B6D2", "#FDCDAC", "#66C2A5",
  "#FC8D62", "#8DA0CB", "#E78AC3", "#A6D854"
)

# Colours used in the figures
sampletypecol <- c("Dorsal" = "#00A600", "Ventral" = "#F98400") # alt. yellow: #E6E600
agegcol <- c("Young" = "#C05E4F", "Old" = "#009FB3")

# ---- Theme -------------------------------------------------------------------

conflicted::conflicts_prefer(ggplot2::margin)

figtheme <- theme_bw() +
  theme(
    text = element_text(size = 14, face = "bold"),
    axis.title.y = element_text(margin = margin(0, 15, 0, 0)),
    axis.title.x = element_text(margin = margin(15, 0, 0, 0)),
    plot.margin = unit(c(1, 1, 1, 1), "cm"),
    plot.title = element_text(margin = margin(0, 0, 15, 0), hjust = 0.5),
    legend.text = element_text(size = 16)
  )
theme_set(figtheme)

# ---- Font sizes --------------------------------------------------------------

axis_text <- 12
axis_title <- 14
strip_text <- 14
legend_text <- 12
font_label <- 20
pval_size <- 8
