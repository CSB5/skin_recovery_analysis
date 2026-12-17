# aux_baseline_plot.R ----------------------------------------------------------
# Shared by figure1.Rmd and figure3.Rmd: group comparisons and the
# violin + boxplot used for the baseline panels.
# ------------------------------------------------------------------------------

# Pairwise comparisons: age within side, side within age, and cross comparisons
comparisons <- list(
  c("Old_Dorsal", "Young_Dorsal"), # age effect within Dorsal
  c("Old_Ventral", "Young_Ventral"), # age effect within Ventral
  c("Old_Dorsal", "Old_Ventral"), # side effect within Old
  c("Young_Dorsal", "Young_Ventral"), # side effect within Young
  c("Old_Dorsal", "Young_Ventral"), # cross age x side
  c("Young_Dorsal", "Old_Ventral") # cross age x side
)

# Wilcoxon tests for a list of group comparisons.
# Within an age group (Dorsal vs Ventral of the same people): paired Wilcoxon
# signed-rank test, matched on pair_by and using complete pairs only.
# Between age groups (different people): Wilcoxon rank-sum test.
# df needs the columns Group, value and the pair_by columns.
compare_groups <- function(df, comparisons, pair_by = "subject_id") {
  purrr::map_dfr(comparisons, function(cc) {
    g1 <- cc[1]
    g2 <- cc[2]
    a <- df %>% filter(Group == g1)
    b <- df %>% filter(Group == g2)

    paired <- sub("_.*", "", g1) == sub("_.*", "", g2)

    if (paired) {
      m <- inner_join(
        a %>% select(all_of(pair_by), x = value),
        b %>% select(all_of(pair_by), y = value),
        by = pair_by
      ) %>%
        filter(!is.na(x), !is.na(y))
      x <- m$x
      y <- m$y
    } else {
      x <- a$value[!is.na(a$value)]
      y <- b$value[!is.na(b$value)]
    }

    res <- wilcox.test(x, y, paired = paired)

    tibble(
      .y. = "value",
      group1 = g1,
      group2 = g2,
      test = if (paired) "Paired Wilcoxon" else "Wilcoxon rank-sum",
      n1 = length(x),
      n2 = length(y),
      statistic = unname(res$statistic),
      p = res$p.value
    )
  })
}

# Violin + boxplot for one variable with the significant comparisons drawn as
# brackets. All four groups share one panel so that brackets can join groups of
# different age; the age group is written under the side labels.
#
# show_comparisons chooses which kinds of comparison are drawn:
#   "side"  Dorsal vs Ventral within an age group
#   "age"   Old vs Young within a side
#   "cross" Old Dorsal vs Young Ventral, Young Dorsal vs Old Ventral
# Non-significant comparisons are never drawn; all of them stay in the tables.
generate_plot <- function(stat.test,
                          mdf_mean_com,
                          agegcol,
                          variable_name = "Elasticity",
                          show_comparisons = c("side", "age")) {
  group_levels <- c("Old_Dorsal", "Old_Ventral", "Young_Dorsal", "Young_Ventral")

  # 1. Data for this variable
  plot_df <- mdf_mean_com %>%
    filter(variable == variable_name) %>%
    mutate(Group = factor(as.character(Group), levels = group_levels))

  # 2. Significant comparisons and their bracket heights
  age_of <- function(g) sub("_.*", "", g)
  side_of <- function(g) sub(".*_", "", g)

  y_max <- max(plot_df$value, na.rm = TRUE)
  y_step <- 0.10 * diff(range(plot_df$value, na.rm = TRUE))

  stat_df <- stat.test %>%
    ungroup() %>%
    filter(variable == variable_name) %>%
    mutate(
      type = case_when(
        age_of(group1) == age_of(group2) ~ "side",
        side_of(group1) == side_of(group2) ~ "age",
        TRUE ~ "cross"
      )
    ) %>%
    filter(type %in% show_comparisons, p.adj.signif != "ns") %>%
    select(group1, group2, p.adj, p.adj.signif, type) %>%
    arrange(factor(type, levels = c("side", "age", "cross"))) %>%
    mutate(y.position = y_max + y_step * (row_number() + 0.5))

  # 3. Plot
  els_plot <- ggplot(plot_df, aes(x = Group, y = value, fill = age_group)) +
    geom_violin(trim = FALSE) +
    geom_boxplot(width = 0.25) +
    xlab("") +
    ylab("Value") +
    scale_y_continuous(
      expand = expansion(mult = c(0.05, 0.1)),
      breaks = scales::pretty_breaks(n = 5)
    ) +
    scale_fill_manual(values = agegcol) +
    scale_x_discrete(
      drop = FALSE,
      labels = c(
        "Old_Dorsal" = "Dorsal",
        "Old_Ventral" = "Ventral",
        "Young_Dorsal" = "Dorsal",
        "Young_Ventral" = "Ventral"
      )
    ) +
    # Divider between the age groups and age labels under the side labels
    geom_vline(xintercept = 2.5, linetype = "dotted", colour = "grey60") +
    annotate(
      "text",
      x = c(1.5, 3.5), y = -Inf, label = c("Old", "Young"),
      vjust = 3.2, size = 4.5, fontface = "bold"
    ) +
    coord_cartesian(clip = "off") +
    facet_wrap(~variable) +
    theme_classic() +
    theme(
      strip.text = element_text(size = 12, face = "bold"),
      axis.title = element_text(size = 12),
      axis.text = element_text(size = 12),
      legend.title = element_text(size = 14),
      legend.text = element_text(size = 14),
      legend.position = "none",
      plot.margin = margin(5.5, 5.5, 22, 5.5)
    )

  if (nrow(stat_df) > 0) {
    els_plot <- els_plot +
      stat_pvalue_manual(
        stat_df,
        label = "p.adj.signif",
        y.position = "y.position",
        tip.length = 0.01,
        inherit.aes = FALSE
      )
  }

  els_plot
}
