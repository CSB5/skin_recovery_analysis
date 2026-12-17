# aux_recovery_physio.R --------------------------------------------------------
# Functions for the physiological recovery analysis (Figure 2).
#
#   plot_recovery_box()  fold-change boxplots, paired Wilcoxon tests (recovery)
#                        and Wilcoxon rank-sum tests between age groups
#   get_no_diff()        parameter-specific recovery rule for one fold change
#   compute_recovery()   per-subject recovery status and recovery time
#   pca_physio_plot()    PCA biplot of the fold-change parameters
# ------------------------------------------------------------------------------

library(dplyr)
library(tidyr)
library(ggplot2)
library(rstatix)

# ---- plot_recovery_box() -----------------------------------------------------
# data            data frame with subject_id, side, age_group, time_points_to_plot
# nts, ts         unquoted columns: non-tape-stripped site and tape-stripped site values
# param_name      label shown on the facet strip
# age_cols        named colour vector for age groups
# baseline_time   time point used as baseline ("baseline" comparison only)
# band            tolerance band around fold change = 1
# breaknum        approximate number of y-axis breaks
# comparison_type "baseline": tape-stripped site vs. its own T0 value
#                 "nts":      tape-stripped site vs. non-tape-stripped site at each time point
# Returns a list: plot, data, recovery_stats, age_stats, band_summary, overall_band

plot_recovery_box <- function(data,
                              nts,
                              ts,
                              param_name = "Parameter",
                              age_cols,
                              baseline_time = "T0",
                              band = c(0.9, 1.1),
                              breaknum = 5,
                              comparison_type = c("baseline", "nts")) {
  comparison_type <- match.arg(comparison_type)

  lower_band <- band[1]
  upper_band <- band[2]

  # Largest value that is not an outlier (used to place significance labels)
  max_no_outliers <- function(x) {
    q1 <- quantile(x, 0.25, na.rm = TRUE)
    q3 <- quantile(x, 0.75, na.rm = TRUE)
    iqr <- q3 - q1
    upper <- q3 + 1.5 * iqr
    max(x[x <= upper], na.rm = TRUE)
  }

  # ---- Long data, fold change and label positions ----------------------------
  if (comparison_type == "nts") {
    df_long <- data %>%
      select(subject_id, side, age_group, time_points_to_plot, {{ nts }}, {{ ts }}) %>%
      pivot_longer(
        cols = c({{ nts }}, {{ ts }}),
        names_to = "condition",
        values_to = "value"
      )

    df_ratio <- data %>%
      select(subject_id, side, age_group, time_points_to_plot, {{ nts }}, {{ ts }}) %>%
      group_by(subject_id, side, age_group) %>%
      ungroup() %>%
      mutate(value = {{ ts }} / {{ nts }})

    max_vals <- df_ratio %>%
      group_by(side) %>%
      summarise(
        y_recovery = max_no_outliers(value) * 1.12,
        y_age = max_no_outliers(value) * 1.05
      )
  } else if (comparison_type == "baseline") {
    df_long <- data %>%
      group_by(subject_id, side, age_group) %>%
      mutate(baseline = {{ nts }}[time_points_to_plot == baseline_time][1]) %>%
      ungroup() %>%
      select(subject_id, side, age_group, time_points_to_plot, baseline, {{ ts }}) %>%
      pivot_longer(
        cols = c(baseline, {{ ts }}),
        names_to = "condition",
        values_to = "value"
      )

    df_ratio <- data %>%
      group_by(subject_id, side, age_group) %>%
      mutate(baseline = {{ nts }}[time_points_to_plot == baseline_time][1]) %>%
      ungroup() %>%
      mutate(value = {{ ts }} / baseline)

    max_vals <- df_ratio %>%
      group_by(side) %>%
      summarise(
        y_recovery = max_no_outliers(value) * 1.12,
        y_age = max_no_outliers(value) * 1.05
      )
  }

  # ---- Recovery statistics (paired Wilcoxon, FDR-adjusted) -------------------
  recovery_stats <- df_long %>%
    group_by(side, age_group, time_points_to_plot) %>%
    wilcox_test(value ~ condition, paired = TRUE) %>%
    group_by(side) %>%
    mutate(
      p.adj = p.adjust(p, method = "fdr"),
      sig_recovery = case_when(
        p.adj < 0.001 ~ "***",
        p.adj < 0.01 ~ "**",
        p.adj < 0.05 ~ "*",
        p < 0.05 ~ "*^",
        TRUE ~ ""
      ),
      comparison = comparison_type
    ) %>%
    left_join(max_vals, by = "side")

  # ---- Age group comparison (Wilcoxon rank-sum test, FDR-adjusted) ------------
  age_stats <- df_ratio %>%
    group_by(side, time_points_to_plot) %>%
    wilcox_test(value ~ age_group) %>%
    group_by(side) %>%
    mutate(
      p.adj = p.adjust(p, method = "fdr"),
      sig_age = case_when(
        p.adj < 0.001 ~ "###",
        p.adj < 0.01 ~ "##",
        p.adj < 0.05 ~ "#",
        p < 0.05 ~ "#^",
        TRUE ~ ""
      )
    ) %>%
    left_join(max_vals, by = "side")

  # ---- Fraction of samples inside the tolerance band -------------------------
  band_summary <- df_ratio %>%
    mutate(within_band = value >= lower_band & value <= upper_band) %>%
    group_by(side, age_group, time_points_to_plot) %>%
    summarise(
      median_fold_change = round(median(value, na.rm = TRUE), 3),
      percent_within_band = round(mean(within_band) * 100, 1),
      n_samples = n(),
      .groups = "drop"
    )

  overall_band <- df_ratio %>%
    mutate(within_band = value >= lower_band & value <= upper_band) %>%
    summarise(
      overall_percent_within_band = round(mean(within_band) * 100, 1),
      total_samples = n()
    )

  # ---- Median trajectory -----------------------------------------------------
  median_df <- df_ratio %>%
    group_by(side, age_group, time_points_to_plot) %>%
    summarise(
      median_value = median(value, na.rm = TRUE),
      .groups = "drop"
    )

  # ---- Plot ------------------------------------------------------------------
  df_ratio$paramname <- param_name

  p <- ggplot(
    df_ratio,
    aes(x = time_points_to_plot, y = value, color = age_group)
  ) +
    geom_rect(
      aes(xmin = -Inf, xmax = Inf, ymin = lower_band, ymax = upper_band),
      fill = "grey80",
      alpha = 0.3,
      inherit.aes = FALSE
    ) +
    geom_boxplot(width = 0.9, outliers = FALSE, alpha = 0.95) +
    geom_point(position = position_jitterdodge()) +
    facet_grid(paramname ~ side) +
    geom_text(
      data = age_stats,
      aes(x = time_points_to_plot, y = y_age, label = sig_age),
      size = 4,
      color = "black",
      inherit.aes = FALSE
    ) +
    geom_hline(yintercept = 1, linetype = "dashed", color = "gray30") +
    geom_line(
      data = median_df,
      aes(y = median_value, group = age_group, color = age_group),
      linewidth = 1
    ) +
    scale_fill_manual(values = age_cols) +
    scale_color_manual(values = age_cols) +
    labs(x = "", y = "", title = "") +
    theme_bw() +
    theme(
      strip.text = element_text(size = 12, face = "bold"),
      axis.title = element_text(size = 12),
      axis.text = element_text(size = 12),
      legend.position = "none"
    ) +
    scale_x_discrete(
      labels = c("T0" = "0h", "T1" = "6h", "T2" = "24h", "T3" = "48h", "T4" = "72h")
    ) +
    scale_y_continuous(breaks = scales::breaks_extended(n = breaknum))

  # ---- Print summaries -------------------------------------------------------
  cat("\nComparison type:", comparison_type, "\n")
  cat("Baseline tolerance band:", lower_band, "-", upper_band, "\n\n")

  cat("Recovery statistics:\n")
  print(recovery_stats)

  cat("\nAge group comparison:\n")
  print(age_stats)

  cat("\nBand summary:\n")
  print(band_summary)

  cat("\nOverall percent within band:\n")
  print(overall_band)

  list(
    plot = p,
    data = df_ratio,
    recovery_stats = recovery_stats,
    age_stats = age_stats,
    band_summary = band_summary,
    overall_band = overall_band
  )
}

# ---- get_no_diff() -----------------------------------------------------------
# TRUE when a fold change counts as recovered for the given parameter:
#   TEWL, Hydration: fold change <= fc_upper
#   SC:              fold change >= fc_lower

get_no_diff <- function(fold_change, param, fc_upper = 1.1, fc_lower = 0.9) {
  if (param %in% c("TEWL", "Hydration")) {
    return(fold_change <= fc_upper)
  }

  if (param == "SC") {
    return(fold_change >= fc_lower)
  }

  stop("Unknown parameter. Use 'TEWL', 'Hydration', or 'SC'")
}

# ---- compute_recovery() ------------------------------------------------------
# data_df    $data element returned by plot_recovery_box()
# stats_df   $recovery_stats element returned by plot_recovery_box()
# Returns a list: combined_data (per time point), subject_summary (per subject/side)

compute_recovery <- function(data_df,
                             stats_df,
                             time_levels = c("T0", "T1", "T2", "T3", "T4"),
                             param = c("TEWL", "Hydration", "SC"),
                             fc_lower = 0.9,
                             fc_upper = 1.1) {
  param <- match.arg(param)

  # Step 1: individual fold change and parameter-specific threshold
  df_wide <- data_df %>%
    select(subject_id, age_group, side, time_points_to_plot, fold_change = value) %>%
    mutate(
      no_diff = get_no_diff(
        fold_change, param,
        fc_upper = fc_upper,
        fc_lower = fc_lower
      )
    )

  # Step 2: group-level recovery (no significant difference after FDR)
  df_group <- stats_df %>%
    mutate(group_recovered = p.adj >= 0.05) %>%
    select(age_group, side, time_points_to_plot, group_recovered)

  # Step 3: merge individual and group-level results
  df_combined <- df_wide %>%
    left_join(df_group, by = c("age_group", "side", "time_points_to_plot")) %>%
    mutate(
      recovered_tp = no_diff,
      group_recovered = group_recovered,
      group_only_recovery = !no_diff & group_recovered
    )

  # Step 4: order time points
  recovery_df <- df_combined %>%
    mutate(
      time_points_to_plot = factor(time_points_to_plot, levels = time_levels)
    ) %>%
    arrange(subject_id, side, time_points_to_plot)

  # Recovered: recovered at the last time point, or at 2+ consecutive time points
  # Partially recovered: recovered at some time point only
  classify <- function(x) {
    last_rec <- tail(x, 1)
    has_consec <- any(rle(x)$values & rle(x)$lengths >= 2)
    any_rec <- any(x)

    if (last_rec) {
      return("Recovered")
    }
    if (has_consec) {
      return("Recovered")
    }
    if (any_rec) {
      return("Partially recovered")
    }
    "Non-recovered"
  }

  # First time point of a run of 2+ recovered points; else the first recovered point
  get_recovery_time <- function(x, timepoints) {
    r <- rle(x)
    ends <- cumsum(r$lengths)
    starts <- ends - r$lengths + 1

    consec_idx <- which(r$values & r$lengths >= 2)

    if (length(consec_idx) > 0) {
      first_run <- consec_idx[1]
      return(as.character(timepoints[starts[first_run]]))
    }

    if (any(x)) {
      return(as.character(timepoints[which(x)[1]]))
    }

    if (tail(x, 1)) {
      return(as.character(tail(timepoints, 1)))
    }

    NA
  }

  # Step 5: subject-level classification and recovery time
  individual_summary <- recovery_df %>%
    group_by(subject_id, side) %>%
    summarise(
      recovery_status = classify(recovered_tp),
      .groups = "drop"
    )

  df_recovery_time <- recovery_df %>%
    group_by(subject_id, side) %>%
    summarise(
      recovery_time = get_recovery_time(recovered_tp, time_points_to_plot),
      .groups = "drop"
    )

  final_df <- individual_summary %>%
    left_join(df_recovery_time, by = c("subject_id", "side"))

  list(
    combined_data = recovery_df,
    subject_summary = final_df
  )
}

# ---- pca_physio_plot() -------------------------------------------------------
# data_matrix  numeric matrix/data frame of fold changes (one column per parameter)
# metadata     data frame holding the side and age-group columns
# Returns a list: plot, pca, scores, loadings

pca_physio_plot <- function(data_matrix,
                            metadata,
                            side_col,
                            age_col,
                            colman,
                            arrow_scale = 5) {
  pca_result <- prcomp(data_matrix, center = TRUE, scale. = TRUE)

  loadings <- as.data.frame(pca_result$rotation)
  pca_scores <- as.data.frame(pca_result$x)

  df_pca <- data.frame(
    pca_scores,
    side = metadata[[side_col]],
    age_g = metadata[[age_col]]
  )

  p <- ggplot(df_pca, aes(x = PC1, y = PC2, color = age_g)) +
    geom_point(size = 3, alpha = 1, aes(shape = side)) +
    geom_segment(
      data = loadings,
      aes(x = 0, y = 0, xend = PC1 * arrow_scale, yend = PC2 * arrow_scale),
      arrow = arrow(type = "closed", length = unit(0.1, "inches")),
      inherit.aes = FALSE,
      color = "black"
    ) +
    geom_text(
      data = loadings,
      aes(
        x = PC1 * arrow_scale,
        y = PC2 * arrow_scale,
        label = rownames(loadings)
      ),
      inherit.aes = FALSE,
      nudge_x = 0.25,
      nudge_y = 0.25,
      size = 4,
      color = "black"
    ) +
    labs(
      title = "PCA Biplot",
      x = "PC1",
      y = "PC2",
      color = "Age group",
      shape = "Side"
    ) +
    theme(legend.position = "none") +
    scale_color_manual(values = colman)

  list(
    plot = p,
    pca = pca_result,
    scores = df_pca,
    loadings = loadings
  )
}
