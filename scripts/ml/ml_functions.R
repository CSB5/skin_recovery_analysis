# ml_functions.R ---------------------------------------------------------------
# Helper functions for predicting the 72 h (T4) values of TEWL, hydration and
# SC thickness (Supplementary Figures 16 and 17, Figure 4F).
#
# Two strategies (Supplementary Figure 17):
#   * Combination: rank all features up to T3 with a random forest, then fit
#     every combination (sizes 1-10) of the top 10 features.
#   * Temporal: fit models on every non-empty combination of the four feature
#     categories (microbial, SC, TEWL, hydration), adding time points
#     cumulatively, plus models with a single feature.
# Each model is fitted with linear regression, random forest and gradient
# boosting, on the same 80/20 train/test split (seed 100).
# ------------------------------------------------------------------------------

models_list <- list(
  "Linear Regression" = "lm",
  "Random Forest" = "randomForest",
  "Gradient Boosting" = "gbm"
)

# ---- Feature table -------------------------------------------------------------

# Join the physiology/taxa and alpha-diversity wide tables and drop columns that
# are not used as features
prepare_wide_table <- function(wide_df, wide_df_alpha) {
  wide_df %>%
    left_join(
      wide_df_alpha %>% select(subject_id, side, contains(c("richness", "simpson", "shannon"))),
      by = c("subject_id", "side")
    ) %>%
    select(-contains("diff")) %>%
    select(-contains("time")) %>%
    select(-any_of("X")) %>%
    select(-contains(c("tbv", "so2", "melanin", "epidermis")))
}

# Scale every numeric column to 0-1
min_max_scale <- function(df) {
  df %>% mutate(across(where(is.numeric), ~ (. - min(.)) / (max(.) - min(.))))
}

# Prefix taxa and alpha-diversity columns with "microbial_" (Temporal strategy)
add_microbial_prefix <- function(df) {
  keep <- c("subject_id", "age_g", "side", "tewl", "hydration", "sc", "elasticity")
  is_microbial <- !sapply(names(df), function(col) any(startsWith(col, keep)))
  names(df)[is_microbial] <- paste0("microbial_", names(df)[is_microbial])
  df
}

# ---- Column name helpers --------------------------------------------------------

# Time index from a column name: T0-Pre = -1, T0-Post = 0, Tn = n
get_time_index <- function(col_name) {
  if (grepl("_T0_Pre", col_name, fixed = TRUE)) {
    -1
  } else if (grepl("_T0_Post", col_name, fixed = TRUE)) {
    0
  } else if (grepl(".*_T(\\d+)$", col_name, perl = TRUE)) {
    as.numeric(str_extract(str_extract(col_name, "_T\\d+"), "\\d+"))
  } else {
    NA
  }
}

# Feature category from a column name (Combination strategy)
get_feature_type <- function(feature_name) {
  if (startsWith(feature_name, "sc")) {
    "sc"
  } else if (startsWith(feature_name, "tewl")) {
    "tewl"
  } else if (startsWith(feature_name, "hydration")) {
    "hydration"
  } else {
    "microbial"
  }
}

# Feature category and time point from a column name (Temporal strategy)
get_feature_info <- function(col_name) {
  type <- case_when(
    grepl("tewl_mean", col_name) ~ "tewl",
    grepl("sc_", col_name) ~ "sc",
    grepl("microbial", col_name) ~ "microbial",
    grepl("hydration", col_name) ~ "hydration",
    TRUE ~ "Other"
  )

  if (grepl("_T0_Pre", col_name)) {
    time_point <- "T0_Pre"
    time_index <- -1
  } else if (grepl("_T0_Post", col_name)) {
    time_point <- "T0_Post"
    time_index <- 0
  } else if (grepl(".*_T(\\d+)$", col_name, perl = TRUE)) {
    time_point <- str_extract(col_name, "_T\\d+")
    time_index <- as.numeric(str_extract(time_point, "\\d+"))
  } else {
    time_point <- NA
    time_index <- NA
  }

  list(type = type, time_point = time_point, time_index = time_index)
}

# ---- Combination strategy -------------------------------------------------------

# Test and training MAE of the three model types for one feature set
run_evaluation <- function(features, target, data) {
  set.seed(100)
  in_train <- caret::createDataPartition(y = data[[target]], p = 0.8, list = FALSE)
  train_data <- data[in_train, ]
  test_data <- data[-in_train, ]

  results <- list()
  formula_str <- as.formula(paste(target, "~", paste(features, collapse = " + ")))

  for (model_name in names(models_list)) {
    model_type <- models_list[[model_name]]

    model <- tryCatch(
      {
        if (model_type == "lm") {
          lm(formula_str, data = train_data)
        } else if (model_type == "randomForest") {
          randomForest::randomForest(formula_str, data = train_data, ntree = 500)
        } else {
          gbm::gbm(
            formula_str,
            data = train_data, distribution = "gaussian",
            n.trees = 1000, interaction.depth = 4, verbose = FALSE
          )
        }
      },
      error = function(e) {
        warning(paste("Model failed for", model_name, ":", e$message))
        NULL
      }
    )

    if (!is.null(model)) {
      results[[paste0(model_name, "_test")]] <-
        mean(abs(test_data[[target]] - predict(model, newdata = test_data)), na.rm = TRUE)
      results[[paste0(model_name, "_train")]] <-
        mean(abs(train_data[[target]] - predict(model, newdata = train_data)), na.rm = TRUE)
    } else {
      results[[paste0(model_name, "_test")]] <- NA
      results[[paste0(model_name, "_train")]] <- NA
    }
  }
  results
}

# Rank features up to T3 by random-forest importance, then fit every combination
# of the top 10
run_combination_analysis <- function(target, data, feature_type_patterns, n_top = 10) {
  # Candidate features: matching columns measured before T4
  candidates <- unique(unlist(lapply(feature_type_patterns, function(p) grep(p, names(data), value = TRUE))))
  candidates <- candidates[sapply(candidates, function(col) {
    t_idx <- get_time_index(col)
    !is.na(t_idx) && t_idx < 4
  })]
  candidates <- setdiff(candidates, "subject_id")

  # Feature ranking (seed as at the start of the original per-parameter runs)
  set.seed(100)
  rf_full_model <- randomForest::randomForest(
    as.formula(paste(target, "~", paste(candidates, collapse = " + "))),
    data = data,
    ntree = 500,
    importance = TRUE
  )
  importance_df <- as.data.frame(randomForest::importance(rf_full_model, type = 2))
  importance_df$Feature <- rownames(importance_df)
  importance_df <- importance_df[order(-importance_df$IncNodePurity), ]
  top_features <- head(importance_df$Feature, n_top)

  # Best subset selection
  all_combs <- unlist(
    lapply(seq_along(top_features), function(k) combn(top_features, k, simplify = FALSE)),
    recursive = FALSE
  )

  results <- map_dfr(seq_along(all_combs), function(i) {
    features <- all_combs[[i]]
    res <- run_evaluation(features, target, data)
    map_dfr(names(models_list), function(model_name) {
      tibble(
        Model = model_name,
        MAE_test = res[[paste0(model_name, "_test")]],
        MAE_train = res[[paste0(model_name, "_train")]],
        Features_string = paste(features, collapse = " + "),
        Num_Features = length(features),
        Combination_ID = paste0("combo", i),
        Feature_Combination_Type = paste(sort(unique(sapply(features, get_feature_type))), collapse = " + ")
      )
    })
  }) %>%
    mutate(overfit_risk = ifelse(MAE_test - MAE_train > 0.1, "Y", "N"))

  list(results = results, top_features = head(importance_df, n_top))
}

# ---- Temporal strategy ----------------------------------------------------------

# Cumulative models for every combination of feature categories, plus models
# with a single feature
run_temporal_analysis <- function(target, data) {
  all_features <- setdiff(names(data), c("subject_id", target))
  feature_info_df <- tibble(
    Feature = all_features,
    Type = sapply(all_features, function(x) get_feature_info(x)$type),
    Time_Point = sapply(all_features, function(x) get_feature_info(x)$time_point)
  ) %>%
    filter(!is.na(Time_Point))

  ordered_time_points <- unique(feature_info_df$Time_Point)

  # All 15 non-empty combinations of the four categories
  feature_types <- c("tewl", "sc", "microbial", "hydration")
  category_sets <- unlist(
    lapply(seq_along(feature_types), function(k) combn(feature_types, k, simplify = FALSE)),
    recursive = FALSE
  )
  names(category_sets) <- sapply(category_sets, function(x) paste(sort(x), collapse = " + "))

  set.seed(100)
  in_train <- caret::createDataPartition(y = data[[target]], p = 0.8, list = FALSE)
  train_data <- data[in_train, ]
  test_data <- data[-in_train, ]

  mae <- function(model, newdata) mean(abs(newdata[[target]] - predict(model, newdata = newdata)))

  # Cumulative: features from the current and all earlier time points
  cumulative <- map_dfr(ordered_time_points, function(current_time_point) {
    map_dfr(names(category_sets), function(set_name) {
      current_features <- feature_info_df %>%
        filter(Time_Point %in% ordered_time_points[1:which(ordered_time_points == current_time_point)]) %>%
        filter(Type %in% category_sets[[set_name]]) %>%
        pull(Feature)
      current_features <- c(current_features, "age_g", "side")
      formula_str <- as.formula(paste(target, "~", paste(current_features, collapse = " + ")))

      map_dfr(c("lm", "randomForest", "gbm"), function(model_type) {
        if (model_type == "lm") {
          set.seed(100)
          model <- lm(formula_str, data = train_data)
        } else if (model_type == "randomForest") {
          set.seed(101)
          model <- randomForest::randomForest(formula_str, data = train_data, ntree = 500)
        } else {
          # Gradient boosting tuned by 5-fold cross-validation on the training set
          set.seed(100)
          seeds <- vector(mode = "list", length = 6)
          for (i in 1:5) seeds[[i]] <- sample.int(1000, 10)
          seeds[[6]] <- sample.int(1000, 1)
          invisible(capture.output(
            model <- caret::train(
              x = train_data %>% select(all_of(current_features)),
              y = train_data[[target]],
              method = "gbm",
              distribution = "gaussian",
              trControl = caret::trainControl(method = "cv", number = 5, verboseIter = FALSE, seeds = seeds),
              tuneGrid = expand.grid(
                n.trees = c(100, 200, 300), interaction.depth = 2,
                shrinkage = 0.01, n.minobsinnode = 10
              ),
              metric = "MAE"
            )
          ))
        }
        tibble(
          Time_Point = current_time_point,
          Feature_Set = set_name,
          Model = model_type,
          MAE = mae(model, test_data),
          MAE_train = mae(model, train_data),
          Num_Features = length(current_features),
          formula = paste(target, "~", paste(current_features, collapse = " + "))
        )
      })
    })
  })

  # Single features
  single_features <- setdiff(names(train_data), c("subject_id", "side", "age_g", target))
  single <- map_dfr(c("lm", "randomForest", "gbm"), function(model_type) {
    map_dfr(single_features, function(feature) {
      formula_str <- as.formula(paste(target, "~", feature))
      if (model_type == "lm") {
        model <- lm(formula_str, data = train_data)
        pred_test <- predict(model, newdata = test_data)
        pred_train <- predict(model, newdata = train_data)
      } else if (model_type == "gbm") {
        model <- gbm::gbm(formula_str, data = train_data, distribution = "gaussian", n.trees = 100, shrinkage = 0.01)
        best_trees <- gbm::gbm.perf(model, method = "OOB", plot.it = FALSE)
        pred_test <- predict(model, newdata = test_data, n.trees = best_trees)
        pred_train <- predict(model, newdata = train_data, n.trees = best_trees)
      } else {
        model <- randomForest::randomForest(formula_str, data = train_data, ntree = 500)
        pred_test <- predict(model, newdata = test_data)
        pred_train <- predict(model, newdata = train_data)
      }
      tibble(
        Time_Point = str_extract(feature, "_T[0-9]+|_t[0-9]+"),
        Feature_Set = feature,
        Model = model_type,
        MAE = mean(abs(test_data[[target]] - pred_test)),
        MAE_train = mean(abs(train_data[[target]] - pred_train)),
        Num_Features = 1,
        formula = paste(target, "~", feature)
      )
    })
  })

  bind_rows(cumulative, single) %>%
    mutate(overfit_risk = ifelse(MAE - MAE_train > 0.1, "Y", "N"))
}

# ---- Selecting and plotting models -----------------------------------------------

# Top 5 models with low overfitting risk (test MAE - training MAE <= 0.1)
top5_models <- function(param, combo, temporal) {
  combo_top <- combo %>%
    arrange(MAE_test) %>%
    filter(overfit_risk == "N") %>%
    head(5) %>%
    transmute(
      method = "Combination",
      label = str_replace(Combination_ID, "combo(\\d+)", "Combo \\1"),
      Model, percentMAE = 100 * MAE_test, Num_Features, features = Features_string
    )

  temporal_top <- temporal %>%
    arrange(MAE) %>%
    filter(overfit_risk == "N") %>%
    head(5) %>%
    transmute(
      method = "Temporal",
      label = paste0(Feature_Set, ": ", str_remove(Time_Point, "_")),
      Model, percentMAE = 100 * MAE, Num_Features, features = formula
    )

  bind_rows(combo_top, temporal_top) %>%
    mutate(
      param = param,
      Method = case_when(
        grepl("random", Model, ignore.case = TRUE) ~ "Random Forest",
        grepl("^l", Model, ignore.case = TRUE) ~ "Linear Model",
        TRUE ~ "Gradient Boosting"
      ),
      Num_Features = as.factor(Num_Features),
      method = factor(method, levels = c("Combination", "Temporal"))
    )
}

# Bar plot of the top 5 models (Supplementary Figure 16)
plot_top5 <- function(top5, title, fill_colours) {
  ggplot(top5, aes(y = label, x = percentMAE, fill = Num_Features)) +
    ggpattern::geom_bar_pattern(
      aes(pattern = Method),
      stat = "identity",
      position = "dodge",
      width = 0.3, linewidth = 0.65, color = "black",
      pattern_fill = "white",
      pattern_spacing = 0.025,
      pattern_density = 0.25,
      pattern_angle = 90
    ) +
    ggpattern::scale_pattern_manual(values = c(
      "Gradient Boosting" = "stripe",
      "Linear Model" = "circle",
      "Random Forest" = "none"
    )) +
    scale_fill_manual(values = fill_colours) +
    theme_bw() +
    theme(
      legend.text = element_text(size = 14),
      legend.title = element_text(face = "bold", size = 16),
      axis.text = element_text(size = 14),
      strip.text = element_text(size = 14),
      plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
      axis.title = element_text(size = 14)
    ) +
    scale_x_continuous(breaks = scales::pretty_breaks(n = 6)) +
    ggtitle(title) +
    ylab("") +
    xlab("Mean Absolute Error (MAE) %") +
    facet_wrap(~method, scales = "free") +
    geom_text(
      aes(label = round(percentMAE, 2)),
      hjust = 1, vjust = -1.25, size = 5, color = "black"
    ) +
    coord_cartesian(clip = "off")
}
