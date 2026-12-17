# --- Function to parse column names and get feature type and time point ---
library(doParallel)
conflicted::conflicts_prefer(dplyr::filter)
registerDoSEQ()
set.seed(100)
get_feature_info <- function(col_name) {
  if (grepl("tewl_mean", col_name)) {
    type <- "tewl"
  } else if (grepl("sc_", col_name)) {
    type <- "sc"
  } else if (grepl("microbial", col_name)) {
    type <- "microbial"
  } else if (grepl("hydration", col_name)) {
    type <- "hydration"
  }
  else {
    type <- "Other"
  }
  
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
  
  return(list(type = type, time_point = time_point, time_index = time_index))
}


run_target_analysis <- function(target_name) {
  
  # Check if the target variable exists in the data
  if (!(target_name %in% names(wide_df_wodiff))) {
    stop(paste("Target variable '", target_name, "' not found in the data frame."))
  }
  
  # --- Main setup ---
  all_features <- setdiff(names(wide_df_wodiff), c("subject_id", target_name))
  feature_info_df <- data.frame(
    Feature = all_features,
    Type = sapply(all_features, function(x) get_feature_info(x)$type),
    Time_Point = sapply(all_features, function(x) get_feature_info(x)$time_point),
    Time_Index = sapply(all_features, function(x) get_feature_info(x)$time_index),
    stringsAsFactors = FALSE
  ) %>%
    filter(!is.na(Time_Point))
  
  ordered_time_points <- unique(feature_info_df$Time_Point)
  
  feature_types <- c("tewl", "sc", "microbial", "hydration")
  
  create_name <- function(combo) {
    sorted_combo <- sort(combo)
    return(paste(sorted_combo, collapse = " + "))
  }
  
  all_combinations_and_names <- list()
  for (len in 1:length(feature_types)) {
    combinations_of_len <- combn(feature_types, len, simplify = FALSE)
    for (combo in combinations_of_len) {
      name <- create_name(combo)
      all_combinations_and_names[[name]] <- combo
    }
  }
  
  incremental_feature_types <- all_combinations_and_names
  all_incremental_results <- data.frame()
  # set.seed(100)
  # print(.Random.seed)
  set.seed(100)
  in_train <- createDataPartition(y = wide_df_wodiff[[target_name]], p = 0.8, list = FALSE)
  train_data <- wide_df_wodiff[in_train, ]
  test_data <- wide_df_wodiff[-in_train, ]
  print(in_train)
  cat("\n--- Running Nested Incremental Model Evaluation ---\n")
  models_to_test <- c("lm", "randomForest", 'gbm')
  
  for (current_time_point in ordered_time_points) {
    cat(paste0("\nAnalyzing data up to time point: ", current_time_point, "\n"))
    
    for (set_name in names(incremental_feature_types)) {
      features_to_use_types <- incremental_feature_types[[set_name]]
      
      current_features <- feature_info_df %>%
        filter(Time_Point %in% ordered_time_points[1:which(ordered_time_points == current_time_point)]) %>%
        filter(Type %in% features_to_use_types) %>%
        pull(Feature)
      cat_features <- c('age_g','side')
      current_features <- c(current_features, cat_features)
      if (length(current_features) == 0) {
        cat(paste0("  -> No features found for combination: ", current_time_point, " + ", set_name, ". Skipping...\n"))
        next
      }
      
      cat(paste0("  -> Building models with: ", set_name, " features... "))
      #browser()
      for (model_type in models_to_test) {
        formula_str <- as.formula(paste(target_name, "~", paste(current_features, collapse = " + ")))
        
        if (model_type == 'lm') {
          set.seed(100)
          model <- lm(formula_str, data = train_data)
        } else if (model_type == 'randomForest') {
          set.seed(101)
          model <- randomForest(formula_str, data = train_data, ntree = 500)
        } else if (model_type == 'gbm') {
          set.seed(102)
          target_var <- all.vars(formula_str)[1]
          features <- all.vars(formula_str)[-1]
          X_train <- train_data %>% select(all_of(features))
          y_train <- train_data[, target_var]
          
          set.seed(100) # <- This sets the seed for the next line
          seeds <- vector(mode = "list", length = 5 + 1) # 5 folds + 1 for final model
          for(i in 1:5) {
            seeds[[i]] <- sample.int(1000, 10)
          }
          seeds[[6]] <- sample.int(1000, 1) # Last one for the final model
          fitControl <- trainControl(
            method = "cv",
            number = 5,
            verboseIter = FALSE,
            seeds = seeds
          )
          gbm_grid <- expand.grid(
            n.trees = c(100,200,300),
            interaction.depth = c(2),
            shrinkage = c(0.01),
            n.minobsinnode = c(10)
          )
          garbage <- capture.output(model <- train(
            x = X_train,
            y = y_train,
            method = "gbm",
            distribution = 'gaussian',
            trControl = fitControl,
            tuneGrid = gbm_grid,
            metric = "MAE"
          ))
        }
        
        predictions <- predict(model, newdata = test_data)
        mae <- mean(abs(test_data[[target_name]] - predictions))
        
        predictions_train <- predict(model, newdata = train_data)
        mae_train <- mean(abs(train_data[[target_name]] - predictions_train))
        
        all_incremental_results <- bind_rows(all_incremental_results, data.frame(
          Time_Point = current_time_point,
          Feature_Set = set_name,
          Model = model_type,
          MAE = mae,
          MAE_train=mae_train,
          Num_Features = length(current_features),
          formula = paste(target_name, "~", paste(current_features, collapse = " + "))
        ))
      }
      cat("Done.\n")
    }
  }
  
  cat("\n--- Summary: All Results ---\n")
  all_incremental_results <- all_incremental_results %>% 
    mutate(overfit_risk = ifelse(MAE - MAE_train >0.1, 'Y', 'N'))
  
  final_summary <- all_incremental_results %>%
    arrange(Time_Point, Feature_Set, MAE)
  
  # cat("\n--- Overall Best Model ---\n")
  # overall_best <- all_incremental_results %>%
  #   slice_min(MAE, n = 1) %>%
  #   ungroup()
  # 
  # print(overall_best)
  
  # --- Single parameters evaluation ---
  cat("\n--- Running Single Parameter Evaluation ---\n")
  # --- The updated evaluate_single_model function ---
  # evaluate_single_model <- function(formula_str, model_type) {
  #   
  #   if (model_type == "lm") {
  #     model <- lm(as.formula(formula_str), data = train_data)
  #     predictions <- predict(model, newdata = test_data)
  #     
  #   } else if (model_type == "gbm") {
  #     # The key change is here:
  #     # We add the 'cv.folds' argument to the gbm() call.
  #     model <- gbm(as.formula(formula_str),
  #                  data = train_data,
  #                  distribution = 'gaussian',
  #                  n.trees = c(100,200,300),
  #                  shrinkage = 0.01,
  #                  cv.folds = 5) # This tells gbm to use 5-fold cross-validation
  #     
  #     # Now, we find the optimal number of trees using the cross-validation error.
  #     # We change the method from "OOB" to "cv".
  #     optimal_n_trees <- gbm.perf(model, method = "cv", plot.it = FALSE)
  #     
  #     predictions <- predict(model, newdata = test_data, n.trees = optimal_n_trees)
  #     
  #   } else if (model_type == "randomForest") {
  #     # rf is a powerful model, so we give it a good number of trees
  #     model <- randomForest(as.formula(formula_str),
  #                           data = train_data,
  #                           ntree = 500)
  #     predictions <- predict(model, newdata = test_data)
  #   }
  #   
  #   # Calculate MAE for all model types
  #   mae <- mean(abs(test_data[[target_var]] - predictions))
  #   predictions_training <- predict(model, newdata = train_data)
  #   mae_train <- mean(abs(train_data[[target_var]] - predictions_training))
  #   return(list(mae, mae_train))
  # }  
  evaluate_single_model <- function(formula_str, model_type) {
    if (model_type == "lm") {
      model <- lm(as.formula(formula_str), data = train_data)
      predictions <- predict(model, newdata = test_data)
    } else if (model_type == "gbm") {
      model <- gbm(as.formula(formula_str),
                   data = train_data,
                   distribution = 'gaussian',
                   n.trees = 100,
                   shrinkage = 0.01)
      optimal_n_trees <- gbm.perf(model, method = "OOB", plot.it = FALSE)
      predictions <- predict(model, newdata = test_data, n.trees = optimal_n_trees)
    } else if (model_type == "randomForest") {
      model <- randomForest(as.formula(formula_str), data = train_data, ntree = 500)
      predictions <- predict(model, newdata = test_data)
    }

    mae <- mean(abs(test_data[[target_name]] - predictions))
    predictions_training <- predict(model, newdata = train_data)
    mae_train <- mean(abs(train_data[[target_name]] - predictions_training))
    return(list(mae, mae_train))
  }
  # 
  all_model_results_single <- data.frame(
    Feature_Set = character(),
    Model = character(),
    MAE = numeric()
  )
  
  models_to_test <- c("lm", "randomForest", 'gbm')
  all_features_single <- setdiff(names(train_data), c("subject_id", "side", "age_g", target_name))
  
  for (model_type in models_to_test) {
    for (feature in all_features_single) {
      formula_str <- paste(target_name, "~", feature)
      
      cat("Evaluating:", model_type, "with feature:", feature, "\n")
      mae_result <- evaluate_single_model(formula_str, model_type)
      time_points_with_underscore <- str_extract(feature, "_T[0-9]+|_t[0-9]+")
      all_model_results_single <- bind_rows(all_model_results_single,
                                            data.frame(
                                              Feature_Set = feature,
                                              Time_Point = time_points_with_underscore,
                                              Model = model_type,
                                              MAE_train = mae_result[[2]],
                                              Num_Features = length(feature),
                                              MAE = mae_result[[1]], formula=formula_str
                                            ))
    }
  }
  
  final_output <- all_model_results_single %>%
    arrange(MAE)
  
  print(final_output)
  final_output <- final_output %>% mutate(overfit_risk = ifelse(MAE - MAE_train >0.1, 'Y', 'N'))
  all_output <- rbind(all_incremental_results, final_output)
  
  # --- Write results to a file with the target name ---
  filename <- here("results","ML_future_predictions", paste0(target_name, ".csv"))
  write.csv(all_output, filename, row.names = FALSE)
  cat(paste0("\nAll results have been saved to ", filename, "\n"))
  
  invisible(all_output) # Return the data frame invisibly
}