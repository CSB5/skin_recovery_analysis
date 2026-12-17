# Helper functions for the time-dependent Cox models (Figure 5).
# Requires: dplyr, tidyr, stringr, survival.

reorder_dummies_dynamic <- function(dummy_names, vars, ref_list) {
  ordered_cols <- c()
  for (v in vars) {
    # Find all dummy cols for variable v (e.g. "side.Dorsal", "side.Ventral")
    var_dummies <- grep(paste0("^", v, "\\."), dummy_names, value = TRUE)
    
    if (length(var_dummies) == 0) next
    
    # Find dummy for reference level, e.g. "side.Dorsal"
    ref_level <- ref_list[[v]]
    ref_dummy <- paste0(v, ".", ref_level)
    
    if (ref_dummy %in% var_dummies) {
      # Put ref dummy first, then the others
      var_dummies <- c(ref_dummy, setdiff(var_dummies, ref_dummy))
    }
    # Append reordered dummies for this variable
    ordered_cols <- c(ordered_cols, var_dummies)
  }
  return(ordered_cols)
}

analyze_recovery_outcome <- function(
    data,
    time_map,
    time_varying_cov_prefixes,
    outcome_status_col,
    outcome_time_col,
    outcome_label,
    fixed_numeric_cols,
    fixed_categorical_cols,
    binary_factor_cols = NULL, # List of categorical columns to treat as 0/1 factors
    ph_threshold = 0.05,
    cluster_by_subject = FALSE  # robust (sandwich) SEs clustered by participant
    
) {
  
  cat(paste0("\n\n#####################################################################\n"))
  cat(paste0("--- Starting Analysis for Outcome: ", outcome_label, " ---\n"))
  cat(paste0("#####################################################################\n\n"))
  
  # --- Prepare Longitudinal Measurements Data ---
  tv_cols <- unlist(lapply(time_varying_cov_prefixes, function(p) paste0(p, "_", names(time_map))))
  tv_cols <- tv_cols[tv_cols %in% colnames(data)]
  
  
  longitudinal_measurements <- data %>%
    dplyr::select(ID = subject_side_id, all_of(tv_cols)) %>%
    pivot_longer(
      cols = -ID,
      names_to = c("variable", "time_point"),
      names_pattern = "(.*)_(T0_Pre|T0_Post|T[1-4])",
      values_to = "value"
    ) %>%
    mutate(Time_Point_Hours = time_map[time_point]) %>%
    dplyr::select(ID, Time_Point_Hours, variable, value) %>%
    pivot_wider(
      names_from = variable,
      values_from = value,
      names_prefix = "",
      names_glue = "{variable}_meas",
      values_fn = mean
    )
  
  # --- Prepare Base Data for tmerge ---
  all_rec_data_base <- data %>%
    dplyr::select(ID = subject_side_id, !!sym(outcome_time_col), !!sym(outcome_status_col)) %>%
    dplyr::rename(event_time = !!sym(outcome_time_col),
                  event_status = !!sym(outcome_status_col)) %>%
    drop_na(event_time, event_status)
  
  
  # --- Prepare Base Data for tmerge ---
  all_rec_data_base <- data %>%
    dplyr::select(ID = subject_side_id, !!sym(outcome_time_col), !!sym(outcome_status_col)) %>%
    dplyr::rename(event_time = !!sym(outcome_time_col),
                  event_status = !!sym(outcome_status_col)) %>%
    drop_na(event_time, event_status)
  
  # --- Prepare Fixed Covariates ---
  temp_fixed_df <- data %>%
    dplyr::select(ID = subject_side_id, all_of(c(fixed_numeric_cols, fixed_categorical_cols)))
  
  # Process categorical columns: convert to factor
  for (cat_col in fixed_categorical_cols) {
    if (cat_col %in% colnames(temp_fixed_df)) {
      # Check if this column should be explicitly 0/1 factor
      if (!is.null(binary_factor_cols) && cat_col %in% binary_factor_cols) {
        temp_fixed_df[[cat_col]] <- factor(as.character(temp_fixed_df[[cat_col]]),
                                           levels = c("0", "1"),
                                           exclude = NULL) # exclude=NULL to treat NAs as a level
      } else {
        # Default behavior for other categorical columns
        temp_fixed_df[[cat_col]] <- factor(temp_fixed_df[[cat_col]], exclude = NULL)
      }
      temp_fixed_df[[cat_col]] <- droplevels(temp_fixed_df[[cat_col]])
    }
  }
  
  # Specific relevel for 'age_g'
  if ("age_g" %in% colnames(temp_fixed_df)) {
    temp_fixed_df$age_g <- relevel(temp_fixed_df$age_g, ref = "Young")
  }
  
  # Specific relevel for 'side' (NEW ADDITION)
  if ("side" %in% colnames(temp_fixed_df)) {
    # Assuming 'Dorsal' is the desired reference level for 'side'
    temp_fixed_df$side <- relevel(temp_fixed_df$side, ref = "Dorsal")
  }
  
  fixed_features_combined <- temp_fixed_df
  
  # Handle infinite values (convert to NA)
  for(col in colnames(fixed_features_combined)[-1]){ # Exclude ID
    fixed_features_combined[[col]][!is.finite(fixed_features_combined[[col]])] <- NA
  }
  
  # --- Prepare Data for Time-Dependent Cox Model (using tmerge) ---
  tv_covariate_names_list <- paste0(time_varying_cov_prefixes, "_meas")
  tv_covariate_names_list <- tv_covariate_names_list[tv_covariate_names_list %in% colnames(longitudinal_measurements)]
  
  tdata <- tmerge(all_rec_data_base, all_rec_data_base, id = ID,
                  event = event(event_time, event_status))
  
  for (tv_cov in tv_covariate_names_list) {
    temp_meas_data <- longitudinal_measurements %>%
      dplyr::select(ID, Time_Point_Hours, !!sym(tv_cov)) %>%
      rename(Time = Time_Point_Hours) %>%
      mutate(Time = as.numeric(Time)) %>%
      arrange(ID, Time)
    
    tdc_expression <- call("tdc", as.name("Time"), as.name(tv_cov))
    tmerge_args <- list(
      data1 = tdata,
      data2 = temp_meas_data,
      id = as.name("ID")
    )
    tmerge_args[[tv_cov]] <- tdc_expression
    tdata <- do.call(tmerge, tmerge_args)
  }
  for (bin in binary_factor_cols){
    time_col_name <- str_replace(bin, "_event$", "_time")
    temp_data <- data %>%
      dplyr::select(ID = subject_side_id,
                    !!sym(bin), # Uses !!sym() to select column by string name
                    Time=!!sym(time_col_name)) %>% 
      mutate(Time = as.numeric(Time)) %>%
      arrange(ID, Time) # Uses !!sym() for the derived time column name
    tdc_expression <- call("tdc", as.name("Time"), as.name(bin))
    tmerge_args <- list(
      data1 = tdata,
      data2 = temp_data,
      id = as.name("ID")
    )
    tmerge_args[[bin]] <- tdc_expression
    tdata <- do.call(tmerge, tmerge_args)
  }
  tdata[is.na(tdata)] <- 0
  cox_data_long <- left_join(tdata, fixed_features_combined, by = "ID")
  #browser()
  # --- Define all covariates to be included in the model formula ---
  all_covariates_in_model <- c(
    if (!is.null(tv_covariate_names_list)) tv_covariate_names_list,
    if (!is.null(fixed_numeric_cols)) fixed_numeric_cols,
    if (!is.null(fixed_categorical_cols)) fixed_categorical_cols,
    if (!is.null(binary_factor_cols)) binary_factor_cols
  )
  
  all_covariates_in_model <- all_covariates_in_model[all_covariates_in_model %in% colnames(cox_data_long)]
  
  cox_data_long_for_fit <- cox_data_long %>%
    drop_na(tstart, tstop, event_status, all_of(all_covariates_in_model))

  # The unit is a body site of a participant (ID = "<subject>_<side>"); with
  # cluster_by_subject = TRUE both sites of a participant form one cluster, so standard
  # errors and p-values account for their correlation (hazard ratios are unchanged)
  cox_data_long_for_fit$subject_cluster <- sub("_(Dorsal|Ventral)$", "", cox_data_long_for_fit$ID)
  fit_cox <- function(f) {
    if (cluster_by_subject) coxph(f, data = cox_data_long_for_fit, cluster = subject_cluster)
    else coxph(f, data = cox_data_long_for_fit)
  }
  if (cluster_by_subject)
    cat("  Robust SEs clustered by participant:", dplyr::n_distinct(cox_data_long_for_fit$subject_cluster), "participants\n")
  
  print(dim(cox_data_long_for_fit))
  # --- Perform Time-Dependent Cox Analysis ---
  cat(paste0("\n--- Running Time-Dependent Cox Analysis for: ", outcome_label, " ---\n"))
  
  if (length(all_covariates_in_model) == 0) {
    cat("  No covariates to include in the Cox model after data preparation. Returning NULL.\n")
    return(NULL)
  }
  
  coxph_formula_str <- paste("Surv(tstart, tstop, event_status) ~",
                             paste(all_covariates_in_model, collapse = " + "))
  coxph_formula <- as.formula(coxph_formula_str)
  
  cat("\n  Initial Coxph Formula: ", coxph_formula_str, "\n")
  
  initial_ph_model <- tryCatch({
    fit_cox(coxph_formula)
  }, error = function(e) {
    message(paste0("  Error fitting initial coxph model for PH testing for ", outcome_label, ": ", e$message))
    return(NULL)
  })
  
  results <- list(
    model = NULL,
    summary = NULL,
    ph_test_initial = NULL,
    ph_test_final_model = NULL,
    ph_violating_features = NULL,
    model_data = NULL
  )
  
  if (is.null(initial_ph_model)) {
    cat("  Initial Cox model could not be fitted. Skipping further analysis for ", outcome_label, ".\n")
    return(results)
  }
  #browser()
  cat("\n--- Summary of Initial Cox Model ---\n")
  model_summary <- summary(initial_ph_model)
  print(model_summary)
  results$model <- initial_ph_model
  results$summary <- model_summary
  results$model_data <- cox_data_long_for_fit
  
  # --- Test Proportional Hazards Assumption ---
  ph_test_results <- tryCatch({
    cox.zph(initial_ph_model)
  }, error = function(e) {
    message(paste0("  Error in cox.zph test for ", outcome_label, ": ", e$message, ". Proceeding without PH adjustment."))
    return(NULL)
  })
  
  cat("\n--- Proportional Hazards Test Results ---\n")
  if (!is.null(ph_test_results)) {
    print(ph_test_results)
    results$ph_test_initial <- ph_test_results
    
    ph_test_df <- as.data.frame(ph_test_results$table)
    ph_p_values <- ph_test_df[!rownames(ph_test_df) %in% c("GLOBAL"), "p"]
    violating_features <- names(ph_p_values[ph_p_values < ph_threshold])
    results$ph_violating_features <- violating_features
    
    final_ph_model_with_tt <- initial_ph_model
    
    if (length(violating_features) > 0) {
      cat(paste0("\n  PH assumption violated for: ", paste(violating_features, collapse = ", "), ". Including tt() terms.\n"))
      
      adjusted_terms <- sapply(all_covariates_in_model, function(feature) {
        if (feature %in% violating_features) {
          return(paste0("tt(", feature, ")"))
        } else {
          return(feature)
        }
      })
      final_coxph_formula_str_with_tt <- paste("Surv(tstart, tstop, event_status) ~", paste(adjusted_terms, collapse = " + "))
      final_coxph_formula_with_tt <- as.formula(final_coxph_formula_str_with_tt)
      
      cat("  Final Coxph Formula with tt() used for PH adjustment: ", final_coxph_formula_str_with_tt, "\n")
      
      final_ph_model_with_tt <- tryCatch({
        fit_cox(final_coxph_formula_with_tt)
      }, error = function(e) {
        message(paste0("  Error re-fitting coxph model with tt() terms for ", outcome_label, ": ", e$message, ". Using initial model."))
        return(initial_ph_model)
      })
      
      if (!is.null(final_ph_model_with_tt)) {
        cat("\n--- Final Model Summary (with tt() terms) ---\n")
        print(summary(final_ph_model_with_tt))
      } else {
        cat("  Failed to fit final coxph model with tt() terms for ", outcome_label, ".\n")
      }
    } else {
      cat("  No significant proportional hazards violations detected. Using initial model as final model.\n")
      cat("\n--- Final Model Summary (No tt() terms needed) ---\n")
      print(summary(initial_ph_model))
    }
    results$ph_test_final_model <- final_ph_model_with_tt
    
  } else {
    cat("  PH test could not be performed for ", outcome_label, ". No PH adjustment applied.\n")
    results$ph_test_final_model <- initial_ph_model
  }
  
  cat(paste0("\n#####################################################################\n"))
  cat(paste0("--- Analysis Complete for Outcome: ", outcome_label, " ---\n"))
  cat(paste0("#####################################################################\n\n"))
  
  return(results)
}



get_coxph_summary_df <- function(model_object) {
  # Input validation
  if (is.null(model_object) || !inherits(model_object, "coxph")) {
    message("Input is not a valid coxph model object. Returning NULL.")
    return(NULL)
  }
  
  model_summary <- tryCatch({
    summary(model_object)
  }, error = function(e) {
    message(paste("Error summarizing the coxph model:", e$message))
    return(NULL)
  })
  
  if (is.null(model_summary)) {
    return(NULL)
  }
  
  # Extract coefficients and confidence intervals
  coef_df <- as.data.frame(model_summary$coefficients)
  conf_int_df <- as.data.frame(model_summary$conf.int)
  
  # Add covariate names as a column for merging
  coef_df$Covariate <- rownames(coef_df)
  # With clustered models, report the robust standard error (z and p already use it)
  if ("robust se" %in% names(coef_df)) coef_df$`se(coef)` <- coef_df$`robust se`
  conf_int_df$Covariate <- rownames(conf_int_df)
  
  # Combine the two data frames
  # Selecting specific columns and then renaming to avoid `.x` / `.y` suffixes
  cox_summary_df <- dplyr::left_join(
    coef_df %>% dplyr::select(Covariate, coef, `se(coef)`, z, `Pr(>|z|)`),
    conf_int_df %>% dplyr::select(Covariate, `exp(coef)`, `lower .95`, `upper .95`),
    by = "Covariate"
  )
  
  # Rename columns for better readability and standard statistical reporting
  cox_summary_df <- cox_summary_df %>%
    dplyr::rename(
      Coefficient = coef,
      Std.Error = `se(coef)`,
      Z_value = z,
      P_value = `Pr(>|z|)`,
      Hazard_Ratio = `exp(coef)`,
      Lower_CI_95 = `lower .95`,
      Upper_CI_95 = `upper .95`
    ) %>%
    # Reorder columns to a logical flow for presentation
    dplyr::select(
      Covariate, Hazard_Ratio, Lower_CI_95, Upper_CI_95,
      Coefficient, Std.Error, Z_value, P_value
    )
  
  return(cox_summary_df)
}
