if(!require(PropCIs)){install.packages("PropCIs")}

library(PropCIs)



print_se_sp <- function(title, se, sp){
  cat(sprintf("%-10s Se=%.1f (%.1f, %.1f) N=%5d Sp=%.1f (%.1f, %.1f) N=%5d", title,  
              se$se*100, se$lower*100, se$upper*100, se$N, sp$sp*100, sp$lower*100, sp$upper*100, sp$N),"\n")
}

sensitivity <- function(TP, FN) {
  se <- TP / (TP + FN)
  cpi = exactci(TP, TP + FN, conf.level=0.95)
  lower = cpi[["conf.int"]][[1]]
  upper = cpi[["conf.int"]][[2]]
  
  return (list("se"=se, "lower"=lower, "upper"=upper, "N"= TP+FN))
}


specificity <- function(TN, FP) {
  sp <- TN / (TN + FP)
  cpi = exactci(TN, TN + FP, conf.level=0.95)
  lower = cpi[["conf.int"]][[1]]
  upper = cpi[["conf.int"]][[2]]
  
  return (list("sp"=sp, "lower"=lower, "upper"=upper, "N"=TN+FP))
}

fpr_function <- function(TN, FP) {
  fpr <- FP/ (TN + FP)
  cpi = exactci(FP, TN + FP, conf.level=0.95)
  lower = cpi[["conf.int"]][[1]]
  upper = cpi[["conf.int"]][[2]]
  
  return (list("fpr"=fpr, "lower"=lower, "upper"=upper, "N"=TN+FP))
}

f1_function <- function(TP, FN, FP) {

  precision <- if(TP + FP == 0) NA else TP / (TP + FP)
  recall <- if(TP + FN == 0) NA else TP / (TP + FN)
  
  f1 <- if ((2 * TP + FP + FN) == 0) NA else (2 * TP) / (2 * TP + FP + FN)
  
  # CIs for F1 come from the bootstrap functions (average panel, augmented service).
  lower <- NA
  upper <- NA
  
  N <- TP + FN + FP
  
  return(list("precision" = precision, "recall" = recall, "f1" = f1,
              "lower" = lower, "upper" = upper, "N" = N))
}


calculate_avg_accuracy_bootstrap <- function(acc_list){

  mean_accuracy <- mean(acc_list)
  n <- 10000
  
  bootstrap_means <- numeric(n)
  
  set.seed(42)
  for(i in 1:n) {
    bootstrap_sample <- sample(acc_list, size=length(acc_list), replace=TRUE)
    bootstrap_means[i] <- mean(bootstrap_sample)
  }
  
  ci <- quantile(bootstrap_means, c(0.025, 0.975))
  cat("Bootstrap mean, 95% CI :",mean_accuracy, " (", ci[1], "-", ci[2], ")\n")
  str(bootstrap_means)
  
  #df_bootstrap_means <- as.data.frame(bootstrap_means)

  return (list("mean"=mean_accuracy, "lower"=ci[1], "upper"=ci[2], N=length(acc_list))) #, df_bootstrap_means=df_bootstrap_means
  
    
}

safe_bootstrap <- function(x) {
  if (all(is.na(x))) {
    return(list(
      mean = NA,
      lower = NA,
      upper = NA,
      N = NA
    ))
  } else {
    return(calculate_avg_accuracy_bootstrap(x))
  }
}

##  cluster based bootstrap
calculate_panel_metrics_bootstrap <- function(df_wide, n_iterations = 10000, NR_READERS = 3, seed = 42) {
  
  if(!is.null(seed)) {
    set.seed(seed)
  }
  
  reader_cols <- grep("worker_", colnames(df_wide), value = TRUE)
  is_high_risk <- as.character(df_wide$Diagnosis_risk) == "High"
  
  # Ensure we have binary data, KEEP NAs as NA
  binary_calls <- as.matrix(df_wide[, reader_cols])
  binary_calls <- (binary_calls == "TP" | binary_calls == "FP") * 1
  
  boot_se  <- numeric(n_iterations)
  boot_fpr <- numeric(n_iterations)
  boot_f1  <- numeric(n_iterations)
  
  for(i in 1:n_iterations) {
    idx <- sample(1:nrow(df_wide), size = nrow(df_wide), replace = TRUE)
    current_calls <- binary_calls[idx, ]
    current_truth <- is_high_risk[idx]
    
    sel_readers <- sample(1:ncol(current_calls), size = NR_READERS, replace = FALSE)
    sub_calls <- current_calls[, sel_readers]
    
    # Calculate valid votes and positive votes
    valid_votes <- rowSums(!is.na(sub_calls))
    pos_votes <- rowSums(sub_calls, na.rm = TRUE)
    
    # CONSERVATIVE MAJORITY LOGIC
    # Using >= means a 1-to-1 tie (when valid_votes == 2) evaluates to TRUE
    majority_pos <- pos_votes >= (valid_votes / 2)
    
    # If an image had NO valid votes, mark as NA
    majority_pos[valid_votes == 0] <- NA
    
    # SAFE METRIC CALCULATION 
    TP <- sum(majority_pos & current_truth, na.rm = TRUE)
    FP <- sum(majority_pos & !current_truth, na.rm = TRUE)
    FN <- sum(!majority_pos & current_truth, na.rm = TRUE)
    TN <- sum(!majority_pos & !current_truth, na.rm = TRUE)
    
    # Sensitivity
    boot_se[i]  <- if((TP + FN) > 0) TP / (TP + FN) else NA
    
    # FPR
    boot_fpr[i] <- if((FP + TN) > 0) FP / (FP + TN) else NA
    
    # F1 
    prec <- if((TP + FP) > 0) TP / (TP + FP) else 0
    if (!is.na(prec) && !is.na(boot_se[i]) && (prec + boot_se[i]) > 0) {
      boot_f1[i] <- (2 * prec * boot_se[i]) / (prec + boot_se[i])
    } else {
      boot_f1[i] <- 0
    }
  }
  
  format_boot <- function(val_vector) {
    clean_vec <- val_vector[!is.na(val_vector)]
    if(length(clean_vec) == 0) return(list(mean=NA, lower=NA, upper=NA))
    
    list(
      mean  = mean(clean_vec),
      lower = as.numeric(quantile(clean_vec, 0.025)),
      upper = as.numeric(quantile(clean_vec, 0.975))
    )
  }
  
  return(list(
    se  = format_boot(boot_se),
    fpr = format_boot(boot_fpr),
    f1  = format_boot(boot_f1)
  ))
}

se_from_list_of_test_outcomes <- function(test_outcomes){
  nr_outcomes <- table(factor(test_outcomes, levels = c("TP", "TN", "FP", "FN")))
  tps <- nr_outcomes[['TP']]
  fns <- nr_outcomes[['FN']]
  return (sensitivity(tps, fns))
}


sp_from_list_of_test_outcomes <- function(test_outcomes){
  nr_outcomes <- table(factor(test_outcomes, levels = c("TP", "TN", "FP", "FN")))
  tns <- nr_outcomes[['TN']]
  fps <- nr_outcomes[['FP']]
  return (specificity(tns, fps))
}

fpr_from_list_of_test_outcomes <- function(test_outcomes){
  nr_outcomes <- table(factor(test_outcomes, levels = c("TP", "TN", "FP", "FN")))
  tns <- nr_outcomes[['TN']]
  fps <- nr_outcomes[['FP']]
  return (fpr_function(tns, fps))
}

f1_from_list_of_test_outcomes <- function(test_outcomes){
  nr_outcomes <- table(factor(test_outcomes, levels = c("TP", "TN", "FP", "FN")))
  tps <- nr_outcomes[['TP']]
  fns <- nr_outcomes[['FN']]
  fps <- nr_outcomes[['FP']]
  return (f1_function(tps, fns, fps))
}


risk_from_nn_outptut <- function(nn_output, threshold){
  if (nn_output >= threshold)
    return ("High")
  else
    return ("Low")
}

test_outcome_from_risk_and_ground_truth <- function(risk, gt){
  if (is.na(risk) | is.na(gt))
    return (NA)
  if (risk=="High" & gt=="High")
    return ("TP")
  else if (risk=="High" & gt=="Low")
    return ("FP")
  else if (risk=="Low" & gt =="Low")
    return ("TN")
  else if (risk=="Low" & gt =="High")
    return ("FN")
  else
    return ("ERROR")
}


should_visit_for_worker <- function(id, worker, tags_df){
  return (tags_df[tags_df$id==id & tags_df$worker==worker, ]$should_visit_doctor_malignant)
}


# for the given assessment id, return High if half or more of the derms tagged "should visit a doctor" to yes
# else return Low. If no tags are available for the id, return ERROR
consensus_risk <- function(id, tags_df){
  tags_for_id <- tags_df[tags_df$id == id,]
  if (nrow(tags_for_id["should_visit_doctor_malignant"]) == 0)
    return ("ERROR")
  frac = nrow(tags_for_id[tags_for_id$should_visit_doctor_malignant==TRUE,]) / nrow(tags_for_id["should_visit_doctor_malignant"])
  
  if (frac >= 0.5)
    return ("High")
  else
    return ("Low")
}

##Some concept but based on the TP/FP outcomes.
majority_refer <- function(calls) {
  calls <- as.matrix(calls)
  valid <- rowSums(!is.na(calls))
  pos   <- rowSums(calls == 1, na.rm = TRUE)
  out   <- as.integer(pos >= valid / 2)
  out[valid == 0] <- NA
  out
}



risk_from_first_diagnosis <- function(id, tags_df){
  
  tags_for_id <- tags_df[tags_df$id == id,]
  if (nrow(tags_for_id["first_diag"]) == 0)
    return ("ERROR")
  
  sc_diags = c("mm", "bcc", "scc")
  frac = nrow(tags_for_id[tags_for_id$first_diag %in% sc_diags ,]) / nrow(tags_for_id)
  
  if (frac >= 0.5)
    return ("High")
  else
    return ("Low")
}


lb_confidence_interval <- function(n, mean_confidence, mean_confidence_sd){
  mean_confidence - (qt(0.975, df=n-1)*mean_confidence_sd/sqrt(n))
}

ub_confidence_interval <- function(n, mean_confidence, mean_confidence_sd){
  mean_confidence + (qt(0.975, df=n-1)*mean_confidence_sd/sqrt(n))
}


# Function (based on "make_roc_algo_derms") to calculate the required values for subgroup analyses
calc_sens_spec_algo_derm_new <- function(emc_data, tags, error_bars = TRUE, title = "", NR_READERS = 3){
  emc_data$algo_test_outcome <- unlist(mapply(test_outcome_from_risk_and_ground_truth, emc_data$SVA_risk, emc_data$Diagnosis_risk))
  labels <- emc_data$Diagnosis_risk == 'High'
  
  # Sensitivity is based on the 'High' risk ground truth
  n_pos <- sum(emc_data$Diagnosis_risk == 'High', na.rm = TRUE)
  # Specificity is based on the 'Low' risk ground truth
  n_neg <- sum(emc_data$Diagnosis_risk == 'Low', na.rm = TRUE)
  
  se1 <- se_from_list_of_test_outcomes(emc_data$algo_test_outcome)
  sp1 <- sp_from_list_of_test_outcomes(emc_data$algo_test_outcome)
  fpr1 <- fpr_from_list_of_test_outcomes(emc_data$algo_test_outcome)
  f1 <- f1_from_list_of_test_outcomes(emc_data$algo_test_outcome)
  print_se_sp("algo", se1, sp1) 
  algo_tpr <- se1
  algo_fpr <- fpr1
  algo_f1 <- f1[c("f1", "lower", "upper", "N")]
  
  ## Avg panel bootstrapped
  df_derm_combinations <- calculate_panel_metrics_bootstrap(emc_data)
  
  df_avg_derm_accuracy <- data.frame(fpr.fpr = df_derm_combinations$fpr$mean,
                                     fpr.lower = df_derm_combinations$fpr$lower, 
                                     fpr.upper = df_derm_combinations$fpr$upper, 
                                     fpr.N = n_neg,   #added in separately, since the N of low risk lesions is independent of derms
                                     tpr.tpr = df_derm_combinations$se$mean, 
                                     tpr.lower = df_derm_combinations$se$lower, 
                                     tpr.upper = df_derm_combinations$se$upper, 
                                     tpr.N = n_pos, #added in separately, since the N of high risk lesions is independent of derms
                                     f1.f1 = df_derm_combinations$f1$mean,
                                     f1.lower = df_derm_combinations$f1$lower, 
                                     f1.upper = df_derm_combinations$f1$upper, 
                                     f1.N = 0) #STILL TO ADD! df_derm_combinations$N
  
  # names(df_avg_derm_accuracy)[names(df_avg_derm_accuracy) == "fpr.mean"] <- "fpr.fpr"
  # names(df_avg_derm_accuracy)[names(df_avg_derm_accuracy) == "tpr.mean"] <- "tpr.tpr"
  df_avg_derm_accuracy$category <- "avg_derm"
  
  df_algo_accuracy <- data.frame(fpr = algo_fpr, tpr = algo_tpr, f1=algo_f1)
  names(df_algo_accuracy)[names(df_algo_accuracy) == "tpr.se"] <- "tpr.tpr"
  df_algo_accuracy$category <- "algo"
  
  df_merge <- rbind(df_avg_derm_accuracy, df_algo_accuracy)
  
  return(df_merge)
}


## Calc sens spec for the optimal combined service - loops over all possible combo combinations ##
calc_sens_spec_optimal2_new <- function(emc_df_sampled, lower_threshold, upper_threshold, n_iterations = 10000) {
  
  # Setup Data
  reader_cols <- c("worker_1", "worker_2", "worker_3", "worker_4", "worker_5", "worker_7")
  is_high_risk <- as.character(emc_df_sampled$Diagnosis_risk) == "High"
  
  #Calculate N counts based on ground truth ---
  n_pos <- sum(is_high_risk, na.rm = TRUE)
  n_neg <- sum(as.character(emc_df_sampled$Diagnosis_risk) == "Low", na.rm = TRUE)
  
  # Pre-calculate AI decisions
  algo_calls <- (emc_df_sampled$algo_test_outcome == "TP" | emc_df_sampled$algo_test_outcome == "FP") * 1
  
  # Pre-calculate Reader decisions 
  reader_mat <- as.matrix(emc_df_sampled[, reader_cols])
  reader_mat <- (reader_mat == "TP" | reader_mat == "FP") * 1
  
  # AI confidence logic: Where should we use the AI?
  use_algo <- (emc_df_sampled$nn_output < lower_threshold | emc_df_sampled$nn_output > upper_threshold)
  
  boot_se <- numeric(n_iterations)
  boot_fpr <- numeric(n_iterations)
  boot_f1 <- numeric(n_iterations)
  
  set.seed(42)
  for(i in 1:n_iterations) {
    # Resample Images
    idx <- sample(1:nrow(emc_df_sampled), size = nrow(emc_df_sampled), replace = TRUE)
    
    curr_reader_mat <- reader_mat[idx, ]
    curr_algo_calls <- algo_calls[idx]
    curr_truth      <- is_high_risk[idx]
    curr_use_algo   <- use_algo[idx]
    
    # Resample Readers (Pick 3)
    sel_readers <- sample(1:ncol(curr_reader_mat), size = 3, replace = FALSE)
    sub_reader_mat <- curr_reader_mat[, sel_readers, drop = FALSE]
    
    # Combine Decisions
    # Majority vote for the panel
    panel_vote <- majority_refer(sub_reader_mat)                      
    combined_decision <- ifelse(curr_use_algo, curr_algo_calls, panel_vote)
    
    # Calculate Metrics
    TP <- sum(combined_decision == 1 & curr_truth, na.rm = TRUE)
    FP <- sum(combined_decision == 1 & !curr_truth, na.rm = TRUE)
    FN <- sum(combined_decision == 0 & curr_truth, na.rm = TRUE)
    TN <- sum(combined_decision == 0 & !curr_truth, na.rm = TRUE)
    
    boot_se[i]  <- if((TP + FN) > 0) TP / (TP + FN) else NA
    boot_fpr[i] <- if((FP + TN) > 0) FP / (FP + TN) else NA
    boot_f1[i]  <- if((2 * TP + FP + FN) > 0) (2 * TP) / (2 * TP + FP + FN) else NA 
  }
  
  # Helper to format stats
  get_stats <- function(v) {
    v <- v[!is.na(v)]
    list(mean = mean(v), lower = quantile(v, 0.025, names=F), upper = quantile(v, 0.975, names=F))
  }
  
  se_stats <- get_stats(boot_se)
  fpr_stats <- get_stats(boot_fpr)
  f1_stats <- get_stats(boot_f1)
  
  # Return in summary format
  return(data.frame(
    fpr.fpr = fpr_stats$mean, 
    fpr.lower = fpr_stats$lower,
    fpr.upper = fpr_stats$upper,
    fpr.N = n_neg,
    tpr.tpr = se_stats$mean,
    tpr.lower = se_stats$lower,
    tpr.upper = se_stats$upper,
    tpr.N = n_pos,
    f1.f1 = f1_stats$mean,      
    f1.lower = f1_stats$lower,   
    f1.upper = f1_stats$upper,
    category = "combined_service"
  ))
}


# Function (based on "make_roc_algo_derms") to return the sens/spec per derm formatted for the figure #
calc_sens_spec_sep_derm <- function(emc_data, tags, error_bars = TRUE, title = "", NR_READERS = 3){

    derm_tpr <- data.frame()
  derm_fpr <- data.frame()
  for (i in c(1, 2, 3, 4, 5, 7)) {
    test_outcomes <- unlist(emc_data[paste("worker_", i, sep = "")])
    
    se2 <- se_from_list_of_test_outcomes(test_outcomes)
    sp2 <- sp_from_list_of_test_outcomes(test_outcomes)
    fpr2 <- fpr_from_list_of_test_outcomes(test_outcomes)
    
    print_se_sp(paste("derm", i), se2, sp2)    
    derm_tpr <- rbind(derm_tpr, se2)
    derm_fpr <- rbind(derm_fpr, fpr2)
  }
  
  
  df_derm_sep_accuracy <- data.frame(fpr = derm_fpr, tpr = derm_tpr)
  names(df_derm_sep_accuracy)[names(df_derm_sep_accuracy) == "tpr.se"] <- "tpr.tpr"
  df_derm_sep_accuracy$category <- "Seperate derm"

    return(df_derm_sep_accuracy)
}


#Function to produce the outcomes of secondary endpoint 8 ##
## Outcome 1: average sens/spec for the individual derms on patient management ##
## Outcome 2: average sens/spec for the individual derms on top 1 ##
## Outcome 3: average sens/spec for the individual derms on top 3 ##
calc_sens_spec_different_management <- function(emc_data, tags){
  
  
  df1 <- calc_sens_spec_sep_derm(emc_data, tags)
  df1 <- data.frame(type      = "mean_ptmanagement",
                    tnr.tnr   = 1 - mean(df1$fpr.fpr),
                    tnr.lower = 1 - mean(df1$fpr.upper),   # lower bound of specificity = 1 - upper bound of FPR
                    tnr.upper = 1 - mean(df1$fpr.lower),   # upper bound of specificity = 1 - lower bound of FPR
                    tpr.tpr   = mean(df1$tpr.tpr),
                    tpr.lower = mean(df1$tpr.lower),
                    tpr.upper = mean(df1$tpr.upper))

  #Outcome 2
    # First remove duplicate android/ios -> Same photos (one per lesion) as the patient management outcome
  tags <- tags[tags$id %in% emc_data$Assessment_ID_app, ]
  
  df2_sens <- tags %>%
    group_by(worker) %>%
    summarize(TP = sum(top_1_accuracy == "TP", na.rm = TRUE),
              FN = sum(top_1_accuracy == "FN", na.rm = TRUE)) %>%
    rowwise() %>%
    mutate(sensitivity = TP / (TP + FN),
           cpi = list(exactci(TP, TP + FN, conf.level = 0.95)),
           lower = cpi$conf.int[1],
           upper = cpi$conf.int[2]) %>%
    ungroup()
  
  df2_spec <- tags %>%
    group_by(worker) %>%
    summarize(TN = sum(top_1_accuracy == "TN", na.rm = TRUE),
              FP = sum(top_1_accuracy == "FP", na.rm = TRUE)) %>%
    rowwise() %>%
    mutate(specificity = TN / (TN + FP),
           cpi = list(exactci(TN, TN + FP, conf.level = 0.95)),
           lower = cpi$conf.int[1],
           upper = cpi$conf.int[2]) %>%
    ungroup()
  
  df2 <- cbind(df2_spec[,c("specificity", "lower", "upper")], df2_sens[,c("sensitivity", "lower", "upper")])
  
  names(df2) <- c("tnr.tnr", "tnr.lower", "tnr.upper", "tpr.tpr", "tpr.lower", "tpr.upper")
  df2 <- colMeans(df2)
  df2$type <- "top_1_accuracy"

  #Outcome 3
  df3_sens <- tags %>%
    group_by(worker) %>%
    summarize(TP = sum(top_3_accuracy == "TP", na.rm = TRUE),
              FN = sum(top_3_accuracy == "FN", na.rm = TRUE)) %>%
    rowwise() %>%
    mutate(sensitivity = TP / (TP + FN),
           cpi = list(exactci(TP, TP + FN, conf.level = 0.95)),
           lower = cpi$conf.int[1],
           upper = cpi$conf.int[2]) %>%
    ungroup()
  
  df3_spec <- tags %>%
    group_by(worker) %>%
    summarize(TN = sum(top_3_accuracy == "TN", na.rm = TRUE),
              FP = sum(top_3_accuracy == "FP", na.rm = TRUE)) %>%
    rowwise() %>%
    mutate(specificity = TN / (TN + FP),
           cpi = list(exactci(TN, TN + FP, conf.level = 0.95)),
           lower = cpi$conf.int[1],
           upper = cpi$conf.int[2]) %>%
    ungroup()
  
  df3 <- cbind(df3_spec[,c("specificity", "lower", "upper")], df3_sens[,c("sensitivity", "lower", "upper")])
  
  names(df3) <- c("tnr.tnr", "tnr.lower", "tnr.upper", "tpr.tpr", "tpr.lower", "tpr.upper")
  df3 <- colMeans(df3)
  df3$type <- "top_3_accuracy"
  
  ##Combine into 1 df
  
  df <- rbind(df1, df2)
  df <- rbind(df, df3)
  
  
  return(df)

}


# Function for individual derms #
calculate_worker_stats <- function(worker) {
 
  blind_col <- paste0(worker, ".x")
  unblind_col <- paste0(worker, ".y")
  
  # Sensitivity/Specificity tables
  sens_table <- table(
    list_contingency_table[list_contingency_table$Diagnosis_risk.x == "High", blind_col],
    list_contingency_table[list_contingency_table$Diagnosis_risk.x == "High", unblind_col]
  )
  
  spec_table <- table(
    list_contingency_table[list_contingency_table$Diagnosis_risk.x == "Low", blind_col],
    list_contingency_table[list_contingency_table$Diagnosis_risk.x == "Low", unblind_col]
  )
  
  # McNemar tests
  p_val_sens <- mcnemar.test(sens_table)$p.value
  p_val_spec <- mcnemar.test(spec_table)$p.value
  
  # Sensitivity/Specificity values
  sens_blind <- sensitivity(
    sum(list_contingency_table[[blind_col]] == "TP", na.rm = TRUE),
    sum(list_contingency_table[[blind_col]] == "FN", na.rm = TRUE)
  )$se * 100
  
  spec_blind <- specificity(
    sum(list_contingency_table[[blind_col]] == "TN", na.rm = TRUE),
    sum(list_contingency_table[[blind_col]] == "FP", na.rm = TRUE)
  )$sp * 100
  
  sens_unblind <- sensitivity(
    sum(list_contingency_table[[unblind_col]] == "TP", na.rm = TRUE),
    sum(list_contingency_table[[unblind_col]] == "FN", na.rm = TRUE)
  )$se * 100
  
  spec_unblind <- specificity(
    sum(list_contingency_table[[unblind_col]] == "TN", na.rm = TRUE),
    sum(list_contingency_table[[unblind_col]] == "FP", na.rm = TRUE)
  )$sp * 100
  
  # Return as a data.frame row
  data.frame(
    derm = worker,
    sens_blind = sens_blind,
    sens_unblind = sens_unblind,
    p_val_sens = p_val_sens,
    spec_blind = spec_blind,
    spec_unblind = spec_unblind,
    p_val_spec = p_val_spec
  )
}


augmented_over_thresholds <- function(emc_df_sampled, n_iterations = 10000) {
  # 1. Define the threshold sequences
  step <- 0.01
  T0s <- seq(step, 0.4, by = step)
  T2s <- seq(0.8, 1.0 - step, by = step)
  
  # 2. Create a grid of all combinations
  threshold_grid <- expand.grid(lower_threshold = T0s, upper_threshold = T2s)
  
  # 3. Initialize a list to store results
  results_list <- vector("list", nrow(threshold_grid))
  
  message(sprintf("Starting evaluation of %d threshold combinations...", nrow(threshold_grid)))
  
  # 4. Loop through each combination
  for (i in seq_len(nrow(threshold_grid))) {
    lower_val <- threshold_grid$lower_threshold[i]
    upper_val <- threshold_grid$upper_threshold[i]
    
    # Calculate metrics (returns your 1-row data frame)
    metrics_df <- calc_sens_spec_optimal2_new(
      emc_df_sampled = emc_df_sampled, 
      lower_threshold = lower_val, 
      upper_threshold = upper_val, 
      n_iterations = n_iterations
    )
    
    # Bind the thresholds to the FRONT of the metrics data frame
    results_list[[i]] <- cbind(
      lower_threshold = lower_val,
      upper_threshold = upper_val,
      metrics_df
    )
    
    # Basic progress tracker
    if (i %% 10 == 0) message(sprintf("Completed %d of %d", i, nrow(threshold_grid)))
  }
  
  # 5. Combine everything
  final_results <- do.call(rbind, results_list)
  
  return(final_results)
}


run_5fold_cv_augmented <- function(emc_df, margin=0.02, k = 5) {
  
  set.seed(2026)
  folds <- createFolds(emc_df$Diagnosis_risk, k = k, list = TRUE)
  cv_results <- list()
  
  print("Starting 5-Fold Cross-Validation...")
  
  for (i in 1:k) {
    message(sprintf("\n--- Running Fold %d of %d ---", i, k))
    
    # 1. Split Data
    test_idx <- folds[[i]]
    train_df <- emc_df[-test_idx, ]
    test_df  <- emc_df[test_idx, ]
    
    # Define safety margins (-2% SE, +2% FPR)
    panel_train <- calculate_panel_metrics_bootstrap(train_df, n_iterations = 500)
    se_floor    <- panel_train$se$mean  - margin
    fpr_ceiling <- panel_train$fpr$mean + margin
    
    # ==========================================
    # STEP A: TRAIN (Find Thresholds)
    # ==========================================
    # Run grid search on the TRAIN set (using 500 iterations for speed)
    train_grid <- augmented_over_thresholds(train_df, n_iterations = 500)
    
    # Calculate Workload Reduction for the training grid
    train_grid$perc_outer_range <- sapply(1:nrow(train_grid), function(j) {
      ai_handles <- sum(train_df$nn_output <= train_grid$lower_threshold[j] | 
                          train_df$nn_output >= train_grid$upper_threshold[j])
      (ai_handles / nrow(train_df)) * 100
    })
    
    # Apply the Dual-Constraint Safety Margin
    safe_train <- train_grid %>% 
      filter(tpr.tpr >= se_floor & fpr.fpr <= fpr_ceiling)
    
    # Fallback in case no thresholds meet the strict criteria in a specific fold
    if(nrow(safe_train) == 0) {
      warning(sprintf("Fold %d: No thresholds met the safety criteria. Defaulting to safest available.", i))
      best_train <- train_grid[which.max(train_grid$tpr.tpr), ] # prioritize sensitivity
    } else {
      # Pick the threshold combination that maximizes workload reduction
      best_train <- safe_train[which.max(safe_train$perc_outer_range), ]
    }
    
    fold_lower <- best_train$lower_threshold
    fold_upper <- best_train$upper_threshold
    
    # ==========================================
    # STEP B: TEST (Evaluate on Hold-Out)
    # ==========================================
    message(sprintf("Fold %d Locked Thresholds -> Lower: %.2f, Upper: %.2f. Evaluating on Test Set...", 
                    i, fold_lower, fold_upper))
    
    # Run specific evaluation function on the unseen TEST set (using 2000 iterations for stability)
    test_metrics <- calc_sens_spec_optimal2_new(test_df, 
                                                lower_threshold = fold_lower, 
                                                upper_threshold = fold_upper, 
                                                n_iterations = 2000)
    
    # Calculate Test Set Workload Reduction
    test_ai_handles <- sum(test_df$nn_output <= fold_lower | test_df$nn_output >= fold_upper)
    test_workload_reduction <- (test_ai_handles / nrow(test_df)) * 100
    
    # Store Results
    cv_results[[i]] <- data.frame(
      Fold = i,
      Train_Lower = fold_lower,
      Train_Upper = fold_upper,
      Train_Workload_Red = best_train$perc_outer_range,
      Test_Sens = test_metrics$tpr.tpr,
      Test_FPR = test_metrics$fpr.fpr,
      Test_F1 = test_metrics$f1.f1,
      Test_Workload_Red = test_workload_reduction
    )
  }
  
  # Combine and summarize
  cv_summary_df <- do.call(rbind, cv_results)
  
  cat("\n============================================\n")
  cat("FINAL CROSS-VALIDATION SUMMARY\n")
  cat("============================================\n")
  print(cv_summary_df)
  
  cat(sprintf("\nAverage Selected Thresholds -> Lower: %.2f (SD: %.2f), Upper: %.2f (SD: %.2f)", 
              mean(cv_summary_df$Train_Lower), sd(cv_summary_df$Train_Lower),
              mean(cv_summary_df$Train_Upper), sd(cv_summary_df$Train_Upper)))
  
  cat(sprintf("\nAverage Test Set Sensitivity: %.1f%%", mean(cv_summary_df$Test_Sens) * 100))
  cat(sprintf("\nAverage Test Set FPR: %.1f%%", mean(cv_summary_df$Test_FPR) * 100))
  cat(sprintf("\nAverage Test Set Workload Reduction: %.1f%%", mean(cv_summary_df$Test_Workload_Red)))
  
  return(cv_summary_df)
}
