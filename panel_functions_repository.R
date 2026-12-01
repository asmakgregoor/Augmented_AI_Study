source("functions_repository.R")

all_readers <- c(1,2,3,4,5,7)



test_outcomes_for_worker <- function(emc_data, tags, w, assessable_only=TRUE){
  # we calculate Se/Sp only on those cases where the worker did not tag unassessable
  #subsets of tag rows: from worker i and not unassessable
  
  if (assessable_only){
    tags_w = tags[tags$worker == w & !tags$is_unassessable,]
    emc_subset <- emc_data[emc_data$Assessment_ID_app %in% tags_w$id,]
  } else {
    emc_subset <- emc_data
  }
  #worker_first_diag <- unlist(lapply(emc_subset_where_worker_not_unassessable$Assessment_ID_app, first_diag_for_worker,i,tags))
  worker_should_visit <- unlist(lapply(emc_subset$Assessment_ID_app, should_visit_for_worker, w, tags))
  
  #derm_risks_first_diag <- ifelse(worker_first_diag %in% c('mm', 'scc', 'bcc'), "High", "Low")
  derm_risk_should_visit_dr = ifelse(worker_should_visit, 'High', 'Low')
  #derm_risks <- ifelse(tags[tags$worker==i,]$should_visit_doctor==TRUE, "High", "Low") 
  
  test_outcomes <- unlist(mapply(test_outcome_from_risk_and_ground_truth, derm_risk_should_visit_dr, emc_subset$Diagnosis_risk)) 
  
  return (test_outcomes)
}



add_individual_derm_test_outcomes <- function(emc_data, tags){
  for (i in all_readers) {
    emc_data[paste("worker_",i, sep="")] <- test_outcomes_for_worker(emc_data, tags, i, assessable_only = FALSE) 

  }
  
  emc_data$nr_derms_FN <- rowSums(emc_data[, paste0("worker_", all_readers)] == "FN")
  emc_data$nr_derms_FP <- rowSums(emc_data[, paste0("worker_", all_readers)] == "FP")

  return(emc_data)
}

add_individual_derm_should_visit <- function(emc_data, tags){
  for (i in all_readers) {
    emc_data[paste("should_visit_",i, sep="")] <- worker_should_visit <- unlist(lapply(emc_data$Assessment_ID_app, should_visit_for_worker, i, tags))
  }
  

  return(emc_data)
}


should_visit_consensus_of_workers <- function(id, emc_df, workers){
  
  should_visit_list  <- unlist(sapply(workers, function(w) emc_df[emc_df$Assessment_ID_app==id,paste0("should_visit_", w)]))
  #print(paste(id, should_visit_list, tagged_df[tagged_df$id==id & tagged_df$worker %in% workers,]$first_diag))
  return (sum(should_visit_list) >= ceiling(length(workers)/2))
}

#' Calculates Se/Sp for panels of N dermatologists
#'
#' @param emc_data
#' @param tags 
#' @param N 
#'
#' @return named list with 
#'         - avg_se: se averaged over all combinations of readers
#'         - avg_sp, 
#'         - all_se: list of se of all possible combinations
#'         - all_sp

se_sp_for_all_panels_of_n_workers <- function(emc_data, tags, NR_READERS) {
  if (NR_READERS < 1 | NR_READERS > length(all_readers)) {
    print("invalid value for N")
    return()
  }
  
  agg_tpr <- data.frame()
  agg_fpr <- data.frame()
  agg_f1 <- data.frame()
  
  combinations <- combn(all_readers, NR_READERS, simplify = FALSE)
  for (workers in combinations){
    print(workers)
    
    temp_emc_data <- as.data.frame(emc_data)[, paste0("should_visit_", workers), drop = FALSE]
    workers_aggregated_should_visit <- majority_refer(temp_emc_data) == 1
    
    agg_derm_risk_should_visit <- ifelse(workers_aggregated_should_visit, 'High', 'Low')
    
    test_outcome_agg <- unlist(mapply(test_outcome_from_risk_and_ground_truth, agg_derm_risk_should_visit, emc_data$Diagnosis_risk)) 
    
    se <- se_from_list_of_test_outcomes(test_outcome_agg)
    sp <- sp_from_list_of_test_outcomes(test_outcome_agg)
    fpr <- fpr_from_list_of_test_outcomes(test_outcome_agg)
    f1 <- f1_from_list_of_test_outcomes(test_outcome_agg)

    
    agg_tpr <- rbind(agg_tpr, se)
    agg_fpr <- rbind(agg_fpr, fpr)
    agg_f1  <- rbind(agg_f1, f1)

  }
  return(cbind(tpr=agg_tpr, fpr=agg_fpr, derm_f1=agg_f1))
}



should_visit_for_all_panels_of_n_workers <- function(emc_data, N){
  if (N < 1 | N > length(all_readers)) {
    print("invalid value for N")
    return()
  }
  
  all_should_visists = list()
  
  combinations <- combn(all_readers, N, simplify = FALSE)
  for (workers in combinations) {
    # this works but is very slow    
    workers_aggregated_should_visit <- unlist(lapply(emc_data$Assessment_ID_app, should_visit_consensus_of_workers, emc_data, workers))
    #print(workers_aggregated_should_visit)
    all_should_visists <- c(all_should_visists, workers_aggregated_should_visit)
  }
  return(all_should_visists)
}





