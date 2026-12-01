library(ROCR)
library(ggplot2)
library(gridExtra)
source("functions_repository.R")
source("panel_functions_repository.R")


make_roc_algo_derms_with_plt <- function(emc_data, tags, error_bars=TRUE, title="", NR_READERS = 3, zoom_roc=FALSE){
#
  emc_data$algo_test_outcome <- unlist(mapply(test_outcome_from_risk_and_ground_truth, emc_data$SVA_risk, emc_data$Diagnosis_risk)) #Note dermconsensus=ground truth, can be adjusted on diagnose_def (High/low risk)
  labels <- emc_data$Diagnosis_risk == 'High'

  se <- se_from_list_of_test_outcomes(emc_data$algo_test_outcome)
  sp <- sp_from_list_of_test_outcomes(emc_data$algo_test_outcome)
  fpr <- fpr_from_list_of_test_outcomes(emc_data$algo_test_outcome)
  print_se_sp("algo", se, sp)
  algo_tpr <- se
  algo_fpr <- fpr

  # Individual derms Se/Sp
  derm_tpr <- data.frame()
  derm_fpr <- data.frame()
  for (i in c(1,2,3,4,5,7)) {
    test_outcomes <- unlist(emc_data[paste("worker_",i, sep = "")] )

    se <- se_from_list_of_test_outcomes(test_outcomes)
    sp <- sp_from_list_of_test_outcomes(test_outcomes)
    fpr <- fpr_from_list_of_test_outcomes(test_outcomes)

    print_se_sp(paste("derm", i), se, sp)
    derm_tpr <- rbind(derm_tpr, se)
    derm_fpr <- rbind(derm_fpr, fpr)

  }

  # make a roc curve
  pred <- prediction(emc_data$nn_output, labels)
  perf <- performance(pred,"tpr","fpr")

  df_algo <- data.frame(fpr=c(perf@x.values[[1]]),
                        tpr=c(perf@y.values[[1]]))


  df_algo_operating_point_1 <- data.frame(fpr=algo_fpr$fpr, tpr=algo_tpr$se)
  df_algo_operating_point <- data.frame(fpr=algo_fpr, tpr=algo_tpr)
  df_derms <- cbind(tpr=derm_tpr, fpr=derm_fpr)


  df_derm_combinations <- se_sp_for_all_panels_of_n_workers(emc_data, tagged_df, NR_READERS)

  se_avg_panel <- mean(df_derm_combinations$tpr.se)
  fpr_avg_panel <- mean(df_derm_combinations$fpr.fpr)

  avg_tpr <- safe_bootstrap(df_derm_combinations$tpr.se) # bootstrapped function
  avg_fpr <- safe_bootstrap(df_derm_combinations$fpr.fpr) # bootstrapped function

  df_avg_derm_accuracy <- data.frame(fpr=avg_fpr, tpr=avg_tpr)

  cat(sprintf("Se average of %d panels of %d readers %.1f%% (%.1f, %.1f) \n", nrow(df_derm_combinations), NR_READERS, 100*avg_tpr$value, 100*avg_tpr$lower, 100*avg_tpr$upper))
  cat(sprintf("Sp average of %d panels of %d readers %.1f%% (%.1f, %.1f) \n", nrow(df_derm_combinations), NR_READERS, 100-100*avg_fpr$value, 100-100*avg_fpr$upper, 100-100*avg_fpr$lower))

  cat(sprintf("Se algo %.1f%% (%.1f, %.1f) \n", 100*algo_tpr$se, 100*algo_tpr$lower, 100*algo_tpr$upper))
  cat(sprintf("Sp algo %.1f%% (%.1f, %.1f) \n", 100-100*algo_fpr$fpr, 100-100*algo_fpr$upper, 100-100*algo_fpr$lower))

  # compared lower_ci of average panel with value of algo
  cat(sprintf("Se: algo > lower_ci avg panel: %s\n", algo_tpr$upper > avg_tpr$lower))
  # for fpr, lower is better
  cat(sprintf("Sp: algo > lower_ci avg panel: %s\n", algo_fpr$lower < avg_fpr$upper))

  test_ci_string <- sprintf("%s %s %s", algo_fpr$lower < avg_fpr$upper, algo_tpr$upper > avg_tpr$lower,
                            algo_fpr$lower < avg_fpr$upper & algo_tpr$upper > avg_tpr$lower)


  if (error_bars) {
    # points per reader
    points_v <- geom_pointrange(data=df_derms, aes(ymin=tpr.lower, ymax=tpr.upper, x=fpr.fpr, y=tpr.se))
    points_h <- geom_pointrange(data=df_derms, aes(xmin=fpr.lower, xmax=fpr.upper, x=fpr.fpr, y=tpr.se))

    # algo operating point
    algo_point_v <- geom_pointrange(data=df_algo_operating_point, aes(ymin=tpr.lower, ymax=tpr.upper, x=fpr.fpr, y=tpr.se))
    algo_point_h <- geom_pointrange(data=df_algo_operating_point, aes(xmin=fpr.lower, xmax=fpr.upper, x=fpr.fpr, y=tpr.se))

    # average panel
    avg_point_v <- geom_pointrange(data=df_avg_derm_accuracy, aes(ymin=tpr.lower, ymax=tpr.upper, x=fpr.mean, y=tpr.mean))
    avg_point_h <- geom_pointrange(data=df_avg_derm_accuracy, aes(xmin=fpr.lower, xmax=fpr.upper, x=fpr.mean, y=tpr.mean))

  }
  else {
    points_v <- geom_point(data=df_derms, aes(x=fpr.fpr, y=tpr.se), shape=35, size=2)
    points_h <- geom_point(data=df_derms, aes(x=fpr.fpr, y=tpr.se), shape=15, size=2)
  }

  min_ax <- 0
  if (zoom_roc){
    min_ax <- 0.50
  }

  plt <- ggplot(df_algo, aes(x=fpr, y=tpr)) + geom_line() +
    # no error bars for individual readers
    #  points_v + points_h +
    algo_point_v + algo_point_h +
    avg_point_v + avg_point_h +
    geom_point(data=df_derm_combinations, aes(x=fpr.fpr, y=tpr.se, color='Combination 3 readers'), shape=16, size=1) +
    geom_point(data=df_algo_operating_point_1, aes(x=fpr, y=tpr, color='CNN operating point'), shape=16, size=3) +
 #   geom_point(data=df_agg_derms, aes(x=fpr, y=tpr), shape=14, size=3) +
    geom_point(aes(x=fpr_avg_panel,y=se_avg_panel,color='average panel')) +
    coord_cartesian(xlim=c(0, 1-min_ax), ylim=c(min_ax, 1), expand = FALSE) +
    theme_cowplot() +
    ggtitle(title) +
    theme(
      legend.position = c(0.96, 0.04),
      legend.justification = c(1, 0),
      legend.background = element_rect(fill = "white", color = "black"),
      legend.title = element_blank()
    ) +

    background_grid() +
    scale_x_continuous(minor_breaks = seq(0 , 1, 0.05), breaks = seq(0, 1, 0.1)) +
    scale_y_continuous(minor_breaks = seq(0 , 1, 0.05), breaks = seq(0, 1, 0.1)) +
    labs(x = "1 - Specificity", y = "Sensitivity")

  print(plt)
  # return both the plot and the string with accuracy numbers
  return(list(plt = plt, ci_string = test_ci_string))
}

#Same function as make_roc_algo_derms_plt without plot, f1 score included
make_roc_algo_derms <- function(emc_df_sampled, tagged_df, error_bars=TRUE, title="", NR_READERS = 3, zoom_roc=FALSE){
  #
  emc_df_sampled$algo_test_outcome <- unlist(mapply(test_outcome_from_risk_and_ground_truth, emc_df_sampled$SVA_risk, emc_df_sampled$Diagnosis_risk)) 
  labels <- emc_df_sampled$Diagnosis_risk == 'High'
  
  se <- se_from_list_of_test_outcomes(emc_df_sampled$algo_test_outcome)
  sp <- sp_from_list_of_test_outcomes(emc_df_sampled$algo_test_outcome)
  fpr <- fpr_from_list_of_test_outcomes(emc_df_sampled$algo_test_outcome)
  print_se_sp("algo", se, sp)
  algo_tpr <- se
  algo_fpr <- fpr
  
  algo_f1 <- f1_from_list_of_test_outcomes(emc_df_sampled$algo_test_outcome)
  
  # Individual derms Se/Sp
  derm_tpr <- data.frame()
  derm_fpr <- data.frame()
  derm_f1 <- data.frame()
  for (i in c(1,2,3,4,5,7)) {
 
    test_outcomes <- unlist(emc_df_sampled[paste("worker_",i, sep = "")] )
    
    se <- se_from_list_of_test_outcomes(test_outcomes)
    sp <- sp_from_list_of_test_outcomes(test_outcomes)
    fpr <- fpr_from_list_of_test_outcomes(test_outcomes)
    f1 <- f1_from_list_of_test_outcomes(test_outcomes)
    
    print_se_sp(paste("derm", i), se, sp)
    derm_tpr <- rbind(derm_tpr, se)
    derm_fpr <- rbind(derm_fpr, fpr)
    derm_f1 <- rbind(derm_f1, f1)
    
  
  }
  
  df_derm_combinations <- se_sp_for_all_panels_of_n_workers(emc_df_sampled, tagged_df, NR_READERS)
  
  se_avg_panel <- mean(df_derm_combinations$tpr.se)
  fpr_avg_panel <- mean(df_derm_combinations$fpr.fpr)  
  f1_avg_panel <- mean(df_derm_combinations$derm_f1.f1)
  
  avg_tpr <- safe_bootstrap(df_derm_combinations$tpr.se)  #bootstrapped function
  avg_fpr <- safe_bootstrap(df_derm_combinations$fpr.fpr)  #bootstrapped function
  avg_f1 <- safe_bootstrap(df_derm_combinations$derm_f1.f1) #bootstrapped function
  
  df_avg_derm_accuracy <- data.frame(fpr=avg_fpr, tpr=avg_tpr, derm_f1=avg_f1)
  
  cat(sprintf("Se average of %d panels of %d readers %.1f%% (%.1f, %.1f) \n", nrow(df_derm_combinations), NR_READERS, 100*avg_tpr$value, 100*avg_tpr$lower, 100*avg_tpr$upper))
  cat(sprintf("Sp average of %d panels of %d readers %.1f%% (%.1f, %.1f) \n", nrow(df_derm_combinations), NR_READERS, 100-100*avg_fpr$value, 100-100*avg_fpr$upper, 100-100*avg_fpr$lower))
  
  cat(sprintf("Se algo %.1f%% (%.1f, %.1f) \n", 100*algo_tpr$se, 100*algo_tpr$lower, 100*algo_tpr$upper))
  cat(sprintf("Sp algo %.1f%% (%.1f, %.1f) \n", 100-100*algo_fpr$fpr, 100-100*algo_fpr$upper, 100-100*algo_fpr$lower))
  
  # compared lower_ci of average panel with value of algo
  cat(sprintf("Se: algo > lower_ci avg panel: %s\n", algo_tpr$upper > avg_tpr$lower))
  # for fpr, lower is better
  cat(sprintf("Sp: algo > lower_ci avg panel: %s\n", algo_fpr$lower < avg_fpr$upper))
  
  test_ci_string <- sprintf("%s %s %s %s %s", algo_fpr$lower < avg_fpr$upper, algo_tpr$upper > avg_tpr$lower, 
                            algo_fpr$lower < avg_fpr$upper & algo_tpr$upper > avg_tpr$lower, algo_f1$f1, avg_f1$mean)
  
  # return the string with accuracy numbers
  return(list(ci_string = test_ci_string)) #plt = plt, 
}

# Using cluster based bootstrap
make_roc_algo_derms_with_plt_new <- function(emc_data, tags, error_bars=TRUE, title="", NR_READERS = 3, zoom_roc=FALSE){
  #
  emc_data$algo_test_outcome <- unlist(mapply(test_outcome_from_risk_and_ground_truth, emc_data$SVA_risk, emc_data$Diagnosis_risk)) #Note dermconsensus=ground truth, can be adjusted on diagnose_def (High/low risk)
  labels <- emc_data$Diagnosis_risk == 'High'
  
  se <- se_from_list_of_test_outcomes(emc_data$algo_test_outcome)
  sp <- sp_from_list_of_test_outcomes(emc_data$algo_test_outcome)
  fpr <- fpr_from_list_of_test_outcomes(emc_data$algo_test_outcome)
  print_se_sp("algo", se, sp)
  algo_tpr <- se
  algo_fpr <- fpr
  
  # Individual derms Se/Sp
  derm_tpr <- data.frame()
  derm_fpr <- data.frame()
  for (i in c(1,2,3,4,5,7)) {
    test_outcomes <- unlist(emc_data[paste("worker_",i, sep = "")] )
    
    se <- se_from_list_of_test_outcomes(test_outcomes)
    sp <- sp_from_list_of_test_outcomes(test_outcomes)
    fpr <- fpr_from_list_of_test_outcomes(test_outcomes)
    
    print_se_sp(paste("derm", i), se, sp)
    derm_tpr <- rbind(derm_tpr, se)
    derm_fpr <- rbind(derm_fpr, fpr)
    
  }
  
  # make a roc curve
  pred <- prediction(emc_data$nn_output, labels)
  perf <- performance(pred,"tpr","fpr")
  auc  <- performance(pred, "auc")@y.values[[1]] #new addition
  
  df_algo <- data.frame(fpr=c(perf@x.values[[1]]),
                        tpr=c(perf@y.values[[1]]))
  
  
  df_algo_operating_point_1 <- data.frame(fpr=algo_fpr$fpr, tpr=algo_tpr$se)
  df_algo_operating_point <- data.frame(fpr=algo_fpr, tpr=algo_tpr)
  df_derms <- cbind(tpr=derm_tpr, fpr=derm_fpr)
  
  df_derm_combinations <- se_sp_for_all_panels_of_n_workers(emc_data, tagged_df, NR_READERS)
  
  df_avg_derm_bootstrapped <- calculate_panel_metrics_bootstrap(emc_data)
  
  df_avg_derm_accuracy <- data.frame(fpr.mean = df_avg_derm_bootstrapped$fpr$mean,
                                     fpr.lower = df_avg_derm_bootstrapped$fpr$lower, 
                                     fpr.upper = df_avg_derm_bootstrapped$fpr$upper, 
                                     fpr.N = 0,   #STILL TO ADD!!! df_avg_derm_bootstrapped$N
                                     tpr.mean = df_avg_derm_bootstrapped$se$mean, 
                                     tpr.lower = df_avg_derm_bootstrapped$se$lower, 
                                     tpr.upper = df_avg_derm_bootstrapped$se$upper, 
                                     tpr.N = 0) #STILL TO ADD!!! df_avg_derm_bootstrapped$N
  
  
  if (error_bars) {
    # points per reader
    points_v <- geom_pointrange(data=df_derms, aes(ymin=tpr.lower, ymax=tpr.upper, x=fpr.fpr, y=tpr.se))
    points_h <- geom_pointrange(data=df_derms, aes(xmin=fpr.lower, xmax=fpr.upper, x=fpr.fpr, y=tpr.se))
    
    # algo operating point
    algo_point_v <- geom_pointrange(data=df_algo_operating_point, aes(ymin=tpr.lower, ymax=tpr.upper, x=fpr.fpr, y=tpr.se))
    algo_point_h <- geom_pointrange(data=df_algo_operating_point, aes(xmin=fpr.lower, xmax=fpr.upper, x=fpr.fpr, y=tpr.se))
    
    # average panel
    avg_point_v <- geom_pointrange(data=df_avg_derm_accuracy, aes(ymin=tpr.lower, ymax=tpr.upper, x=fpr.mean, y=tpr.mean))
    avg_point_h <- geom_pointrange(data=df_avg_derm_accuracy, aes(xmin=fpr.lower, xmax=fpr.upper, x=fpr.mean, y=tpr.mean))
    
  }
  else {
    points_v <- geom_point(data=df_derms, aes(x=fpr.fpr, y=tpr.se), shape=35, size=2)
    points_h <- geom_point(data=df_derms, aes(x=fpr.fpr, y=tpr.se), shape=15, size=2)
  }
  
  min_ax <- 0
  if (zoom_roc){
    min_ax <- 0.50
  }
  
  plt <- ggplot(df_algo, aes(x=fpr, y=tpr)) + geom_line() +
    # no error bars for individual readers
    #  points_v + points_h +
    algo_point_v + algo_point_h +
    avg_point_v + avg_point_h +
    geom_point(data=df_derm_combinations, aes(x=fpr.fpr, y=tpr.se, color='Combination 3 readers'), shape=16, size=1) +
    geom_point(data=df_algo_operating_point_1, aes(x=fpr, y=tpr, color='CNN operating point'), shape=16, size=3) +
    #   geom_point(data=df_agg_derms, aes(x=fpr, y=tpr), shape=14, size=3) +
    geom_point(aes(x=df_avg_derm_accuracy$fpr.mean,y=df_avg_derm_accuracy$tpr.mean, color='average panel')) +
    coord_cartesian(xlim=c(0, 1-min_ax), ylim=c(min_ax, 1), expand = FALSE) +
    theme_cowplot() +
    ggtitle(sprintf("%s (AUC = %.3f)", title, auc)) + #ggtitle(title) +
    theme(
      legend.position = c(0.96, 0.04),
      legend.justification = c(1, 0),
      legend.background = element_rect(fill = "white", color = "black"),
      legend.title = element_blank()
    ) +
    
    background_grid() +
    scale_x_continuous(minor_breaks = seq(0 , 1, 0.05), breaks = seq(0, 1, 0.1)) +
    scale_y_continuous(minor_breaks = seq(0 , 1, 0.05), breaks = seq(0, 1, 0.1)) +
    labs(x = "1 - Specificity", y = "Sensitivity")
  
  print(plt)
  # return both the plot and the string with accuracy numbers
  return(list(plt = plt)) #, ci_string = test_ci_string
}

test_threshold_ranges_fixed <- function(emc_df, tagged_df, T0, T2, nr_readers=3){
cat("\n*****************\n")  
emc_df_range <- emc_df[emc_df$nn_output < T0  | emc_df$nn_output > T2,]
cat(sprintf("T0=%.4f T2=%f  in outer area %.1f%%\n", T0, T2, 100*nrow(emc_df_range)/nrow(emc_df)))
th_string = sprintf("3 dermatologist panel and algorithm. T0=%.2f T2=%.2f", T0, T2)
make_roc_algo_derms(emc_df_range, tagged_df, error_bars = TRUE, NR_READERS=nr_readers, title=th_string, zoom_roc=TRUE)

}


plot_aggregation_nr_readers <- function(emc_data, tagged_df) {
  
  plot_list <- list()
  df_list <- list()
  for(nr_readers in c(1,3,5)) {
    legend_combination <- sprintf("combination %d readers", nr_readers)
    if (nr_readers == 1){
      legend_combination = 'individual reader'
    }
    legend_avg <- sprintf("average %d readers ", nr_readers)
    df_derm_combinations <- se_sp_for_all_panels_of_n_workers(emc_data, tagged_df, nr_readers)
  
    se_avg_panel <- mean(df_derm_combinations$tpr.se)
    sd_se_avg_panel <- sd(df_derm_combinations$tpr.se)
    fpr_avg_panel <- mean(df_derm_combinations$fpr.fpr)
    sd_fpr_avg_panel <- sd(df_derm_combinations$fpr.fpr)
    
    cat(sprintf("Se average of %d panels of %d readers %.1f%%\n", nrow(df_derm_combinations), nr_readers, 100*se_avg_panel))
    cat(sprintf("SD Se average of %d panels of %d readers %.1f%%\n", nrow(df_derm_combinations), nr_readers, 100*sd_se_avg_panel)) 
    cat(sprintf("Sp average of %d panels of %d readers %.1f%%\n",  nrow(df_derm_combinations), nr_readers, 100-100*fpr_avg_panel ))
    cat(sprintf("SD Sp average of %d panels of %d readers %.1f%%\n",  nrow(df_derm_combinations), nr_readers, 100*sd_fpr_avg_panel )) 
    
    plt <-  ggplot(data = df_derm_combinations, aes_(x = df_derm_combinations$fpr.fpr, y = df_derm_combinations$tpr.se, color = legend_combination))  + geom_point() +  
    geom_point(aes_(x=fpr_avg_panel,y=se_avg_panel,color=legend_avg)) +
      coord_cartesian(xlim=c(0.,1.), ylim=c(0., 1), expand = FALSE) +
      theme_cowplot() +
      labs(color='') + 
      theme(
        legend.position = c(0.96, 0.04),          
        legend.justification = c(1, 0),
        legend.background = element_rect(fill = "white", color = "black"),
        legend.title = element_blank()
      ) +
      
      background_grid() +
      scale_x_continuous(minor_breaks = seq(0. , 1, 0.1), breaks = seq(0., 1, 0.1)) +
      scale_y_continuous(minor_breaks = seq(0. , 1, 0.1), breaks = seq(0., 1, 0.1)) +
      labs(x = "1 - Specificity", y = "Sensitivity")

    plot_list <- append(plot_list, list(plt))
    df_list[[paste0("panel_", nr_readers)]] <- df_derm_combinations
  }
 
  all_plots <- grid.arrange(grobs = plot_list, nrow = 1)
  
  
  ggsave("plots/roc_aggrregarion_nr_readers.png", plot = all_plots, width = 12, height = 4, dpi = 300)
  
  return(df_list) 
  
} 


plot_aggregation_nr_readers_alternative <- function(emc_data, tagged_df) {
  
  # add algo roc also
  # make a roc curve
  labels <- emc_data$Diagnosis_risk == 'High'
  pred <- prediction(emc_data$nn_output, labels) 
  perf <- performance(pred,"tpr","fpr")
  
  df_algo <- data.frame(fpr=c(perf@x.values[[1]]),
                        tpr=c(perf@y.values[[1]]))
  
  ####
  
  
  ses <- c()
  fprs <- c()
  for(nr_readers in c(1,2,3,4,5,6)) {
    
    df_derm_combinations <- se_sp_for_all_panels_of_n_workers(emc_data, tagged_df, nr_readers)
    
    se_avg_panel <- mean(df_derm_combinations$tpr.se)
    fpr_avg_panel <- mean(df_derm_combinations$fpr.fpr)
    
    ses <- c(ses, se_avg_panel)
    fprs <- c(fprs, fpr_avg_panel)
  }
  print(ses)
  print(fprs)
  df <- data.frame(fpr = fprs, tpr = ses)
  ggplot(df, aes(x = fpr, y = tpr)) +
  geom_point() +
  geom_path() +
  geom_line(df_algo, mapping=aes(x=fpr, y=tpr)) +
  theme_cowplot() 
}



plot_roc_inner_new <- function(emc_data, tags, tlow, thigh){
  emc_subset <- emc_data[emc_data$nn_output > tlow & emc_data$nn_output < thigh,]
  make_roc_algo_derms_with_plt_new(emc_subset, tags, error_bars = TRUE, 
                                   title=sprintf('%.3f < CNN output < %.3f, N=%d', tlow, thigh, nrow(emc_subset)))
  
}

plot_roc_outer_new <- function(emc_data, tags, tlow, thigh){
  emc_subset <- emc_data[emc_data$nn_output <= tlow | emc_data$nn_output >= thigh,]
  make_roc_algo_derms_with_plt_new(emc_subset, tags, error_bars = TRUE, 
                                   title=sprintf('CNN output < %.3f OR > %.3f, N=%d', tlow, thigh, nrow(emc_subset)))
  
}

plot_inner_outer_multiple_tresholds <- function(emc_data, tags){
  pi1 <- plot_roc_inner_new(emc_data, tags, 0.34, 0.87)$plt 
  po1 <- plot_roc_outer_new(emc_data, tags, 0.34, 0.87)$plt 

  pi2 <- plot_roc_inner_new(emc_data, tags, 0.1, 0.9)$plt 
  po2 <- plot_roc_outer_new(emc_data, tags, 0.1, 0.9)$plt 
  
  pi3 <- plot_roc_inner_new(emc_data, tags, 0.025, 0.95)$plt 
  po3 <- plot_roc_outer_new(emc_data, tags, 0.025, 0.95)$plt 
  
  all_plots = grid.arrange(pi1, po1, pi2, po2, pi3, po3,  nrow = 3)
  ggsave("plots/roc_inner_outer.png", plot = all_plots, width = 12, height = 12, dpi = 300)
  
}

plot_inner_outer_optimal_tresholds_new <- function(emc_data, tags, lower_threshold, upper_threshold){
  pi1 <- plot_roc_inner_new(emc_data, tags, lower_threshold, upper_threshold)$plt #0.0-0.32 to 0.87-1.0
  po1 <- plot_roc_outer_new(emc_data, tags, lower_threshold, upper_threshold)$plt 
  
  all_plots = grid.arrange(pi1, po1,  nrow = 2)
  ggsave("plots/roc_inner_outer.png", plot = all_plots, width = 12, height = 12, dpi = 300)
  
}

se_sp_android_ios <- function(emc_data, tags){
  print("-- Android --")
  emc_android <- emc_data[emc_data$Smartphone_type2=='Android',]
  p1 <- make_roc_algo_derms_with_plt_new(emc_android, tags, error_bars = TRUE, 
                                         title = sprintf('Android, N=%d', nrow(emc_android)))$plt #title='Android')$plt
  
  print("-- iOS --")
  emc_ios <- emc_data[emc_data$Smartphone_type2=='iOS',]
  p2 <- make_roc_algo_derms_with_plt_new(emc_ios, tags, error_bars = TRUE, 
                                         title = sprintf('iOS, N=%d', nrow(emc_ios)))$plt #title='iOS')$plt
                      
  all_plots = grid.arrange(p1, p2,  nrow = 1)
  print(all_plots)

  
}

se_sp_aggregated_per_vs_incidence_new <- function(emc_df_sampled, tagged_df) {
  # Define the order of sets and their corresponding incidence percentages
  tagging_sets_in_order <- c('blind_4', 'blind_1', 'blind_3', 'blind_5', 'blind_0', 
                             'blind_10', 'blind_2', 'blind_9', 'blind_7', 'blind_6', 'blind_8')
  study_perc <- c(0, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100)  
  
  # Data frames to store bootstrap results for plotting
  ses_list <- list()
  sps_list <- list()
  
  # Loop through each incidence set
  for (i in seq_along(tagging_sets_in_order)) {
    ts <- tagging_sets_in_order[i]
    perc <- study_perc[i]
    
    # Filter for the current incidence set
    this_set <- emc_df_sampled[emc_df_sampled$set_name == ts, ]
    
    # 1. Run bootstrap on this specific set
    panel_stats <- calculate_panel_metrics_bootstrap(this_set, n_iterations = 10000, NR_READERS = 3)
    
    # 2. Store Sensitivity (Se)
    ses_list[[i]] <- data.frame(
      study_perc = perc,
      mean = panel_stats$se$mean,
      lower = panel_stats$se$lower,
      upper = panel_stats$se$upper
    )
    
    # 3. Store Specificity (1 - FPR)
    sps_list[[i]] <- data.frame(
      study_perc = perc,
      mean = 1 - panel_stats$fpr$mean,
      # Note: For Specificity, lower bound is 1 - upper FPR bound
      lower = 1 - panel_stats$fpr$upper,
      upper = 1 - panel_stats$fpr$lower
    )
  }
  
  # Combine lists into dataframes
  ses <- do.call(rbind, ses_list)
  sps <- do.call(rbind, sps_list)
  
  # --- Linear Models & Plotting ---
  model_se <- lm(mean ~ study_perc, data=ses)
  model_sp <- lm(mean ~ study_perc, data=sps)
  
  print(summary(model_se))
  print(summary(model_sp))
  
  plt <- ggplot() + 
    geom_pointrange(data=ses, aes(x=study_perc, y=mean, ymin=lower, ymax=upper, color='Sensitivity')) + 
    geom_pointrange(data=sps, aes(x=study_perc, y=mean, ymin=lower, ymax=upper, color='Specificity')) + 
    geom_smooth(data=ses, aes(x=study_perc, y=mean, color='Sensitivity'), method="lm", se=FALSE, linetype="dashed", size=0.5) + 
    geom_smooth(data=sps, aes(x=study_perc, y=mean, color='Specificity'), method="lm", se=FALSE, linetype="dashed", size=0.5) + 
    coord_cartesian(xlim=c(0,100), ylim=c(0, 1), expand = FALSE, clip = "off") +
    theme_cowplot() +
    ggtitle('Average reader panel') +
    theme(
      plot.margin = margin(t = 10, r = 20, b = 10, l = 10),
      legend.position = c(0.90, 0.04),          
      legend.justification = c(1, 0),
      legend.title = element_blank()
    ) + 
    labs(y = "Sensitivity / Specificity", x = "Percentage of study photos in set") 
  
  print(plt)
  ggsave("plots/se_sp_vs_incidence_robust.png", plot = plt, width = 8, height = 4, dpi = 300)
  
  return(plt)
}

se_sp_per_worker_per_indicence <- function(emc_data, tags){
  tagging_sets_in_order <- c('blind_4', 'blind_1', 'blind_3', 'blind_5', 'blind_0', 'blind_10', 'blind_2', 'blind_9', 'blind_7', 'blind_6', 'blind_8')

  workers <- c(1,2,3,4,5,7)
  # create a matrix for se for each worker, for each set of incidence
  
  mat = matrix(nrow = length(workers), ncol = length(tagging_sets_in_order))
  
  rownames(mat) <- workers
  colnames(mat) <- tagging_sets_in_order
  

  for (ts in tagging_sets_in_order){
    this_set <- emc_data[emc_data$set_name == ts, ]
    for (w in workers){
      outcomes = test_outcomes_for_worker(this_set, tags, w)
      se <- se_from_list_of_test_outcomes(outcomes)
      sp <- sp_from_list_of_test_outcomes(outcomes)
      mat[as.character(w),ts] <- se$se
    }
  }

  df <- as.data.frame(t(mat))

  colnames(df) <- c('w1', 'w2', 'w3', 'w4', 'w5', 'w7')
  df$x = tagging_sets_in_order
  print(rownames(df))
  plt <- ggplot(data = df, aes(x = factor(rownames(df), levels=rownames(df)), group=1 )) + 
    geom_line(aes(y = w1)) + 
    geom_line(aes(y = w2)) +
    geom_line(aes(y = w3)) +
    geom_line(aes(y = w4)) +
    geom_line(aes(y = w5)) +
    geom_line(aes(y = w7)) +

    labs(y = "") +
    theme_cowplot() 

  print(plt)  
}

se_sp_avg_indi_reader_vs_incidence <- function(emc_df_sampled, tagged_df){
  tagging_sets_in_order <- c('blind_4', 'blind_1', 'blind_3', 'blind_5', 'blind_0', 'blind_10', 'blind_2', 'blind_9', 'blind_7', 'blind_6', 'blind_8')
  #  aai-labeling-set-12-09-22-0 276 %study 39.9%
  #    aai-labeling-set-12-09-22-1 276 %study 10.1%
  #    aai-labeling-set-12-09-22-2 276 %study 60.1%
  #    aai-labeling-set-12-09-22-3 276 %study 19.9%
  #    aai-labeling-set-12-09-22-4 276 %study 0.0%
  #    aai-labeling-set-12-09-22-5 276 %study 30.1%
  #    aai-labeling-set-12-09-22-6 276 %study 89.9%
  #    aai-labeling-set-12-09-22-7 276 %study 80.1%
  #   aai-labeling-set-12-09-22-8 276 %study 100.0%
  #    aai-labeling-set-12-09-22-9 276 %study 69.9%
  #    aai-labeling-set-12-09-22-10 286 %study 50.0%
  
  study_perc <- c(0, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100)  
  # Aggregate 3 derms
  
  ses <- data.frame()
  sps <- data.frame()
  for (ts in tagging_sets_in_order){
    
    this_set <- emc_df_sampled[emc_df_sampled$set_name == ts, ]

    
    df_derm_combinations <- calc_sens_spec_sep_derm(this_set) #[,c("tpr.tpr","tpr.lower","tpr.upper","tpr.N","fpr.fpr","fpr.lower","fpr.upper", "fpr.N")]
    # df_derm_combinations <- df_derm_combinations[,c("tpr.se","tpr.lower","tpr.upper","tpr.N","fpr.fpr","fpr.lower","fpr.upper", "fpr.N")]
    
    avg_tpr <- safe_bootstrap(df_derm_combinations$tpr.tpr) #bootstrapped function
    avg_fpr <- safe_bootstrap(1-df_derm_combinations$fpr.fpr) #bootstrapped function
    
    
    ses <- rbind(ses, avg_tpr)
    sps <- rbind(sps, avg_fpr)
  }
  
  
  ses <- cbind(study_perc=study_perc, se = ses)
  sps <- cbind(study_perc=study_perc, sp = sps)
  print(ses)
  print(sps)
  
  # Fit linear models for sensitivity and specificity
  model_se <- lm(se.mean ~ study_perc, data=ses)
  model_sp <- lm(sp.mean ~ study_perc, data=sps)
  
  # Print summary statistics for the trendlines
  print(summary(model_se))  # Summary for sensitivity trendline
  print(summary(model_sp))  # Summary for specificity trendline
  
  points_se <-geom_pointrange(data=ses, aes(ymin=se.lower, ymax=se.upper, x=study_perc, y=se.mean, color='Sensitivity ')) 
  points_sp <-geom_pointrange(data=sps, aes(ymin=sp.lower, ymax=sp.upper, x=study_perc, y=sp.mean, color='Specificity ')) 
  
  plt <- ggplot() + 
    points_se + 
    points_sp +
    geom_smooth(data=ses, aes(x=study_perc, y=se.mean, color='Sensitivity'), method="lm", se=FALSE, size=0.5, linetype="dashed") +
    geom_smooth(data=sps, aes(x=study_perc, y=sp.mean, color='Specificity'), method="lm", se=FALSE, size=0.5, linetype="dashed") +
    coord_cartesian(xlim=c(0,100), ylim=c(0, 1), expand = FALSE) +
    theme_cowplot() +
    ggtitle('The average individual dermatologist') + #Sensitivity and Specificity of
    theme(
      legend.position = c(0.90, 0.04),          
      legend.justification = c(1, 0),
      legend.title = element_blank()
    ) + 
    labs(y = "Sensitivity / Specificity", x = "Percentage of study photos in set")  
  
  print(plt)
  return(plt)
  
  ggsave("plots/se_sp_vs_incidence.png", plot = plt, width = 8, height = 4, dpi = 300)  
  
}

se_sp_algo_vs_incidence <- function(emc_df_sampled, tagged_df){
  tagging_sets_in_order <- c('blind_4', 'blind_1', 'blind_3', 'blind_5', 'blind_0', 'blind_10', 'blind_2', 'blind_9', 'blind_7', 'blind_6', 'blind_8')
  #  aai-labeling-set-12-09-22-0 276 %study 39.9%
  #    aai-labeling-set-12-09-22-1 276 %study 10.1%
  #    aai-labeling-set-12-09-22-2 276 %study 60.1%
  #    aai-labeling-set-12-09-22-3 276 %study 19.9%
  #    aai-labeling-set-12-09-22-4 276 %study 0.0%
  #    aai-labeling-set-12-09-22-5 276 %study 30.1%
  #    aai-labeling-set-12-09-22-6 276 %study 89.9%
  #    aai-labeling-set-12-09-22-7 276 %study 80.1%
  #   aai-labeling-set-12-09-22-8 276 %study 100.0%
  #    aai-labeling-set-12-09-22-9 276 %study 69.9%
  #    aai-labeling-set-12-09-22-10 286 %study 50.0%
  
  study_perc <- c(0, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100)  
  
  ses <- data.frame()
  sps <- data.frame()
  for (ts in tagging_sets_in_order){
    
    this_set <- emc_df_sampled[emc_df_sampled$set_name == ts, ]

    se  <- se_from_list_of_test_outcomes(this_set$algo_test_outcome)
    fpr <- fpr_from_list_of_test_outcomes(this_set$algo_test_outcome)
    
    avg_tpr <- data.frame(mean = se$se,   lower = se$lower,  upper = se$upper, N = se$N)
    avg_fpr <- data.frame(mean = fpr$fpr, upper = fpr$lower, lower = fpr$upper, N = fpr$N)
 
    ses <- rbind(ses, avg_tpr)
    sps <- rbind(sps, avg_fpr)
  }
  
  
  ses <- cbind(styudy_perc=study_perc, se = ses)
  sps <- cbind(study_perc=study_perc, sp = sps)
  sps$sp.mean <- 1-sps$sp.mean
  sps$sp.lower <- 1-sps$sp.lower
  sps$sp.upper <- 1-sps$sp.upper
  print(ses)
  print(sps)
  
  # Fit linear models for sensitivity and specificity
  model_se <- lm(se.mean ~ study_perc, data=ses)
  model_sp <- lm(sp.mean ~ study_perc, data=sps)
  
  # Print summary statistics for the trendlines
  print(summary(model_se))  # Summary for sensitivity trendline
  print(summary(model_sp))  # Summary for specificity trendline
  
  points_se <-geom_pointrange(data=ses, aes(ymin=se.lower, ymax=se.upper, x=study_perc, y=se.mean, color='Sensitivity ')) 
  points_sp <-geom_pointrange(data=sps, aes(ymin=sp.lower, ymax=sp.upper, x=study_perc, y=sp.mean, color='Specificity ')) 
  
  plt <- ggplot() + 
    points_se + 
    points_sp +
    geom_smooth(data=ses, aes(x=study_perc, y=se.mean, color='Sensitivity'), method="lm", se=FALSE, size=0.5, linetype="dashed") +
    geom_smooth(data=sps, aes(x=study_perc, y=sp.mean, color='Specificity'), method="lm", se=FALSE, size=0.5, linetype="dashed") +
    coord_cartesian(xlim=c(0,100), ylim=c(0, 1), expand = FALSE) +
    theme_cowplot() +
    ggtitle('The CNN') + #Sensitivity and Specificity of t
    theme(
      legend.position = c(0.90, 0.04),          
      legend.justification = c(1, 0),
      legend.title = element_blank()
    ) + 
    labs(y = "Sensitivity / Specificity", x = "Percentage of study photos in set")  
  
  print(plt)
  return(plt)
  
  ggsave("plots/se_sp_vs_incidence.png", plot = plt, width = 8, height = 4, dpi = 300)  
  
}

se_sp_combined_vs_incidence_new <- function(emc_df_sampled, lower_threshold, upper_threshold) {
  
  tagging_sets_in_order <- c('blind_4', 'blind_1', 'blind_3', 'blind_5', 'blind_0', 
                             'blind_10', 'blind_2', 'blind_9', 'blind_7', 'blind_6', 'blind_8')
  study_perc <- c(0, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100)  
  
  ses <- data.frame()
  sps <- data.frame()
  
  for (ts in tagging_sets_in_order) {
    
    # 1. Subset the data for the current percentage set
    this_set <- emc_df_sampled[emc_df_sampled$set_name == ts, ]
    
    # 2. Run the new optimal AI+Derm bootstrapping function
    # Note: 10,000 iterations * 11 sets will take a moment to run. 
    boot_metrics <- calc_sens_spec_optimal2_new(
      emc_df_sampled = this_set, 
      lower_threshold = lower_threshold, 
      upper_threshold = upper_threshold, 
      n_iterations = 10000
    )
    
    # 3. Format Sensitivity (TPR) directly from the returned row
    this_se <- data.frame(
      se.mean  = boot_metrics$tpr.tpr,
      se.lower = boot_metrics$tpr.lower,
      se.upper = boot_metrics$tpr.upper
    )
    
    # 4. Format Specificity (1 - FPR) 
    # Remember: lower FPR bound becomes upper SP bound, and vice versa
    this_sp <- data.frame(
      sp.mean  = 1 - boot_metrics$fpr.fpr,
      sp.lower = 1 - boot_metrics$fpr.upper, 
      sp.upper = 1 - boot_metrics$fpr.lower  
    )
    
    ses <- rbind(ses, this_se)
    sps <- rbind(sps, this_sp)
  }
  
  # Bind the x-axis variable
  ses <- cbind(study_perc = study_perc, ses)
  sps <- cbind(study_perc = study_perc, sps)
  
  print("--- SENSITIVITY ---")
  print(ses)
  print("--- SPECIFICITY ---")
  print(sps)
  
  # Fit linear models for sensitivity and specificity
  model_se <- lm(se.mean ~ study_perc, data=ses)
  model_sp <- lm(sp.mean ~ study_perc, data=sps)
  
  # Print summary statistics for the trendlines
  print(summary(model_se))  
  print(summary(model_sp))  
  
  # Build Plot Components
  points_se <- geom_pointrange(data=ses, aes(ymin=se.lower, ymax=se.upper, x=study_perc, y=se.mean, color='Sensitivity')) 
  points_sp <- geom_pointrange(data=sps, aes(ymin=sp.lower, ymax=sp.upper, x=study_perc, y=sp.mean, color='Specificity')) 
  
  plt <- ggplot() + 
    points_se + 
    points_sp +
    geom_smooth(data=ses, aes(x=study_perc, y=se.mean, color='Sensitivity'), method="lm", se=FALSE, linewidth=0.5, linetype="dashed") +
    geom_smooth(data=sps, aes(x=study_perc, y=sp.mean, color='Specificity'), method="lm", se=FALSE, linewidth=0.5, linetype="dashed") +
    coord_cartesian(xlim=c(0,100), ylim=c(0, 1), expand = FALSE) +
    theme_cowplot() +
    ggtitle('The augmented service') + 
    theme(
      legend.position = c(0.90, 0.04),          
      legend.justification = c(1, 0),
      legend.title = element_blank()
    ) + 
    labs(y = "Sensitivity / Specificity", x = "Percentage of study photos in set")  
  
  print(plt)
  
  ggsave("plots/se_sp_vs_incidence.png", plot = plt, width = 8, height = 4, dpi = 300)  
  
  return(plt)
}