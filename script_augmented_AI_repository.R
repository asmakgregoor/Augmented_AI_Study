# Augmented AI#
# Version: cleaned for publication #
# Authors: A.M. Smak Gregoor, T. Sangers, H. van der Molen, J. Staal #

# First (manually) set working directory to source file location

################################################################################
################################################################################
#######                    Clean and load datasets                        ######
################################################################################
################################################################################

# Define USE_FAKE_FILES
# TRUE: builds the dataset from the reader tag file only (clinical + production photos,
#       ground truth = reader consensus). Used for the production-data Sankey (Figure 5).
# FALSE: uses the clinical study database (histopathology/clinical ground truth).
#       Used for all accuracy analyses.
USE_FAKE_FILES = FALSE 

# Define BLINDED and SIMUALTED
BLINDED = TRUE #set either to TRUE or FALSE depending on whether to perform analyses with blinded or unblinded tagged set
SIMULATED = TRUE #Set to TRUE when running analyses on a simulated dataset

#adjust directory in install required packages before running
source('install_required_packages_repository.R')

if (SIMULATED) {
  source('simulated_datasets_repository.R')

} else {
  source('datasets_repository.R')
}

source('plot_functions_repository.R')
source('panel_functions_repository.R')

dfs <- getDataSets(use_fake_files = USE_FAKE_FILES, blinded = BLINDED)
emc_df_all <- dfs$emc_df
tagged_df <- dfs$tagged_d  

##Make sure pigmented aligns across datasets##
pigmented <- read.csv("listofpigmented.csv")

emc_df_all$pigmented <- emc_df_all$Assessment_ID_app %in% pigmented[pigmented$majority_pigmented==TRUE,]$id
tagged_df$majority_pigmented <- tagged_df$id %in% pigmented[pigmented$majority_pigmented==TRUE,]$id

set.seed(24)
emc_df_sampled <- emc_df_all %>%
  dplyr::group_by(lesion_identifier) %>%
  dplyr::slice_sample(n=1)

if (USE_FAKE_FILES){
  emc_df_sampled <- emc_df_all
}

## To ensure the same lesions are sampled in the blinded and unblinded set, create a fixed list of ID's ##
if (BLINDED) {
  wd <- getwd()
  file_name <- file.path(wd, "list_of_assessmentids_sampled_blinded.csv")
  write.csv(emc_df_sampled, file_name, row.names = FALSE)
} else {
  subset_assessmentids <- read.csv("list_of_assessmentids_sampled_blinded.csv")
  emc_df_sampled <- subset(emc_df_all, emc_df_all$Assessment_ID_app %in% subset_assessmentids$Assessment_ID_app)
}

# Additionally exclude assessments that were tagged as unassesable in either blinded or unblinded set #
blinded <- read.csv("blinded_tagged_unassessable.csv")
unblinded <- read.csv("unblinded_tagged_unassessable.csv")
remove <- unique(rbind(blinded, unblinded))


emc_df_all      <- subset(emc_df_all, (emc_df_all$Assessment_ID_app %in% remove$x)==FALSE)
emc_df_sampled  <- subset(emc_df_sampled, (emc_df_sampled$Assessment_ID_app %in% remove$x)==FALSE)
tagged_df       <- subset(tagged_df, (tagged_df$id %in% remove$x)==FALSE)

rm(blinded)
rm(unblinded)
rm(remove)
rm(pigmented)

# now we have three DFs, one with all EMC assessments, one with a random unique sample of lesions of EMC assessments, one with all tags merged with the ground truth diagnosis


################################################################################
###################      Create Baseline table      ############################
################################################################################

## Create supplemental table 6 #
source('baselines table1_repository.R')

#write.xlsx(x = table1_studydata, file = "table1_studydata.xlsx",
#                      col.names = TRUE, row.names = TRUE, append = FALSE)

################################################################################
################################################################################
######################### Reader evaluation ####################################
################################################################################
################################################################################

################################################################################
####### For each seperate derm check differences in blinded vs unblinded ######
################################################################################

list_for_contingencytable <- emc_df_sampled[,c("Assessment_ID_app", "Diagnosis_risk", 
                                               "algo_test_outcome", "worker_1", "worker_2", "worker_3", 
                                               "worker_4", "worker_5", "worker_7")]

#Save blinded or unblinded version #
if (BLINDED) {
  wd <- getwd()
  file_name <- file.path(wd, "blinded_list_for_contingencytable.csv")
  write.csv(list_for_contingencytable, file_name, row.names = FALSE)
} else {
  wd <- getwd()
  file_name <- file.path(wd, "unblinded_list_for_contingencytable.csv")
  write.csv(list_for_contingencytable, file_name, row.names = FALSE)
}

# Get both the blinded and unblinded version #
blinded_list_for_contingencytable <- read.csv("blinded_list_for_contingencytable.csv" , header = TRUE)
blinded_list_for_contingencytable$blinded <- TRUE
unblinded_list_for_contingencytable <- read.csv("unblinded_list_for_contingencytable.csv" , header = TRUE)
unblinded_list_for_contingencytable$blinded <- FALSE

list_contingency_table <- merge(blinded_list_for_contingencytable, unblinded_list_for_contingencytable, by="Assessment_ID_app", all=TRUE)

# List of workers
workers <- c("worker_1", "worker_2", "worker_3", "worker_4", "worker_5", "worker_7")

# Apply function to all workers
# Generates supplemental table 7
derms_blind_unblind <- do.call(rbind, lapply(workers, calculate_worker_stats))

################################################################################
#################    inter-rater reliability (Fleiss’ κ)    ####################
################################################################################

reader_cols <- paste0("should_visit_", c(1, 2, 3, 4, 5, 7))
ratings_data <- as.data.frame(emc_df_sampled)[, reader_cols]

# Calculate Fleiss' Kappa
kappa_results <- kappam.fleiss(ratings_data, detail = TRUE)

print(kappa_results)

################################################################################
#################           reader aggregation          ########################
################################################################################

#Supplemental Figure 4
plot_aggregation_nr_readers(emc_df_sampled, tagged_df)

panel_dfs <- plot_aggregation_nr_readers(emc_df_sampled, tagged_df)
DATA_SUPPLEMENTAL_FIGURE_4 <- bind_rows(panel_dfs, .id = "panel")

# SAVE DATA AS SUPPLEMENTARY DATA Supplemental FIGURE 4
# wd <- getwd()
# file_name <- file.path(wd, "Supplementary data/DATA_SUPPLEMENTAL_FIGURE_4.csv")
# write.csv(DATA_SUPPLEMENTAL_FIGURE_4, file_name, row.names = FALSE)

################################################################################
################################################################################
############################ Algo and derms ####################################
################################################################################
################################################################################

make_roc_algo_derms_with_plt_new(emc_df_sampled, tagged_df, error_bars = TRUE, title ='All') 

se_sp_android_ios(emc_df_all, tagged_df)

# study vs. production roc curves (with aggregated derms as label)
if (USE_FAKE_FILES) {
  emc_df_algo_study_data_only <- emc_df_sampled[emc_df_sampled$data_source=='study',]
  make_roc_algo_derms(emc_df_algo_study_data_only, tagged_df, title='study')
  emc_df_algo_study_data_only <- emc_df_sampled[emc_df_sampled$data_source=='production',]
  make_roc_algo_derms(emc_df_algo_study_data_only, tagged_df, title='production')
}


################################################################################
################################################################################
#######    Define threshold combinations and perform 5-fold validation    ######
################################################################################
################################################################################

threshold_combinations <-augmented_over_thresholds(emc_df_sampled, n_iterations = 10000)

# write.csv(threshold_combinations, file="threshold_augmentedservice_bootstrapped.csv")
# threshold_combinations <- read.csv(file="threshold_augmentedservice_bootstrapped.csv", header=TRUE, sep=",")

#Add column with workload reduction as a percentage #
perc_outers <- function(emc_df) {  
  step <- 0.01
  T0s <- seq(step, 0.4, by = step)
  T2s <- seq(0.8, 1.0 - step, by = step)
  
  Ts <- expand.grid(T0s, T2s)
  
  # find ids for each T0-T2 combination
  ids_images <- apply(Ts, 1, function(x) emc_df$nn_output <= x[1] | emc_df$nn_output >= x[2], simplify = FALSE)
  perc_outers_vec <- sapply(ids_images, function(x) sum(x) / nrow(emc_df) * 100)
  
  result <- data.frame(
    Results = "RESULTS", 
    lower_threshold = Ts[, 1], 
    upper_threshold = Ts[, 2], 
    perc_outer_range = perc_outers_vec
  )
  
  return(result)
}

perc_out <- perc_outers(emc_df_sampled)

#Merge into threshold_combinations dataframe
threshold_combinations <- merge(threshold_combinations, perc_out, by=c("lower_threshold", "upper_threshold"))

## Additionally add in %FN column
threshold_combinations$FN_combined <- 1 - threshold_combinations$tpr.tpr

#Plot tpr, fpr and f1 score across ranges
dat.x <- xtabs(fpr.fpr ~ lower_threshold + upper_threshold, threshold_combinations)
corplot <- corrplot(dat.x, method = 'color', is.corr = FALSE, col = rev(COL2('RdBu', 200))[80:160], tl.col = "black")

dat.x <- xtabs(tpr.tpr ~ lower_threshold + upper_threshold, threshold_combinations)
corplot <- corrplot(dat.x, method = 'color', is.corr = FALSE, col = rev(COL2('RdBu', 200))[80:160], tl.col = "black")

dat.x <- xtabs(f1.f1 ~ lower_threshold + upper_threshold, threshold_combinations)
corplot <- corrplot(dat.x, method = 'color', is.corr = FALSE, col = rev(COL2('RdBu', 200))[80:160], tl.col = "black")

#calculate F1 score derms and CNN on whole dataset
overal_scores <- calc_sens_spec_algo_derm_new(emc_df_sampled)

threshold_combinations$f1_derms <- overal_scores[overal_scores$category=="avg_derm",]$f1.f1
threshold_combinations$f1_cnn <-   overal_scores[overal_scores$category=="algo",]$f1.f1

## Generates Figure 2a.
threshold_combinations$delta_f1_comb_derm <- threshold_combinations$f1.f1 - threshold_combinations$f1_derms
dat.x <- xtabs(delta_f1_comb_derm ~ lower_threshold + upper_threshold, threshold_combinations)
corplot <- corrplot(dat.x, method = 'color', is.corr = FALSE, col = rev(COL2('RdBu', 200))[80:160], tl.col = "black")

# SAVE DATA AS SUPPLEMENTARY DATA FIGURE 2A
DATA_SUPPLEMENTAL_FIGURE_2A <- dat.x
wd <- getwd()
file_name <- file.path(wd, "Supplementary data/DATA_SUPPLEMENTAL_FIGURE_2A.csv")
write.csv(DATA_SUPPLEMENTAL_FIGURE_2A, file_name, row.names = FALSE)

##Make a separate plot showing the delta F1 against the workload reduction
## Generates Supplemental figure 6
ggplot(threshold_combinations, aes(x=delta_f1_comb_derm, y=perc_outer_range)) +
  geom_point()+
  scale_y_continuous(limits = c(0, 100), position = "right", expand = c(0, 0))+
  scale_x_continuous(limits = c(0, -0.05), expand = c(0, 0)) +
  labs(
    x = "Delta F1 score",
    y = "Workload reduction (%)") +
  theme_cowplot()

# SAVE DATA AS SUPPLEMENTARY DATA SUPPLEMENTAL FIGURE 6
DATA_SUPPLEMENTAL_FIGURE_6 <- threshold_combinations[,c("delta_f1_comb_derm", "perc_outer_range")]
wd <- getwd()
file_name <- file.path(wd, "Supplementary data/DATA_SUPPLEMENTAL_FIGURE_6.csv")
write.csv(DATA_SUPPLEMENTAL_FIGURE_6, file_name, row.names = FALSE)

# Plot cases/controls against NN-distribution #
# Generates supplemental Figure 7
ggplot(emc_df_sampled, aes(nn_output, colour=Diagnosis_risk)) +
  geom_freqpoly()+
  scale_color_discrete(
    name = "Ground truth",
    labels = c("Malignant", "Benign"))+
  scale_y_continuous(limits=c(0, 350), expand = c(0, 0))+ #limits = c(0, 275), 
  scale_x_continuous(limits=c(0, 1), expand = c(0, 0)) + #limits = c(0, 1.1), 
  theme_cowplot()


## Identify thresholds when evaluating a "clinically" defensible margin.
# You can't look just at sensitivity, because the FPR becomes to high
# Therefore defined as two percentage point boundary on  both

# Define percentage point boundary of 2
margin <- 0.02

# Sensitivity floor (Must be HIGHER than this)
derm_se <- overal_scores$tpr.tpr[overal_scores$category == "avg_derm"] # Mean panel sensitivity
se_floor <- derm_se - margin 

# FPR ceiling (Must be LOWER than this)
derm_fpr <- overal_scores$fpr.fpr[overal_scores$category == "avg_derm"] # Mean panel FPR  
fpr_ceiling <- derm_fpr + margin 

# Filter for thresholds that conform BOTH metrics
safe_thresholds <- threshold_combinations[
  threshold_combinations$tpr.tpr >= se_floor & 
    threshold_combinations$fpr.fpr <= fpr_ceiling, 
]

# Select the one that maximizes workload reduction
maximal_workload_reduction <- safe_thresholds[which.max(safe_thresholds$perc_outer_range), ]

print(maximal_workload_reduction)


## Evaluate spread using K-fold validation 
final_cv_results <- run_5fold_cv_augmented(emc_df_sampled)
cat(sprintf("\nAverage Selected Thresholds -> Lower: %.2f (SD: %.2f), Upper: %.2f (SD: %.2f)", 
            mean(final_cv_results$Train_Lower), sd(final_cv_results$Train_Lower),
            mean(final_cv_results$Train_Upper), sd(final_cv_results$Train_Upper)))


lower_threshold <- 0.21
upper_threshold <- 0.93
  
################################################################################
################################################################################
######################### Prevalence impact ####################################
################################################################################
################################################################################

se_sp_per_worker_per_indicence(emc_df_sampled, tagged_df)

## Generates Supplemental Figure 5##
## Performance stratified per prevalence for different settings

#Supplemental Figure 5a
#Individual derms
plot_indi <- se_sp_avg_indi_reader_vs_incidence(emc_df_sampled, tagged_df)

#Supplemental Figure 5b
#Algorithm
plot_algo <- se_sp_algo_vs_incidence(emc_df_sampled, tagged_df)

#Supplemental Figure 5c
# Avg panel of 3 derms
plot_panel <- se_sp_aggregated_per_vs_incidence_new(emc_df_sampled, tagged_df) 

#Supplemental Figure 5d
#Combined service
plot_combined  <- se_sp_combined_vs_incidence_new(emc_df_sampled, lower_threshold = lower_threshold, upper_threshold = upper_threshold)

# Combine into facetted plot
plots <- list(plot_indi, plot_algo, plot_panel, plot_combined)
fig <- plot_grid(plotlist=plots,
                 labels=c("(a)", "(b)", "(c)", "(d)"))

png("plots/prevalenceplot.png", width = 4500, height = 3000, res = 450, type = "cairo-png")
fig
dev.off()


#SAVE DATA AS SUPPLEMENTARY DATA SUPPLEMENTAL FIGURE 5
extract_prevalence_data <- function(plt, panel, service) {
  get_layer <- function(i, metric) {
    d <- as.data.frame(plt$layers[[i]]$data)
    data.frame(
      panel      = panel,
      service    = service,
      metric     = metric,
      study_perc = d[[grep("perc",   names(d))[1]]],
      estimate   = d[[grep("mean$",  names(d))[1]]],
      lower      = d[[grep("lower$", names(d))[1]]],
      upper      = d[[grep("upper$", names(d))[1]]]
    )
  }
  rbind(get_layer(1, "Sensitivity"), get_layer(2, "Specificity"))
}

DATA_SUPPLEMENTAL_FIGURE_5 <- rbind(
  extract_prevalence_data(plot_indi,     "(a)", "Average individual reader"),
  extract_prevalence_data(plot_algo,     "(b)", "CNN"),
  extract_prevalence_data(plot_panel,    "(c)", "Average panel of 3 readers"),
  extract_prevalence_data(plot_combined, "(d)", "Augmented service")
)

wd <- getwd()
file_name <- file.path(wd, "Supplementary data/DATA_SUPPLEMENTAL_FIGURE_5.csv")
write.csv(DATA_SUPPLEMENTAL_FIGURE_5, file_name, row.names = FALSE)

################################################################################
################################################################################
############## ROC curves for different thresholds #############################
################################################################################
################################################################################

# ROC curves for different thresholds in one plot
plot_inner_outer_multiple_tresholds(emc_df_sampled, tagged_df)

# Generates panels b. and c. of figure 2
# ROC curves optimal threshold in one plot
inner_outer_plot <- plot_inner_outer_optimal_tresholds_new(emc_df_sampled, tagged_df, lower_threshold=lower_threshold, upper_threshold=upper_threshold) 


################################################################################
################################################################################
####################### Accuracy at inner and outer ranges   ###################
################################################################################
################################################################################

##Generates numbers in the abstract##

#Sens/spec CNN and reader panel outer range (<0.21 en > 0.93)
df_algo_derms1 <- calc_sens_spec_algo_derm_new(emc_df_sampled[emc_df_sampled$nn_output<lower_threshold|emc_df_sampled$nn_output>upper_threshold,]) 
df_algo_derms1$range <- "outer"

#Sens/spec CNN and reader panel inner range (>0.21 en < 0.93)
df_algo_derms2 <- calc_sens_spec_algo_derm_new(emc_df_sampled[emc_df_sampled$nn_output>=lower_threshold&emc_df_sampled$nn_output<=upper_threshold,])
df_algo_derms2$range <- "inner"

df_overall_accuracy <- rbind(df_algo_derms1, df_algo_derms2)

#Generate printable results
df_overall_accuracy_printable <- df_overall_accuracy
df_overall_accuracy_printable$sens <- paste(round(100*df_overall_accuracy_printable$tpr.tpr, 2),
                                            "% (95% CI ",
                                            round(100*df_overall_accuracy_printable$tpr.lower, 2),
                                            "% - ",
                                            round(100*df_overall_accuracy_printable$tpr.upper, 2),
                                            "%)",
                                            sep="")

df_overall_accuracy_printable$spec <- paste(round(100*(1-df_overall_accuracy_printable$fpr.fpr), 2),
                                            "% (95% CI ",
                                            round(100*(1-df_overall_accuracy_printable$fpr.upper), 2),
                                            "% - ",
                                            round(100*(1-df_overall_accuracy_printable$fpr.lower), 2),
                                            "%)",
                                            sep="")

final <- df_overall_accuracy_printable[,c("category", "range", "sens", "spec")]

################################################################################
################################################################################
############## Additional figure including overall accuracies ###################
################################################################################
################################################################################

df_sep_derms <- calc_sens_spec_sep_derm(emc_df_sampled) # Total dataset
df_sep_derms$category <- paste(df_sep_derms$category, rownames(df_sep_derms), sep="_")

df_algo_derms <- calc_sens_spec_algo_derm_new(emc_df_sampled) # Total dataset 
df_algo_derms <- df_algo_derms[,c("fpr.fpr", "fpr.lower", "fpr.upper","fpr.N",
                                  "tpr.tpr", "tpr.lower", "tpr.upper", "tpr.N",
                                  "category")]

df_combined <- calc_sens_spec_optimal2_new(emc_df_sampled, lower_threshold = lower_threshold, upper_threshold = upper_threshold) # Total dataset 
df_combined <- df_combined[,c("fpr.fpr", "fpr.lower", "fpr.upper","fpr.N",
                              "tpr.tpr", "tpr.lower", "tpr.upper", "tpr.N",
                              "category")]

df_overall_accuracy <- rbind(df_sep_derms, df_algo_derms)
# df_overall_accuracy <- df_overall_accuracy[,c("fpr.fpr", "fpr.lower", "fpr.upper",
#                                               "tpr.tpr", "tpr.lower", "tpr.upper", 
#                                               "category")]

df_overall_accuracy <- rbind(df_overall_accuracy, df_combined)

#Save blinded or unblinded version #
if (BLINDED) {
  wd <- getwd()
  file_name <- file.path(wd, "blinded_df_overall_accuracy.csv")
  write.csv(df_overall_accuracy, file_name, row.names = FALSE)
} else {
  wd <- getwd()
  file_name <- file.path(wd, "unblinded_df_overall_accuracy.csv")
  write.csv(df_overall_accuracy, file_name, row.names = FALSE)
}

# Get both the blinded and unblinded version #
set1 <- read.csv("blinded_df_overall_accuracy.csv" , header = TRUE)
set1$blinded <- TRUE
set2 <- read.csv("unblinded_df_overall_accuracy.csv" , header = TRUE)
set2$blinded <- FALSE

df_overall_accuracy <- rbind(set1, set2)
# Into easily readable formatted result
df_overall_accuracy_printable <- df_overall_accuracy
df_overall_accuracy_printable$sens <- paste(round(100*df_overall_accuracy_printable$tpr.tpr, 2),
                                            "% (95% CI ",
                                            round(100*df_overall_accuracy_printable$tpr.lower, 2),
                                            "% - ",
                                            round(100*df_overall_accuracy_printable$tpr.upper, 2),
                                            "%)",
                                            sep="")

df_overall_accuracy_printable$spec <- paste(round(100*(1-df_overall_accuracy_printable$fpr.fpr), 2),
                                            "% (95% CI ",
                                            round(100*(1-df_overall_accuracy_printable$fpr.upper), 2),
                                            "% - ",
                                            round(100*(1-df_overall_accuracy_printable$fpr.lower), 2),
                                            "%)",
                                            sep="")

df_overall_accuracy_printable[,c("sens", "spec", "category", "blinded")]



# Create a forest plot #
sens <- df_overall_accuracy[c("tpr.tpr", "tpr.lower", "tpr.upper", "category", "blinded")]

sens$combined_estimate <- paste(round((sens$tpr.tpr*100), 2),
                                " (",
                                round((sens$tpr.lower*100), 2),
                                " - ",
                                round((sens$tpr.upper*100), 2),
                                ")",
                                sep = "")

spec <- df_overall_accuracy[c("fpr.fpr", "fpr.lower", "fpr.upper", "category", "blinded")]

spec$fpr.fpr <- 1 - spec$fpr.fpr
spec$fpr.lower <- 1 - spec$fpr.lower
spec$fpr.upper <- 1 - spec$fpr.upper

spec$combined_estimate <- paste(round((spec$fpr.fpr*100), 2),
                                " (",
                                round((spec$fpr.upper*100), 2),
                                " - ",
                                round((spec$fpr.lower*100), 2),
                                ")",
                                sep = "")


create_forest_plots <- function(data, 
                                subgroup_col = "diagnosis", 
                                subgroup_levels = NULL, 
                                title_suffix = "subgroup", 
                                save_filename = NULL, 
                                # Using inches
                                width_in = 14,            
                                height_in = 8,           
                                res = 300) {             
  
  # 1. Prepare Data
  df <- data
  names(df)[names(df) == subgroup_col] <- "subgroup"
  
  if (!is.null(subgroup_levels)) {
    
    df$subgroup <- factor(df$subgroup, levels = rev(subgroup_levels))
  } else {
    df$subgroup <- as.factor(df$subgroup)
  }
  
  # 2. Prepare Sensitivity Data 
  sens <- df[c("subgroup", "tpr.tpr", "tpr.lower", "tpr.upper", "tpr.N", "blinded")]
  sens$category <- paste(sens$category, sens$blinded, sep = "_")
  sens$label_text <- sprintf("%.2f (%.2f-%.2f), N=%d", sens$tpr.tpr, sens$tpr.lower, sens$tpr.upper, sens$tpr.N)
  
  # 3. Prepare Specificity Data
  spec <- df[c("subgroup", "fpr.fpr", "fpr.lower", "fpr.upper", "fpr.N", "blinded")]
  spec$category <- paste(spec$category, spec$blinded, sep = "_")
  # Transform FPR to Specificity
  spec$fpr.fpr <- 1 - spec$fpr.fpr
  spec$fpr.lower <- 1 - spec$fpr.lower
  spec$fpr.upper <- 1 - spec$fpr.upper
  spec$label_text <- sprintf("%.2f (%.2f-%.2f), N=%d", spec$fpr.fpr, spec$fpr.upper, spec$fpr.lower, spec$fpr.N)
  
  # Build Sensitivity Plot
  fp_sens <- ggplot(data=sens, aes(x=subgroup, y=tpr.tpr, ymin=tpr.lower, ymax=tpr.upper, color=category)) +
    geom_pointrange(position=position_dodge(width = 0.5)) +
    geom_text(aes(y = 1.05, label = label_text, group = category), 
              color = "black", position = position_dodge(width = 0.5), 
              hjust = 0, size = 3, show.legend = FALSE) + 
    scale_x_discrete(labels=c("combined_service"="Augmented service",
                              "algo"="CNN",
                              "avg_derm"="Average panel of readers",
                              "Seperate derm_6"="Reader 6",
                              "Seperate derm_5"="Reader 5",
                              "Seperate derm_4"="Reader 4",
                              "Seperate derm_3"="Reader 3",
                              "Seperate derm_2"="Reader 2",
                              "Seperate derm_1"="Reader 1"))+
    
    scale_y_continuous(breaks = seq(0, 1, 0.25), 
                       limits = c(0, 1), 
                       expand = c(0, 0),
                       oob = scales::rescale_none 
    ) +  
    coord_flip(clip = "off") +
    
    xlab("") + ylab("Mean (95% CI)") +
    theme_cowplot() +
    ggtitle(paste("Sensitivity per", title_suffix)) + 
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      plot.margin = margin(t = 10, r = 110, b = 10, l = 10), # Space for N= text
      axis.line.x = element_line()
    ) + 
    scale_color_discrete(name = NULL, labels=c("Unblinded", "Blinded"))  #, labels=c("CNN", "Avg panel (unblinded)", "Avg panel (blinded)", "Augmented service")
  
  # Build Specificity Plot
  fp_spec <- ggplot(data=spec, aes(x=subgroup, y=fpr.fpr, ymin=fpr.upper, ymax=fpr.lower, color=category)) +
    geom_pointrange(position=position_dodge(width = 0.5)) +
    geom_text(aes(y = 1.05, label = label_text, group = category), 
              color = "black", position = position_dodge(width = 0.5), 
              hjust = 0, size = 3, show.legend = FALSE) +
    scale_x_discrete(labels=c("combined_service"="Augmented service",
                              "algo"="CNN",
                              "avg_derm"="Average panel of readers",
                              "Seperate derm_6"="Reader 6",
                              "Seperate derm_5"="Reader 5",
                              "Seperate derm_4"="Reader 4",
                              "Seperate derm_3"="Reader 3",
                              "Seperate derm_2"="Reader 2",
                              "Seperate derm_1"="Reader 1")) +
    
    scale_y_continuous(breaks = seq(0, 1, 0.25), 
                       limits = c(0, 1), 
                       expand = c(0, 0),
                       oob = scales::rescale_none 
    ) +  
    coord_flip(clip = "off") +
    
    xlab("") + ylab("Mean (95% CI)") +
    theme_cowplot() +
    ggtitle(paste("Specificity per", title_suffix)) + 
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      plot.margin = margin(t = 10, r = 130, b = 10, l = 10),
      axis.line.x = element_line()
    ) + 
    scale_color_discrete(name = NULL, labels=c("Unblinded", "Blinded")) #, labels=c("CNN", "Avg panel (unblinded)", "Avg panel (blinded)", "Augmented service")
  
  # 4. Extract Legend & Clean Plots
  shared_legend <- get_legend(fp_sens + theme(legend.position = "right"))
  fp_sens_clean <- fp_sens + theme(legend.position = "none")
  fp_spec_clean <- fp_spec + theme(legend.position = "none")
  
  # 5. Combine Everything
  plot_row <- plot_grid(fp_sens_clean, NULL, fp_spec_clean, 
                        labels = c("(a)", "", "(b)"), 
                        ncol = 3, 
                        rel_widths = c(1, 0.1, 1)) # Slightly wider spacer
  
  final_plot <- plot_grid(plot_row, shared_legend, 
                          ncol = 2, 
                          rel_widths = c(2, 0.4)) 
  
  # 6. Save 
  if (!is.null(save_filename)) {
    ggsave(
      filename = save_filename,
      plot = final_plot,
      width = width_in,
      height = height_in,
      dpi = res,
      bg = "white"
    )
  }
  
  return(final_plot)
}

## Generates Figure 3
create_forest_plots(
  data = df_overall_accuracy,
  subgroup_col = "category", 
  subgroup_levels = c("Seperate derm_1", "Seperate derm_2",  "Seperate derm_3", 
                      "Seperate derm_4", "Seperate derm_5", "Seperate derm_6",    
                      "avg_derm",  "algo", "combined_service"),
  title_suffix ="service",
  save_filename = "plots/overall_verified_service.png",
  width_in = 18,           
  height_in = 12,           
  res = 300
)

#SAVE DATA AS SUPPLEMENTARY DATA FIGURE 3
DATA_FIGURE_3 <- df_overall_accuracy
wd <- getwd()
file_name <- file.path(wd, "Supplementary data/DATA_FIGURE_3.csv")
write.csv(DATA_FIGURE_3, file_name, row.names = FALSE)

################################################################################
################################################################################
####################### Subgroups analyses diagnoses   #########################
################################################################################
################################################################################

# Algorithm alone
# Panel 3 telederm
# Combined service
# (both blinded and unbinded)


# Categories sensitivity
df1 <- calc_sens_spec_algo_derm_new(emc_df_sampled[emc_df_sampled$finaldiagnose_cluster=="BCC"|
                                          emc_df_sampled$finaldiagnose_cluster=="malignant other"|
                                          emc_df_sampled$finaldiagnose_cluster=="MM"|
                                          emc_df_sampled$finaldiagnose_cluster=="PCC"|
                                          emc_df_sampled$finaldiagnose_cluster=="Pre-malignant",]) # All (pre-)malignant
df1$diagnosis <- "All (pre-)malignant"

df2 <- calc_sens_spec_algo_derm_new(emc_df_sampled[emc_df_sampled$finaldiagnose_cluster=="BCC"|
                                          emc_df_sampled$finaldiagnose_cluster=="malignant other"|
                                          emc_df_sampled$finaldiagnose_cluster=="MM"|
                                          emc_df_sampled$finaldiagnose_cluster=="PCC",]) # All malignant
df2$diagnosis <- "All malignant"

df3 <- calc_sens_spec_algo_derm_new(emc_df_sampled[emc_df_sampled$finaldiagnose_cluster=="MM",]) # Melanoma
df3$diagnosis <- "Melanoma"

df4 <- calc_sens_spec_algo_derm_new(emc_df_sampled[emc_df_sampled$finaldiagnose_cluster=="PCC",]) # cSCC
df4$diagnosis <- "cSCC"

df5 <- calc_sens_spec_algo_derm_new(emc_df_sampled[emc_df_sampled$finaldiagnose_cluster=="BCC",]) # BCC
df5$diagnosis <- "BCC"

df6 <- calc_sens_spec_algo_derm_new(emc_df_sampled[emc_df_sampled$finaldiagnose=="Actinic keratosis",]) # AK
df6$diagnosis <- "AK"

# Categories specificity
df7 <- calc_sens_spec_algo_derm_new(emc_df_sampled[emc_df_sampled$finaldiagnose_cluster=="Benign",])# All benign lesions
df7$diagnosis <- "All benign lesions"

df8 <- calc_sens_spec_algo_derm_new(emc_df_sampled[emc_df_sampled$finaldiagnose=="acral nevus"|
                                          emc_df_sampled$finaldiagnose=="Blue naevus"|
                                          emc_df_sampled$finaldiagnose=="Deep penetrating naevus"|
                                          emc_df_sampled$finaldiagnose=="dermale naevus"|
                                          emc_df_sampled$finaldiagnose=="Lentigo solaris"|
                                          emc_df_sampled$finaldiagnose=="Naevus naevocellularis"|
                                          emc_df_sampled$finaldiagnose=="papillomateuze naevus"|
                                          emc_df_sampled$finaldiagnose=="Papillomateuze naevus",])# Benign nevi
df8$diagnosis <- "Benign neavi"

df9 <- calc_sens_spec_algo_derm_new(emc_df_sampled[emc_df_sampled$finaldiagnose=="Inverted keratosis"|
                                          emc_df_sampled$finaldiagnose=="Seborrheic keratosis"|
                                          emc_df_sampled$finaldiagnose=="Verruca seborroica",])# SK?
df9$diagnosis <- "SK"

df10 <- calc_sens_spec_algo_derm_new(emc_df_sampled[emc_df_sampled$finaldiagnose=="Angioma",])# Angioma
df10$diagnosis <- "Angioma"


df11 <- calc_sens_spec_algo_derm_new(emc_df_sampled[emc_df_sampled$finaldiagnose=="Lentigo solaris",])# Lentigo solaris
df11$diagnosis <- "Lentigo solaris"

# Both sensitivity and specificity
df12 <- calc_sens_spec_algo_derm_new(emc_df_sampled[emc_df_sampled$pigmented==TRUE,]) # Pigmented
df12$diagnosis <- "Pigmented"

df13 <- calc_sens_spec_algo_derm_new(emc_df_sampled[emc_df_sampled$pigmented==FALSE,]) # Unpigmented
df13$diagnosis <- "Unpigmented"

secondary_analysis_6 <- rbind(df1, df2, df3, df4, df5, df6, df7, df8, df9, df10, df11, df12, df13)

rm(df1, df2, df3, df4, df5, df6, df7, df8, df9, df10, df11, df12, df13)

##### NEXT CALCULATE FOR OPTIMAL/AUGMENTED SERVICE #########

# Categories sensitivity
df1 <- calc_sens_spec_optimal2_new(emc_df_sampled[emc_df_sampled$finaldiagnose_cluster=="BCC"|
                                                 emc_df_sampled$finaldiagnose_cluster=="malignant other"|
                                                 emc_df_sampled$finaldiagnose_cluster=="MM"|
                                                 emc_df_sampled$finaldiagnose_cluster=="PCC"|
                                                 emc_df_sampled$finaldiagnose_cluster=="Pre-malignant",], 
                               lower_threshold=lower_threshold, upper_threshold=upper_threshold) # All (pre-)malignant

df1$diagnosis <- "All (pre-)malignant"

df2 <- calc_sens_spec_optimal2_new(emc_df_sampled[emc_df_sampled$finaldiagnose_cluster=="BCC"|
                                                 emc_df_sampled$finaldiagnose_cluster=="malignant other"|
                                                 emc_df_sampled$finaldiagnose_cluster=="MM"|
                                                 emc_df_sampled$finaldiagnose_cluster=="PCC",], 
                               lower_threshold=lower_threshold, upper_threshold=upper_threshold) # All malignant
df2$diagnosis <- "All malignant"

df3 <- calc_sens_spec_optimal2_new(emc_df_sampled[emc_df_sampled$finaldiagnose_cluster=="MM",], 
                               lower_threshold=lower_threshold, upper_threshold=upper_threshold) # Melanoma
df3$diagnosis <- "Melanoma"

df4 <- calc_sens_spec_optimal2_new(emc_df_sampled[emc_df_sampled$finaldiagnose_cluster=="PCC",], 
                               lower_threshold=lower_threshold, upper_threshold=upper_threshold) # cSCC
df4$diagnosis <- "cSCC"

df5 <- calc_sens_spec_optimal2_new(emc_df_sampled[emc_df_sampled$finaldiagnose_cluster=="BCC",], 
                               lower_threshold=lower_threshold, upper_threshold=upper_threshold) # BCC
df5$diagnosis <- "BCC"

df6 <- calc_sens_spec_optimal2_new(emc_df_sampled[emc_df_sampled$finaldiagnose=="Actinic keratosis",], 
                               lower_threshold=lower_threshold, upper_threshold=upper_threshold) # AK
df6$diagnosis <- "AK"

# Categories specificity
df7 <- calc_sens_spec_optimal2_new(emc_df_sampled[emc_df_sampled$finaldiagnose_cluster=="Benign",], 
                               lower_threshold=lower_threshold, upper_threshold=upper_threshold)# All benign lesions
df7$diagnosis <- "All benign lesions"

df8 <- calc_sens_spec_optimal2_new(emc_df_sampled[emc_df_sampled$finaldiagnose=="acral nevus"|
                                                 emc_df_sampled$finaldiagnose=="Blue naevus"|
                                                 emc_df_sampled$finaldiagnose=="Deep penetrating naevus"|
                                                 emc_df_sampled$finaldiagnose=="dermale naevus"|
                                                 emc_df_sampled$finaldiagnose=="Lentigo solaris"|
                                                 emc_df_sampled$finaldiagnose=="Naevus naevocellularis"|
                                                 emc_df_sampled$finaldiagnose=="papillomateuze naevus"|
                                                 emc_df_sampled$finaldiagnose=="Papillomateuze naevus",], 
                               lower_threshold=lower_threshold, upper_threshold=upper_threshold)# Benign nevi
df8$diagnosis <- "Benign neavi"

df9 <- calc_sens_spec_optimal2_new(emc_df_sampled[emc_df_sampled$finaldiagnose=="Inverted keratosis"|
                                                 emc_df_sampled$finaldiagnose=="Seborrheic keratosis"|
                                                 emc_df_sampled$finaldiagnose=="Verruca seborroica",], 
                               lower_threshold=lower_threshold, upper_threshold=upper_threshold)# SK
df9$diagnosis <- "SK"


df10 <- calc_sens_spec_optimal2_new(emc_df_sampled[emc_df_sampled$finaldiagnose=="Angioma",], 
                                lower_threshold=lower_threshold, upper_threshold=upper_threshold)# Angioma
df10$diagnosis <- "Angioma"


df11 <- calc_sens_spec_optimal2_new(emc_df_sampled[emc_df_sampled$finaldiagnose=="Lentigo solaris",], 
                                lower_threshold=lower_threshold, upper_threshold=upper_threshold)# Lentigo solaris
df11$diagnosis <- "Lentigo solaris"

# Both sensitivity and specificity
df12 <- calc_sens_spec_optimal2_new(emc_df_sampled[emc_df_sampled$pigmented==TRUE,], 
                                lower_threshold=lower_threshold, upper_threshold=upper_threshold) # Pigmented
df12$diagnosis <- "Pigmented"

df13 <- calc_sens_spec_optimal2_new(emc_df_sampled[emc_df_sampled$pigmented==FALSE,], 
                                lower_threshold=lower_threshold, upper_threshold=upper_threshold) # Unpigmented
df13$diagnosis <- "Unpigmented"

secondary_analysis_6 <- secondary_analysis_6[,c("fpr.fpr", "fpr.lower", "fpr.upper", "fpr.N",
                                               "tpr.tpr", "tpr.lower", "tpr.upper", "tpr.N",
                                               "category", "diagnosis")]
secondary_analysis_6_2 <- rbind(df1, df2, df3, df4, df5, df6, df7, df8, df9, df10, df11, df12, df13)
secondary_analysis_6_2 <- secondary_analysis_6_2[,c("fpr.fpr", "fpr.lower", "fpr.upper", "fpr.N",
                                                "tpr.tpr", "tpr.lower", "tpr.upper", "tpr.N",
                                                "category", "diagnosis")]

secondary_analysis_6 <- rbind(secondary_analysis_6, secondary_analysis_6_2)

if (BLINDED) {
  wd <- getwd()
  file_name <- file.path(wd, "blinded_secondary_analysis_6.csv")
  write.csv(secondary_analysis_6, file_name, row.names = FALSE)
} else {
  wd <- getwd()
  file_name <- file.path(wd, "unblinded_secondary_analysis_6.csv")
  write.csv(secondary_analysis_6, file_name, row.names = FALSE)
}

# Get both the blinded and unblinded version #
set1 <- read.csv("blinded_secondary_analysis_6.csv" , header = TRUE)
set1$blinded <- TRUE
set2 <- read.csv("unblinded_secondary_analysis_6.csv" , header = TRUE)
set2$blinded <- FALSE
set2 <- subset(set2, set2$category=="avg_derm")

secondary_analysis_6 <- rbind(set1, set2)
# Into easily readable formatted result
secondary_analysis_6_printable <- secondary_analysis_6
secondary_analysis_6_printable$sens <- paste(round(100*secondary_analysis_6_printable$tpr.tpr, 2),
                                            "% (95% CI ",
                                            round(100*secondary_analysis_6_printable$tpr.lower, 2),
                                            "% - ",
                                            round(100*secondary_analysis_6_printable$tpr.upper, 2),
                                            "%)",
                                            sep="")

secondary_analysis_6_printable$spec <- paste(round(100*(1-secondary_analysis_6_printable$fpr.fpr), 2),
                                            "% (95% CI ",
                                            round(100*(1-secondary_analysis_6_printable$fpr.upper), 2),
                                            "% - ",
                                            round(100*(1-secondary_analysis_6_printable$fpr.lower), 2),
                                            "%)",
                                            sep="")

check <- secondary_analysis_6_printable[,c("sens", "spec", "category", "diagnosis" , "blinded")]

# Create a forest plot #
sens <- secondary_analysis_6[c("tpr.tpr", "tpr.lower", "tpr.upper", "category", "diagnosis", "blinded")]
sens <- subset(sens, sens$diagnosis=="All (pre-)malignant"|
               sens$diagnosis=="All malignant"|
               sens$diagnosis=="Melanoma"|
               sens$diagnosis=="cSCC"|
               sens$diagnosis=="BCC"|
               sens$diagnosis=="AK"|
               sens$diagnosis=="Pigmented"|
               sens$diagnosis=="Unpigmented")

sens$category <- paste(sens$category, sens$blinded, sep = "_")

spec <- secondary_analysis_6[c("fpr.fpr", "fpr.lower", "fpr.upper", "category", "diagnosis", "blinded")]
spec <- subset(spec, spec$diagnosis=="All benign lesions"|
                 spec$diagnosis=="Benign neavi"|
                 spec$diagnosis=="Lentigo solaris"|
                 spec$diagnosis=="SK"|
                 spec$diagnosis=="Angioma"|
                 spec$diagnosis=="Pigmented"|
                 spec$diagnosis=="Unpigmented")

spec$category <- paste(spec$category, spec$blinded, sep = "_")

spec$fpr.fpr <- 1 - spec$fpr.fpr
spec$fpr.lower <- 1 - spec$fpr.lower
spec$fpr.upper <- 1 - spec$fpr.upper

create_forest_plots <- function(data, 
                                subgroup_col = "diagnosis", 
                                subgroup_levels = NULL, 
                                title_suffix = "subgroup", 
                                save_filename = NULL, 
                                # Using inches for ggsave 
                                width_in = 14,            
                                height_in = 8,           
                                res = 300) {             
  
  # 1. Prepare Data
  df <- secondary_analysis_6
  names(df)[names(df) == subgroup_col] <- "subgroup"
  
  if (!is.null(subgroup_levels)) {
    
    df$subgroup <- factor(df$subgroup, levels = rev(subgroup_levels))
  } else {
    df$subgroup <- as.factor(df$subgroup)
  }
  
  # 2. Prepare Sensitivity Data 
  sens <- df[c("subgroup", "tpr.tpr", "tpr.lower", "tpr.upper", "tpr.N", "category", "blinded")]
  sens$category <- paste(sens$category, sens$blinded, sep = "_")
  sens$label_text <- sprintf("%.2f (%.2f-%.2f), N=%d", sens$tpr.tpr, sens$tpr.lower, sens$tpr.upper, sens$tpr.N)
  sens <- subset(sens, sens$subgroup=="All (pre-)malignant"|
                   sens$subgroup=="All malignant"|
                   sens$subgroup=="Melanoma"|
                   sens$subgroup=="cSCC"|
                   sens$subgroup=="BCC"|
                   sens$subgroup=="AK"|
                   sens$subgroup=="Pigmented"|
                   sens$subgroup=="Unpigmented")
  
  # 3. Prepare Specificity Data
  spec <- df[c("subgroup", "fpr.fpr", "fpr.lower", "fpr.upper", "fpr.N", "category", "blinded")]
  spec$category <- paste(spec$category, spec$blinded, sep = "_")
  # Transform FPR to Specificity
  spec$fpr.fpr <- 1 - spec$fpr.fpr
  spec$fpr.lower <- 1 - spec$fpr.lower
  spec$fpr.upper <- 1 - spec$fpr.upper
  spec$label_text <- sprintf("%.2f (%.2f-%.2f), N=%d", spec$fpr.fpr, spec$fpr.upper, spec$fpr.lower , spec$fpr.N)
  spec <- subset(spec, spec$subgroup=="All benign lesions"|
                   spec$subgroup=="Benign neavi"|
                   spec$subgroup=="Lentigo solaris"|
                   spec$subgroup=="SK"|
                   spec$subgroup=="Angioma"|
                   spec$subgroup=="Pigmented"|
                   spec$subgroup=="Unpigmented")
  
  # Build Sensitivity Plot
  fp_sens <- ggplot(data=sens, aes(x=factor(subgroup, level=c("Unpigmented", "Pigmented", 
                                                               "AK", "BCC", "cSCC", "Melanoma", 
                                                               "All malignant", "All (pre-)malignant")), 
                                                               y=tpr.tpr, ymin=tpr.lower, ymax=tpr.upper, color=category)) +
    geom_pointrange(position=position_dodge(width = 0.5)) +
    geom_text(aes(y = 1.05, label = label_text, group = category), 
              color = "black", position = position_dodge(width = 0.5), 
              hjust = 0, size = 3, show.legend = FALSE) + 
    # scale_x_discrete(labels=c("combined_service"="Augmented service",
    #                           "algo"="CNN",
    #                           "avg_derm"="Average panel of readers",
    #                           "Seperate derm_6"="Reader 6",
    #                           "Seperate derm_5"="Reader 5",
    #                           "Seperate derm_4"="Reader 4",
    #                           "Seperate derm_3"="Reader 3",
    #                           "Seperate derm_2"="Reader 2",
    #                           "Seperate derm_1"="Reader 1"))+
    
    scale_y_continuous(breaks = seq(0, 1, 0.25), 
                       limits = c(0, 1), 
                       expand = c(0, 0),
                       oob = scales::rescale_none 
    ) +  
    coord_flip(clip = "off") +
    
    xlab("") + ylab("Mean (95% CI)") +
    theme_cowplot() +
    ggtitle(paste("Sensitivity per", title_suffix)) + 
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      plot.margin = margin(t = 10, r = 110, b = 10, l = 10), # Space for N= text
      axis.line.x = element_line()
    ) + 
    scale_color_discrete(name = NULL, labels=c("CNN", 
                                               "Average panel of readers (unblinded)",  
                                               "Average panel of readers (blinded)",
                                               "Augmented service"))  #, labels=c("CNN", "Avg panel (unblinded)", "Avg panel (blinded)", "Augmented service")
  
  # Build Specificity Plot
  fp_spec <- ggplot(data=spec, aes(x=factor(subgroup, level = c("Unpigmented", "Pigmented", 
                                                                 "Angioma", "SK", "Lentigo solaris" , 
                                                                 "Benign neavi" ,"All benign lesions")),
                                   y=fpr.fpr, ymin=fpr.upper, ymax=fpr.lower, color=category)) +
    geom_pointrange(position=position_dodge(width = 0.5)) +
    geom_text(aes(y = 1.05, label = label_text, group = category), 
              color = "black", position = position_dodge(width = 0.5), 
              hjust = 0, size = 3, show.legend = FALSE) +
    # scale_x_discrete(labels=c("combined_service"="Augmented service",
    #                           "algo"="CNN",
    #                           "avg_derm"="Average panel of readers",
    #                           "Seperate derm_6"="Reader 6",
    #                           "Seperate derm_5"="Reader 5",
    #                           "Seperate derm_4"="Reader 4",
    #                           "Seperate derm_3"="Reader 3",
    #                           "Seperate derm_2"="Reader 2",
    #                           "Seperate derm_1"="Reader 1")) +
    
    scale_y_continuous(breaks = seq(0, 1, 0.25), 
                       limits = c(0, 1), 
                       expand = c(0, 0),
                       oob = scales::rescale_none 
    ) +  
    coord_flip(clip = "off") +
    
    xlab("") + ylab("Mean (95% CI)") +
    theme_cowplot() +
    ggtitle(paste("Specificity per", title_suffix)) + 
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      plot.margin = margin(t = 10, r = 130, b = 10, l = 10),
      axis.line.x = element_line()
    ) + 
    scale_color_discrete(name = NULL, labels=c("CNN", 
                                               "Average panel of readers (unblinded)",  
                                               "Average panel of readers (blinded)",
                                               "Augmented service")) #, labels=c("CNN", "Avg panel (unblinded)", "Avg panel (blinded)", "Augmented service")
  
  # 4. Extract Legend & Clean Plots
  shared_legend <- get_legend(fp_sens + theme(legend.position = "right"))
  fp_sens_clean <- fp_sens + theme(legend.position = "none")
  fp_spec_clean <- fp_spec + theme(legend.position = "none")
  
  # 5. Combine Everything
  plot_row <- plot_grid(fp_sens_clean, NULL, fp_spec_clean, 
                        labels = c("(a)", "", "(b)"), 
                        ncol = 3, 
                        rel_widths = c(1, 0.1, 1)) # Slightly wider spacer
  
  final_plot <- plot_grid(plot_row, shared_legend, 
                          ncol = 2, 
                          rel_widths = c(2, 0.4)) 
  
  # 6. Save 
  
  #settings
  save_filename = "plots/diagnosis_subgroups.png" 
  width_in = 20          
  height_in = 12           
  res = 350
  
  if (!is.null(save_filename)) {
    ggsave(
      filename = save_filename,
      plot = final_plot,
      width = width_in,
      height = height_in,
      dpi = res,
      bg = "white"
    )
  }
  
  return(final_plot)
}

#Generates Figure 4
create_forest_plots(
  data = secondary_analysis_6,
  subgroup_col = "diagnosis",
  subgroup_levels = c(c("All (pre-)malignant", "All malignant", "Melanoma", "cSCC", "BCC", "AK",
                        "Unpigmented", "Pigmented", "Angioma", "SK", "Lentigo solaris" ,
                        "Benign neavi" ,"All benign lesions")),
  title_suffix ="service",
  save_filename = "plots/diagnosis_subgroups.png",
  width_in = 18,           
  height_in = 12,           
  res = 300
)

# SAVE DATA AS SUPPLEMENTARY DATA FIGURE 4
DATA_FIGURE_4 <- secondary_analysis_6
wd <- getwd()
file_name <- file.path(wd, "Supplementary data/DATA_FIGURE_4.csv")
write.csv(DATA_FIGURE_4, file_name, row.names = FALSE)


################################################################################
#################   Subgroup analyses users characteristics   ##################
#################      skin tone (Fitzpatrick), age, sex    ####################
################################################################################

# Performance by skin tone (Fitzpatrick)
df1 <- calc_sens_spec_algo_derm_new(emc_df_sampled[emc_df_sampled$Fitzpatrick_skintype=="1",]) # 1
df1$diagnosis <- "1"

df2 <- calc_sens_spec_algo_derm_new(emc_df_sampled[emc_df_sampled$Fitzpatrick_skintype=="2",]) # 2
df2$diagnosis <- "2"

df3 <- calc_sens_spec_algo_derm_new(emc_df_sampled[emc_df_sampled$Fitzpatrick_skintype=="3",]) # 3
df3$diagnosis <- "3"

df4 <- calc_sens_spec_algo_derm_new(emc_df_sampled[emc_df_sampled$Fitzpatrick_skintype=="4",]) # 4
df4$diagnosis <- "4"

df5 <- calc_sens_spec_algo_derm_new(emc_df_sampled[emc_df_sampled$Fitzpatrick_skintype=="Not available",]) # Not available
df5$diagnosis <- "Not available"

#combined/augmented service
df6 <- calc_sens_spec_optimal2_new(emc_df_sampled[emc_df_sampled$Fitzpatrick_skintype=="1",], 
                                   lower_threshold=lower_threshold, upper_threshold=upper_threshold) # 1
df6$diagnosis <- "1"

df7 <- calc_sens_spec_optimal2_new(emc_df_sampled[emc_df_sampled$Fitzpatrick_skintype=="2",], 
                                   lower_threshold=lower_threshold, upper_threshold=upper_threshold) # 2
df7$diagnosis <- "2"

df8 <- calc_sens_spec_optimal2_new(emc_df_sampled[emc_df_sampled$Fitzpatrick_skintype=="3",], 
                                   lower_threshold=lower_threshold, upper_threshold=upper_threshold) # 3
df8$diagnosis <- "3"

df9 <- calc_sens_spec_optimal2_new(emc_df_sampled[emc_df_sampled$Fitzpatrick_skintype=="4",], 
                                   lower_threshold=lower_threshold, upper_threshold=upper_threshold) # 4
df9$diagnosis <- "4"

df10 <- calc_sens_spec_optimal2_new(emc_df_sampled[emc_df_sampled$Fitzpatrick_skintype=="Not available",], 
                                    lower_threshold=lower_threshold, upper_threshold=upper_threshold) # Not available
df10$diagnosis <- "Not available"

skintype_subgroups1 <- rbind(df1, df2, df3, df4, df5)
skintype_subgroups1 <- skintype_subgroups1[,c("fpr.fpr", "fpr.lower", "fpr.upper", "fpr.N",
                                              "tpr.tpr", "tpr.lower", "tpr.upper", "tpr.N",
                                              "category", "diagnosis")]#

skintype_subgroups2 <- rbind(df6, df7, df8, df9, df10)
skintype_subgroups2 <- skintype_subgroups2[,c("fpr.fpr", "fpr.lower", "fpr.upper", "fpr.N",
                                              "tpr.tpr", "tpr.lower", "tpr.upper", "tpr.N",
                                              "category", "diagnosis")]#

skintype_subgroups <- rbind(skintype_subgroups1, skintype_subgroups2)



skintype_subgroups$sens <- paste(round(100*skintype_subgroups$tpr.tpr, 2),
                                 "% (95% CI ",
                                 round(100*skintype_subgroups$tpr.lower, 2),
                                 "% - ",
                                 round(100*skintype_subgroups$tpr.upper, 2),
                                 "%)",
                                 sep="")

skintype_subgroups$spec <- paste(round(100*(1-skintype_subgroups$fpr.fpr), 2),
                                 "% (95% CI ",
                                 round(100*(1-skintype_subgroups$fpr.upper), 2),
                                 "% - ",
                                 round(100*(1-skintype_subgroups$fpr.lower), 2),
                                 "%)",
                                 sep="")

check <- skintype_subgroups[,c("sens", "spec", "category", "diagnosis")]
check <- check %>% arrange(diagnosis)

if (BLINDED) {
  wd <- getwd()
  file_name <- file.path(wd, "blinded_skintype_subgroup.csv")
  write.csv(skintype_subgroups, file_name, row.names = FALSE)
} else {
  wd <- getwd()
  file_name <- file.path(wd, "unblinded_skintype_subgroup.csv")
  write.csv(skintype_subgroups, file_name, row.names = FALSE)
}

# Get both the blinded and unblinded version #
set1 <- read.csv("blinded_skintype_subgroup.csv" , header = TRUE)
set1$blinded <- TRUE
set2 <- read.csv("unblinded_skintype_subgroup.csv" , header = TRUE)
set2$blinded <- FALSE
set2 <- subset(set2, set2$category=="avg_derm")

skintype_subgroups <- rbind(set1, set2)

# Create a forest plot #
create_forest_plots <- function(data, 
                                subgroup_col = "diagnosis", 
                                subgroup_levels = NULL, 
                                title_suffix = "subgroup", 
                                save_filename = NULL, 
                                # Using inches for ggsave 
                                width_in = 14,            
                                height_in = 8,           
                                res = 300) {             
  
  # 1. Prepare Data
  df <- data
  names(df)[names(df) == subgroup_col] <- "subgroup"
  
  if (!is.null(subgroup_levels)) {
    
    df$subgroup <- factor(df$subgroup, levels = rev(subgroup_levels))
  } else {
    df$subgroup <- as.factor(df$subgroup)
  }
  
  # 2. Prepare Sensitivity Data 
  sens <- df[c("tpr.tpr", "tpr.lower", "tpr.upper", "tpr.N", "category", "subgroup", "blinded")]
  sens$category <- paste(sens$category, sens$blinded, sep = "_")
  sens$label_text <- sprintf("%.2f (%.2f-%.2f), N=%d", sens$tpr.tpr, sens$tpr.lower, sens$tpr.upper, sens$tpr.N)
  
  # 3. Prepare Specificity Data
  spec <- df[c("fpr.fpr", "fpr.lower", "fpr.upper", "fpr.N", "category", "subgroup", "blinded")]
  spec$category <- paste(spec$category, spec$blinded, sep = "_")
  # Transform FPR to Specificity
  spec$spec <- 1 - spec$fpr.fpr
  spec$spec.lower <- 1 - spec$fpr.upper
  spec$spec.upper <- 1 - spec$fpr.lower 
  spec$label_text <- sprintf("%.2f (%.2f-%.2f), N=%d", spec$spec, spec$spec.lower, spec$spec.upper, spec$fpr.N)
  
  # Build Sensitivity Plot
  fp_sens <- ggplot(data=sens, aes(x=subgroup, y=tpr.tpr, ymin=tpr.lower, ymax=tpr.upper, color=category)) +
    geom_pointrange(position=position_dodge(width = 0.5)) +
    geom_text(aes(y = 1.05, label = label_text, group = category), 
              color = "black", position = position_dodge(width = 0.5), 
              hjust = 0, size = 3, show.legend = FALSE) + 
    
    scale_y_continuous(breaks = seq(0, 1, 0.25), 
                       limits = c(0, 1), 
                       expand = c(0, 0),
                       oob = scales::rescale_none 
    ) +  
    coord_flip(clip = "off") +
    
    xlab("") + ylab("Mean (95% CI)") +
    theme_cowplot() +
    ggtitle(paste("Sensitivity per", title_suffix)) + 
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      plot.margin = margin(t = 10, r = 110, b = 10, l = 10), # Space for N= text
      axis.line.x = element_line()
    ) + 
    scale_color_discrete(name = NULL,
                         labels=c("CNN", "Avg panel (unblinded)", 
                                  "Avg panel (blinded)", "Augmented service")) 
  
  # Build Specificity Plot
  fp_spec <- ggplot(data=spec, aes(x=subgroup, y=spec, ymin=spec.lower, ymax=spec.upper, color=category)) +
    geom_pointrange(position=position_dodge(width = 0.5)) +
    geom_text(aes(y = 1.05, label = label_text, group = category), 
              color = "black", position = position_dodge(width = 0.5), 
              hjust = 0, size = 3, show.legend = FALSE) +
    
    scale_y_continuous(breaks = seq(0, 1, 0.25), 
                       limits = c(0, 1), 
                       expand = c(0, 0),
                       oob = scales::rescale_none 
    ) +  
    coord_flip(clip = "off") +
    
    xlab("") + ylab("Mean (95% CI)") +
    theme_cowplot() +
    ggtitle(paste("Specificity per", title_suffix)) + 
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      plot.margin = margin(t = 10, r = 130, b = 10, l = 10),
      axis.line.x = element_line()
    ) + 
    scale_color_discrete(name = NULL,
                         labels=c("CNN", "Avg panel (unblinded)", 
                                  "Avg panel (blinded)", "Augmented service")) 
  
  # 4. Extract Legend & Clean Plots
  shared_legend <- get_legend(fp_sens + theme(legend.position = "right"))
  fp_sens_clean <- fp_sens + theme(legend.position = "none")
  fp_spec_clean <- fp_spec + theme(legend.position = "none")
  
  # 5. Combine Everything
  plot_row <- plot_grid(fp_sens_clean, NULL, fp_spec_clean, 
                        labels = c("(a)", "", "(b)"), 
                        ncol = 3, 
                        rel_widths = c(1, 0.1, 1)) # Slightly wider spacer
  
  final_plot <- plot_grid(plot_row, shared_legend, 
                          ncol = 2, 
                          rel_widths = c(2, 0.4)) 
  
  # 6. Save 
  if (!is.null(save_filename)) {
    ggsave(
      filename = save_filename,
      plot = final_plot,
      width = width_in,
      height = height_in,
      dpi = res,
      bg = "white"
    )
  }
  
  return(final_plot)
}

# Generates supplemental figure 8
create_forest_plots(
  data = skintype_subgroups,
  subgroup_col = "diagnosis", 
  subgroup_levels = c("1", "2", "3", "4", "Not available"),
  title_suffix ="skintype",
  save_filename = "plots/skintype_plot.png",
  width_in = 14,          
  height_in = 8,           
  res = 300
)

# SAVE DATA AS SUPPLEMENTARY DATA SUPPLEMENTAL FIGURE 8
DATA_SUPPLEMENTAL_FIGURE_8 <- skintype_subgroups
wd <- getwd()
file_name <- file.path(wd, "Supplementary data/DATA_SUPPLEMENTAL_FIGURE_8.csv")
write.csv(DATA_SUPPLEMENTAL_FIGURE_8, file_name, row.names = FALSE)

# Performance by age#
plot(as.factor(emc_df_sampled$Age), type= "h") #check distribution

quantile(emc_df_sampled$Age)

emc_df_sampled <- emc_df_sampled %>%
  mutate(age_cluster=case_when(Age<=55~"1",
                               (Age>55 & Age<=69)~"2",
                               (Age>69 & Age<=77)~"3",
                               Age>77~"4"))

table(emc_df_sampled$age_cluster)

df1 <- calc_sens_spec_algo_derm_new(emc_df_sampled[emc_df_sampled$age_cluster=="1",]) # 1
df1$diagnosis <- "1"

df2 <- calc_sens_spec_algo_derm_new(emc_df_sampled[emc_df_sampled$age_cluster=="2",]) # 2
df2$diagnosis <- "2"

df3 <- calc_sens_spec_algo_derm_new(emc_df_sampled[emc_df_sampled$age_cluster=="3",]) # 3
df3$diagnosis <- "3"

df4 <- calc_sens_spec_algo_derm_new(emc_df_sampled[emc_df_sampled$age_cluster=="4",]) # 4
df4$diagnosis <- "4"


#combined/augmented service
df5 <- calc_sens_spec_optimal2_new(emc_df_sampled[emc_df_sampled$age_cluster=="1",], 
                                   lower_threshold=lower_threshold, upper_threshold=upper_threshold) # 1
df5$diagnosis <- "1"

df6 <- calc_sens_spec_optimal2_new(emc_df_sampled[emc_df_sampled$age_cluster=="2",], 
                                   lower_threshold=lower_threshold, upper_threshold=upper_threshold) # 2
df6$diagnosis <- "2"

df7 <- calc_sens_spec_optimal2_new(emc_df_sampled[emc_df_sampled$age_cluster=="3",], 
                                   lower_threshold=lower_threshold, upper_threshold=upper_threshold) # 3
df7$diagnosis <- "3"

df8 <- calc_sens_spec_optimal2_new(emc_df_sampled[emc_df_sampled$age_cluster=="4",], 
                                   lower_threshold=lower_threshold, upper_threshold=upper_threshold) # 4
df8$diagnosis <- "4"

age_subgroups1 <- rbind(df1, df2, df3, df4)
age_subgroups1 <- age_subgroups1[,c("fpr.fpr", "fpr.lower", "fpr.upper", "fpr.N",
                                    "tpr.tpr", "tpr.lower", "tpr.upper", "tpr.N",
                                    "category", "diagnosis")]#

age_subgroups2 <- rbind(df5, df6, df7, df8)
age_subgroups2 <- age_subgroups2[,c("fpr.fpr", "fpr.lower", "fpr.upper", "fpr.N",
                                    "tpr.tpr", "tpr.lower", "tpr.upper", "tpr.N",
                                    "category", "diagnosis")]#

age_subgroups <- rbind(age_subgroups1, age_subgroups2)



age_subgroups$sens <- paste(round(100*age_subgroups$tpr.tpr, 2),
                            "% (95% CI ",
                            round(100*age_subgroups$tpr.lower, 2),
                            "% - ",
                            round(100*age_subgroups$tpr.upper, 2),
                            "%)",
                            sep="")

age_subgroups$spec <- paste(round(100*(1-age_subgroups$fpr.fpr), 2),
                            "% (95% CI ",
                            round(100*(1-age_subgroups$fpr.upper), 2),
                            "% - ",
                            round(100*(1-age_subgroups$fpr.lower), 2),
                            "%)",
                            sep="")

check <- age_subgroups[,c("sens", "spec", "category", "diagnosis")]
check <- check %>% arrange(diagnosis)


####### Create forest plot ###########

if (BLINDED) {
  wd <- getwd()
  file_name <- file.path(wd, "blinded_age_subgroups.csv")
  write.csv(age_subgroups, file_name, row.names = FALSE)
} else {
  wd <- getwd()
  file_name <- file.path(wd, "unblinded_age_subgroups.csv")
  write.csv(age_subgroups, file_name, row.names = FALSE)
}

# Get both the blinded and unblinded version #
set1 <- read.csv("blinded_age_subgroups.csv" , header = TRUE)
set1$blinded <- TRUE
set2 <- read.csv("unblinded_age_subgroups.csv" , header = TRUE)
set2$blinded <- FALSE
set2 <- subset(set2, set2$category=="avg_derm")

age_subgroups <- rbind(set1, set2)

# Generates supplemental figure 9
# Create a forest plot #
create_forest_plots(
  data = age_subgroups,
  subgroup_col = "diagnosis", 
  subgroup_levels = c("1", "2", "3", "4"),
  title_suffix ="age quartile",
  save_filename = "plots/age_plot.png",
  width_in = 14,           
  height_in = 8,           
  res = 300
)

# SAVE DATA AS SUPPLEMENTARY DATA SUPPLEMENTAL FIGURE 9
DATA_SUPPLEMENTAL_FIGURE_9 <- age_subgroups
wd <- getwd()
file_name <- file.path(wd, "Supplementary data/DATA_SUPPLEMENTAL_FIGURE_9.csv")
write.csv(DATA_SUPPLEMENTAL_FIGURE_9, file_name, row.names = FALSE)


# Sex stratified #
df1 <- calc_sens_spec_algo_derm_new(emc_df_sampled[emc_df_sampled$Gender=="Male",]) # Male
df1$diagnosis <- "Male"

df2 <- calc_sens_spec_algo_derm_new(emc_df_sampled[emc_df_sampled$Gender=="Female",]) # Female
df2$diagnosis <- "Female"

df3 <- calc_sens_spec_optimal2_new(emc_df_sampled[emc_df_sampled$Gender=="Male",], 
                                   lower_threshold=lower_threshold, upper_threshold=upper_threshold) # Male
df3$diagnosis <- "Male"

df4 <- calc_sens_spec_optimal2_new(emc_df_sampled[emc_df_sampled$Gender=="Female",], 
                                   lower_threshold=lower_threshold, upper_threshold=upper_threshold) # Female
df4$diagnosis <- "Female"

sex_subgroups1 <- rbind(df1, df2)
sex_subgroups1 <- sex_subgroups1[,c("fpr.fpr", "fpr.lower", "fpr.upper", "fpr.N",
                                    "tpr.tpr", "tpr.lower", "tpr.upper", "tpr.N",
                                    "category", "diagnosis")]#

sex_subgroups2 <- rbind(df3, df4)
sex_subgroups2 <- sex_subgroups2[,c("fpr.fpr", "fpr.lower", "fpr.upper", "fpr.N",
                                    "tpr.tpr", "tpr.lower", "tpr.upper", "tpr.N",
                                    "category", "diagnosis")]#

sex_subgroups <- rbind(sex_subgroups1, sex_subgroups2)




sex_subgroups$sens <- paste(round(100*sex_subgroups$tpr.tpr, 2),
                            "% (95% CI ",
                            round(100*sex_subgroups$tpr.lower, 2),
                            "% - ",
                            round(100*sex_subgroups$tpr.upper, 2),
                            "%)",
                            sep="")

sex_subgroups$spec <- paste(round(100*(1-sex_subgroups$fpr.fpr), 2),
                            "% (95% CI ",
                            round(100*(1-sex_subgroups$fpr.upper), 2),
                            "% - ",
                            round(100*(1-sex_subgroups$fpr.lower), 2),
                            "%)",
                            sep="")

check <- sex_subgroups[,c("sens", "spec", "category", "diagnosis")]
check <- check %>% arrange(diagnosis)



if (BLINDED) {
  wd <- getwd()
  file_name <- file.path(wd, "blinded_sex_subgroups.csv")
  write.csv(sex_subgroups, file_name, row.names = FALSE)
} else {
  wd <- getwd()
  file_name <- file.path(wd, "unblinded_sex_subgroups.csv")
  write.csv(sex_subgroups, file_name, row.names = FALSE)
}

# Get both the blinded and unblinded version #
set1 <- read.csv("blinded_sex_subgroups.csv" , header = TRUE)
set1$blinded <- TRUE
set2 <- read.csv("unblinded_sex_subgroups.csv" , header = TRUE)
set2$blinded <- FALSE
set2 <- subset(set2, set2$category=="avg_derm")

sex_subgroups <- rbind(set1, set2)

# Generates supplemental figure 10
# Create a forest plot #
create_forest_plots(
  data = sex_subgroups,
  subgroup_col = "diagnosis", 
  subgroup_levels = c("Male", "Female"),
  title_suffix ="sex",
  save_filename = "plots/sex_plot.png",
  width_in = 14,           
  height_in = 4,           
  res = 300
)

# SAVE DATA AS SUPPLEMENTARY DATA SUPPLEMENTAL FIGURE 10
DATA_SUPPLEMENTAL_FIGURE_10 <- sex_subgroups
wd <- getwd()
file_name <- file.path(wd, "Supplementary data/DATA_SUPPLEMENTAL_FIGURE_10.csv")
write.csv(DATA_SUPPLEMENTAL_FIGURE_10, file_name, row.names = FALSE)


################################################################################
#######################      Subgroup analyses    ##############################
#######################     Histology verified    ##############################
################################################################################

# Sensitivity analyses on subgroup of histology verified lesions #

#create a subset#
emc_df_sampled_paverified <- subset(emc_df_sampled, emc_df_sampled$PA_Verified==TRUE)


df_sep_derms <- calc_sens_spec_sep_derm(emc_df_sampled_paverified) # Total dataset
df_sep_derms$category <- paste(df_sep_derms$category, rownames(df_sep_derms), sep="_")

df_algo_derms <- calc_sens_spec_algo_derm_new(emc_df_sampled_paverified) # Total dataset
df_algo_derms <- df_algo_derms[,c("fpr.fpr", "fpr.lower", "fpr.upper", "fpr.N",
                                  "tpr.tpr", "tpr.lower", "tpr.upper", "tpr.N",
                                  "category")]

df_combined <- calc_sens_spec_optimal2_new(emc_df_sampled_paverified, lower_threshold = lower_threshold, upper_threshold = upper_threshold) # Total dataset
df_combined <- df_combined[,c("fpr.fpr", "fpr.lower", "fpr.upper", "fpr.N",
                              "tpr.tpr", "tpr.lower", "tpr.upper", "tpr.N",
                              "category")]

df_overall_accuracy <- rbind(df_sep_derms, df_algo_derms)
df_overall_accuracy <- rbind(df_overall_accuracy, df_combined)

#Save blinded or unblinded version #
if (BLINDED) {
  wd <- getwd()
  file_name <- file.path(wd, "blinded_df_overall_accuracy_PAverified.csv")
  write.csv(df_overall_accuracy, file_name, row.names = FALSE)
} else {
  wd <- getwd()
  file_name <- file.path(wd, "unblinded_df_overall_accuracy_PAverified.csv")
  write.csv(df_overall_accuracy, file_name, row.names = FALSE)
}

# Get both the blinded and unblinded version of the PA verified only subset and total sampled set#
set1 <- read.csv("blinded_df_overall_accuracy.csv" , header = TRUE)
set1$blinded <- TRUE
set1$PAverified <- FALSE
set2 <- read.csv("blinded_df_overall_accuracy_PAverified.csv" , header = TRUE)
set2$blinded <- TRUE
set2$PAverified <- TRUE
set3 <- read.csv("unblinded_df_overall_accuracy.csv" , header = TRUE)
set3$blinded <- FALSE
set3$PAverified <- FALSE
set4 <- read.csv("unblinded_df_overall_accuracy_PAverified.csv" , header = TRUE)
set4$blinded <- FALSE
set4$PAverified <- TRUE

df_overall_accuracy <- rbind(set1, set2)
df_overall_accuracy <- rbind(df_overall_accuracy, set3)
df_overall_accuracy <- rbind(df_overall_accuracy, set4)

#Create variable blinded PA_verified only etc
df_overall_accuracy <- df_overall_accuracy %>%
  mutate(blinded_PA=case_when(blinded==TRUE & PAverified==FALSE~"Blinded total sampled set",
                              blinded==TRUE & PAverified==TRUE~"Blinded histology verified only",
                              blinded==FALSE & PAverified==FALSE~"Unblinded total sampled set",
                              blinded==FALSE & PAverified==TRUE~"Unblinded histology verified only"))

create_forest_plots <- function(data, 
                                subgroup_col = "diagnosis", 
                                subgroup_levels = NULL, 
                                title_suffix = "subgroup", 
                                save_filename = NULL, 
                                # Using inches
                                width_in = 14,            
                                height_in = 8,           
                                res = 300) {             
  
  # 1. Prepare Data
  df <- data
  names(df)[names(df) == subgroup_col] <- "subgroup"
  
  if (!is.null(subgroup_levels)) {

    df$subgroup <- factor(df$subgroup, levels = rev(subgroup_levels))
  } else {
    df$subgroup <- as.factor(df$subgroup)
  }
  
  # 2. Prepare Sensitivity Data 
  sens <- df[c("subgroup", "tpr.tpr", "tpr.lower", "tpr.upper", "tpr.N", "blinded", "PAverified", "blinded_PA")]
  # sens$category <- paste(sens$category, sens$blinded, sep = "_")
  sens$label_text <- sprintf("%.2f (%.2f-%.2f), N=%d", sens$tpr.tpr, sens$tpr.lower, sens$tpr.upper, sens$tpr.N)
  
  # 3. Prepare Specificity Data
  spec <- df[c("subgroup", "fpr.fpr", "fpr.lower", "fpr.upper", "fpr.N", "blinded", "PAverified", "blinded_PA")]
  # spec$category <- paste(spec$category, spec$blinded, sep = "_")
  # Transform FPR to Specificity
  spec$spec <- 1 - spec$fpr.fpr
  spec$spec.lower <- 1 - spec$fpr.upper
  spec$spec.upper <- 1 - spec$fpr.lower 
  spec$label_text <- sprintf("%.2f (%.2f-%.2f), N=%d", spec$spec, spec$spec.lower, spec$spec.upper, spec$fpr.N)
  
  # Build Sensitivity Plot
  fp_sens <- ggplot(data=sens, aes(x=subgroup, y=tpr.tpr, ymin=tpr.lower, ymax=tpr.upper, color=blinded_PA)) +
    geom_pointrange(position=position_dodge(width = 0.5)) +
    geom_text(aes(y = 1.05, label = label_text, group = blinded_PA), 
              color = "black", position = position_dodge(width = 0.5), 
              hjust = 0, size = 3, show.legend = FALSE) + 
    scale_x_discrete(labels=c("combined_service"="Augmented service",
                              "algo"="CNN",
                              "avg_derm"="Average panel of readers",
                              "Seperate derm_6"="Reader 6",
                              "Seperate derm_5"="Reader 5",
                              "Seperate derm_4"="Reader 4",
                              "Seperate derm_3"="Reader 3",
                              "Seperate derm_2"="Reader 2",
                              "Seperate derm_1"="Reader 1"))+
    
    scale_y_continuous(breaks = seq(0, 1, 0.25), 
                       limits = c(0, 1), 
                       expand = c(0, 0),
                       oob = scales::rescale_none 
    ) +  
    coord_flip(clip = "off") +
    
    xlab("") + ylab("Mean (95% CI)") +
    theme_cowplot() +
    ggtitle(paste("Sensitivity per", title_suffix)) + 
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      plot.margin = margin(t = 10, r = 110, b = 10, l = 10), # Space for N= text
      axis.line.x = element_line()
    ) + 
    scale_color_discrete(name = NULL)  #, labels=c("CNN", "Avg panel (unblinded)", "Avg panel (blinded)", "Augmented service")
  
  # Build Specificity Plot
  fp_spec <- ggplot(data=spec, aes(x=subgroup, y=spec, ymin=spec.lower, ymax=spec.upper, color=blinded_PA)) +
    geom_pointrange(position=position_dodge(width = 0.5)) +
    geom_text(aes(y = 1.05, label = label_text, group = blinded_PA), 
              color = "black", position = position_dodge(width = 0.5), 
              hjust = 0, size = 3, show.legend = FALSE) +
    scale_x_discrete(labels=c("combined_service"="Augmented service",
                              "algo"="CNN",
                              "avg_derm"="Average panel of readers",
                              "Seperate derm_6"="Reader 6",
                              "Seperate derm_5"="Reader 5",
                              "Seperate derm_4"="Reader 4",
                              "Seperate derm_3"="Reader 3",
                              "Seperate derm_2"="Reader 2",
                              "Seperate derm_1"="Reader 1")) +
    
    scale_y_continuous(breaks = seq(0, 1, 0.25), 
                       limits = c(0, 1), 
                       expand = c(0, 0),
                       oob = scales::rescale_none 
    ) +  
    coord_flip(clip = "off") +
    
    xlab("") + ylab("Mean (95% CI)") +
    theme_cowplot() +
    ggtitle(paste("Specificity per", title_suffix)) + 
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      plot.margin = margin(t = 10, r = 130, b = 10, l = 10),
      axis.line.x = element_line()
    ) + 
    scale_color_discrete(name = NULL) #, labels=c("CNN", "Avg panel (unblinded)", "Avg panel (blinded)", "Augmented service")
  
  # 4. Extract Legend & Clean Plots
  shared_legend <- get_legend(fp_sens + theme(legend.position = "right"))
  fp_sens_clean <- fp_sens + theme(legend.position = "none")
  fp_spec_clean <- fp_spec + theme(legend.position = "none")
  
  # 5. Combine Everything
  plot_row <- plot_grid(fp_sens_clean, NULL, fp_spec_clean, 
                        labels = c("(a)", "", "(b)"), 
                        ncol = 3, 
                        rel_widths = c(1, 0.1, 1)) # Slightly wider spacer
  
  final_plot <- plot_grid(plot_row, shared_legend, 
                          ncol = 2, 
                          rel_widths = c(2, 0.4)) 
  
  # 6. Save 
  if (!is.null(save_filename)) {
    ggsave(
      filename = save_filename,
      plot = final_plot,
      width = width_in,
      height = height_in,
      dpi = res,
      bg = "white"
    )
  }
  
  return(final_plot)
}

#Generates supplemental figure 11
create_forest_plots(
  data = df_overall_accuracy,
  subgroup_col = "category", 
  subgroup_levels = c("Seperate derm_1", "Seperate derm_2",  "Seperate derm_3", 
                      "Seperate derm_4", "Seperate derm_5", "Seperate derm_6",    
                      "avg_derm",  "algo", "combined_service"),
  title_suffix ="service",
  save_filename = "plots/PA_verified_plot.png",
  width_in = 18,           
  height_in = 12,           
  res = 300
)


# SAVE DATA AS SUPPLEMENTARY DATA SUPPLEMENTAL FIGURE 11
DATA_SUPPLEMENTAL_FIGURE_11 <- df_overall_accuracy
wd <- getwd()
file_name <- file.path(wd, "Supplementary data/DATA_SUPPLEMENTAL_FIGURE_11.csv")
write.csv(DATA_SUPPLEMENTAL_FIGURE_11, file_name, row.names = FALSE)


################################################################################
################################################################################
############## derm performance - pt managment, top 1, top3 ####################
################################################################################
################################################################################

## Determine number of differentials given ##
table(tagged_df[tagged_df$second_diag!="",]$second_diag=="no-diagnosis")

## Patient management ## = overall accuracy derms
## Top 1  ## = correct diagnosis in top 1
## Top 3  ## = correct diagnosis in top 3

sens_spec_different_management <- calc_sens_spec_different_management(emc_df_sampled, tagged_df)

#Save blinded or unblinded version #
if (BLINDED) {
  wd <- getwd()
  file_name <- file.path(wd, "blinded_endpoint8.csv")
  write.csv(sens_spec_different_management, file_name, row.names = FALSE)
} else {
  wd <- getwd()
  file_name <- file.path(wd, "unblinded_endpoint8.csv")
  write.csv(sens_spec_different_management, file_name, row.names = FALSE)
}

# Get both the blinded and unblinded version #
blinded_sens_spec_different_management <- read.csv("blinded_endpoint8.csv" , header = TRUE)
blinded_sens_spec_different_management$blinded <- TRUE
unblinded_sens_spec_different_management <- read.csv("unblinded_endpoint8.csv" , header = TRUE)
unblinded_sens_spec_different_management$blinded <- FALSE

sens_spec_different_management <- rbind(blinded_sens_spec_different_management, unblinded_sens_spec_different_management)

sens_spec_different_management$sensitivity <- paste(round(100*sens_spec_different_management$tpr.tpr, 2), " (", round(100*sens_spec_different_management$tpr.lower, 2), " - ", round(100*sens_spec_different_management$tpr.upper, 2), ")" , sep = "")
sens_spec_different_management$specificity <- paste(round(100*sens_spec_different_management$tnr.tnr, 2), " (", round(100*sens_spec_different_management$tnr.lower, 2), " - ", round(100*sens_spec_different_management$tnr.upper, 2), ")" , sep = "")

# Build table #
# Generates Supplemental table 8
table_sens_spec_different_management <- data.frame(pt_management_blinded = c(sens_spec_different_management[sens_spec_different_management$type=="mean_ptmanagement"&sens_spec_different_management$blinded==TRUE,]$sensitivity, 
                                                  sens_spec_different_management[sens_spec_different_management$type=="mean_ptmanagement"&sens_spec_different_management$blinded==TRUE,]$specificity),
                        
                        pt_management_unblinded = c(sens_spec_different_management[sens_spec_different_management$type=="mean_ptmanagement"&sens_spec_different_management$blinded==FALSE,]$sensitivity, 
                                                    sens_spec_different_management[sens_spec_different_management$type=="mean_ptmanagement"&sens_spec_different_management$blinded==FALSE,]$specificity),
                        
                        top1_blinded = c(sens_spec_different_management[sens_spec_different_management$type=="top_1_accuracy"&sens_spec_different_management$blinded==TRUE,]$sensitivity, 
                                         sens_spec_different_management[sens_spec_different_management$type=="top_1_accuracy"&sens_spec_different_management$blinded==TRUE,]$specificity),
                        
                        top1_unblinded = c(sens_spec_different_management[sens_spec_different_management$type=="top_1_accuracy"&sens_spec_different_management$blinded==FALSE,]$sensitivity, 
                                           sens_spec_different_management[sens_spec_different_management$type=="top_1_accuracy"&sens_spec_different_management$blinded==FALSE,]$specificity),
                        
                        top3_blinded = c(sens_spec_different_management[sens_spec_different_management$type=="top_3_accuracy"&sens_spec_different_management$blinded==TRUE,]$sensitivity, 
                                         sens_spec_different_management[sens_spec_different_management$type=="top_3_accuracy"&sens_spec_different_management$blinded==TRUE,]$specificity),
                        
                        top3_unblinded = c(sens_spec_different_management[sens_spec_different_management$type=="top_3_accuracy"&sens_spec_different_management$blinded==FALSE,]$sensitivity, 
                                           sens_spec_different_management[sens_spec_different_management$type=="top_3_accuracy"&sens_spec_different_management$blinded==FALSE,]$specificity))


################################################################################
################################################################################
##################### Confidence analyses ######################################
################################################################################
################################################################################

###Calculate average Accuracy and Confidence###
mean(tagged_df$ManagementAccuracy, na.rm = TRUE)
mean(tagged_df$confidence_doctor_visit, na.rm = TRUE)

### Absolute count and Average Confidence (in patient management) per category of the confusion matrix###
ptmanagement_confusionmatrix <- data.frame(category = c("TN", "TP", "FP", "FN", "Correct", "Incorrect"),
                                           absolute_numbers = c(table(tagged_df$ConfusionMatrix_Management)["TN"],
                                                               table(tagged_df$ConfusionMatrix_Management)["TP"],
                                                               table(tagged_df$ConfusionMatrix_Management)["FP"],
                                                               table(tagged_df$ConfusionMatrix_Management)["FN"],
                                                               sum(table(tagged_df$ConfusionMatrix_Management)[c("TN","TP")]),
                                                               sum(table(tagged_df$ConfusionMatrix_Management)[c("FN","FP")])),
                                           mean_confidence =c(mean(tagged_df[tagged_df$ConfusionMatrix_Management == "TN",]$confidence_doctor_visit, na.rm = TRUE),
                                                              mean(tagged_df[tagged_df$ConfusionMatrix_Management == "TP",]$confidence_doctor_visit, na.rm = TRUE),
                                                              mean(tagged_df[tagged_df$ConfusionMatrix_Management == "FP",]$confidence_doctor_visit, na.rm = TRUE),
                                                              mean(tagged_df[tagged_df$ConfusionMatrix_Management == "FN",]$confidence_doctor_visit, na.rm = TRUE),
                                                              mean(tagged_df[tagged_df$ManagementAccuracy == 1,]$confidence_doctor_visit, na.rm = TRUE),
                                                              mean(tagged_df[tagged_df$ManagementAccuracy == 0,]$confidence_doctor_visit, na.rm = TRUE)),
                                           sd = c(sd(tagged_df[tagged_df$ConfusionMatrix_Management == "TN",]$confidence_doctor_visit, na.rm = TRUE),
                                                  sd(tagged_df[tagged_df$ConfusionMatrix_Management == "TP",]$confidence_doctor_visit, na.rm = TRUE),
                                                  sd(tagged_df[tagged_df$ConfusionMatrix_Management == "FP",]$confidence_doctor_visit, na.rm = TRUE),
                                                  sd(tagged_df[tagged_df$ConfusionMatrix_Management == "FN",]$confidence_doctor_visit, na.rm = TRUE),
                                                  sd(tagged_df[tagged_df$ManagementAccuracy == 1,]$confidence_doctor_visit, na.rm = TRUE),
                                                  sd(tagged_df[tagged_df$ManagementAccuracy == 0,]$confidence_doctor_visit, na.rm = TRUE)))

#95% CIs#
n <- ptmanagement_confusionmatrix$absolute_numbers
ptmanagement_confusionmatrix$lb_CI <- lb_confidence_interval(n, ptmanagement_confusionmatrix$mean_confidence, ptmanagement_confusionmatrix$sd)
ptmanagement_confusionmatrix$ub_CI <- ub_confidence_interval(n, ptmanagement_confusionmatrix$mean_confidence, ptmanagement_confusionmatrix$sd)

### Diagnostic accuracy (based on confidence diagnosis = diagnostic accuracy) - Secondary analysis###

###Calculate average Accuracy and Confidence###
mean(tagged_df$DiagnosticAccuracy,  na.rm = TRUE)
mean(tagged_df$confidence_diagnosis, na.rm = TRUE)

### Absolute count and Average Confidence (in patient management) per category of the confusion matrix###
diagnosticaccuracy_confusionmatrix <- data.frame(category = c("TN", "TP", "FP", "FN", "Correct", "Incorrect"),
                                           absolute_numbers = c(table(tagged_df$ConfusionMatrix_Accuracy)["TN"],
                                                               table(tagged_df$ConfusionMatrix_Accuracy)["TP"],
                                                               table(tagged_df$ConfusionMatrix_Accuracy)["FP"],
                                                               table(tagged_df$ConfusionMatrix_Accuracy)["FN"],
                                                               sum(table(tagged_df$ConfusionMatrix_Accuracy)[c("TN","TP")]),
                                                               sum(table(tagged_df$ConfusionMatrix_Accuracy)[c("FN","FP")])),
                                           mean_confidence =c(mean(tagged_df[tagged_df$ConfusionMatrix_Accuracy == "TN",]$confidence_diagnosis, na.rm = TRUE),
                                                              mean(tagged_df[tagged_df$ConfusionMatrix_Accuracy == "TP",]$confidence_diagnosis, na.rm = TRUE),
                                                              mean(tagged_df[tagged_df$ConfusionMatrix_Accuracy == "FP",]$confidence_diagnosis, na.rm = TRUE),
                                                              mean(tagged_df[tagged_df$ConfusionMatrix_Accuracy == "FN",]$confidence_diagnosis, na.rm = TRUE),
                                                              mean(tagged_df[tagged_df$DiagnosticAccuracy == 1,]$confidence_diagnosis, na.rm = TRUE),
                                                              mean(tagged_df[tagged_df$DiagnosticAccuracy == 0,]$confidence_diagnosis, na.rm = TRUE)),
                                           sd = c(sd(tagged_df[tagged_df$ConfusionMatrix_Accuracy == "TN",]$confidence_diagnosis, na.rm = TRUE),
                                                  sd(tagged_df[tagged_df$ConfusionMatrix_Accuracy == "TP",]$confidence_diagnosis, na.rm = TRUE),
                                                  sd(tagged_df[tagged_df$ConfusionMatrix_Accuracy == "FP",]$confidence_diagnosis, na.rm = TRUE),
                                                  sd(tagged_df[tagged_df$ConfusionMatrix_Accuracy == "FN",]$confidence_diagnosis, na.rm = TRUE),
                                                  sd(tagged_df[tagged_df$DiagnosticAccuracy == 1,]$confidence_diagnosis, na.rm = TRUE),
                                                  sd(tagged_df[tagged_df$DiagnosticAccuracy == 0,]$confidence_diagnosis, na.rm = TRUE)))

#95% CIs#
n <- diagnosticaccuracy_confusionmatrix$absolute_numbers
diagnosticaccuracy_confusionmatrix$lb_CI <- lb_confidence_interval(n, diagnosticaccuracy_confusionmatrix$mean_confidence, diagnosticaccuracy_confusionmatrix$sd)
diagnosticaccuracy_confusionmatrix$ub_CI <- ub_confidence_interval(n, diagnosticaccuracy_confusionmatrix$mean_confidence, diagnosticaccuracy_confusionmatrix$sd)


###Cluster subanalyse BCC vs PCC vs MM, M = management, A = accuracy###
tagged_df_sub_M_1 <- tagged_df %>%
  group_by(finaldiagnose_cluster) %>%
  summarise(mean = mean(confidence_doctor_visit, na.rm=TRUE),
            sd = sd(confidence_doctor_visit, na.rm = TRUE),
            n = n()) %>%
  mutate(se = sd / sqrt(n),
         lower.ci = mean - qt(1 - (0.05 / 2), n - 1) * se,
         upper.ci = mean + qt(1 - (0.05 / 2), n - 1) * se)

tagged_df_sub_A_1 <- tagged_df %>%
  group_by(finaldiagnose_cluster) %>%
  summarise(mean = mean(confidence_diagnosis, na.rm=TRUE),
            sd = sd(confidence_diagnosis, na.rm = TRUE),
            n = n()) %>%
  mutate(se = sd / sqrt(n),
         lower.ci = mean - qt(1 - (0.05 / 2), n - 1) * se,
         upper.ci = mean + qt(1 - (0.05 / 2), n - 1) * se)

tagged_df_sub_M_1$type <- "Patient management"
tagged_df_sub_A_1$type <- "Diagnostic accuracy"


##All premalignant and malignant combined ##
#Patient management
all_pre_malignant_M <- data.frame(finaldiagnose_cluster = c("all_pre_malignant"),
                                  mean = c(mean(tagged_df[tagged_df$finaldiagnose_cluster %in% c("Pre-malignant","MM","PCC","BCC"),]$confidence_doctor_visit, na.rm=TRUE)),
                                  sd = c(sd(tagged_df[tagged_df$finaldiagnose_cluster %in% c("Pre-malignant","MM","PCC","BCC"),]$confidence_doctor_visit, na.rm=TRUE)),
                                  n = c(length(tagged_df[tagged_df$finaldiagnose_cluster %in% c("Pre-malignant","MM","PCC","BCC"),]$confidence_doctor_visit)))

temp <- data.frame( se = c(all_pre_malignant_M$sd/sqrt(all_pre_malignant_M$n)),
                    lower.ci = c(all_pre_malignant_M$mean-qt(1-(0.05/2), all_pre_malignant_M$n-1) * (all_pre_malignant_M$sd/sqrt(all_pre_malignant_M$n))),
                    upper.ci = c(all_pre_malignant_M$mean+qt(1-(0.05/2), all_pre_malignant_M$n-1) * (all_pre_malignant_M$sd/sqrt(all_pre_malignant_M$n))),
                    type = c("Patient management"))
all_pre_malignant_M <- cbind(all_pre_malignant_M, temp)

tagged_df_sub_M_1 <- rbind(tagged_df_sub_M_1, all_pre_malignant_M)

#Diagnostic accuracy
all_pre_malignant_A <- data.frame(finaldiagnose_cluster = c("all_pre_malignant"),
                                mean = c(mean(tagged_df[tagged_df$finaldiagnose_cluster %in% c("Pre-malignant","MM","PCC","BCC"),]$confidence_diagnosis, na.rm=TRUE)),
                                sd = c(sd(tagged_df[tagged_df$finaldiagnose_cluster %in% c("Pre-malignant","MM","PCC","BCC"),]$confidence_diagnosis, na.rm=TRUE)),
                                n = c(length(tagged_df[tagged_df$finaldiagnose_cluster %in% c("Pre-malignant","MM","PCC","BCC"),]$confidence_diagnosis)))

temp <- data.frame( se = c(all_pre_malignant_A$sd/sqrt(all_pre_malignant_A$n)),
                    lower.ci = c(all_pre_malignant_A$mean-qt(1-(0.05/2), all_pre_malignant_A$n-1) * (all_pre_malignant_A$sd/sqrt(all_pre_malignant_A$n))),
                    upper.ci = c(all_pre_malignant_A$mean+qt(1-(0.05/2), all_pre_malignant_A$n-1) * (all_pre_malignant_A$sd/sqrt(all_pre_malignant_A$n))),
                    type = c("Patient management"))
all_pre_malignant_A <- cbind(all_pre_malignant_A, temp)

tagged_df_sub_A_1 <- rbind(tagged_df_sub_A_1, all_pre_malignant_A)

## All malignant
#Patient management
all_malignant_M <- data.frame(finaldiagnose_cluster = c("all_malignant"),
                                  mean = c(mean(tagged_df[tagged_df$finaldiagnose_cluster %in% c("MM","PCC","BCC"),]$confidence_doctor_visit, na.rm=TRUE)),
                                  sd = c(sd(tagged_df[tagged_df$finaldiagnose_cluster %in% c("MM","PCC","BCC"),]$confidence_doctor_visit, na.rm=TRUE)),
                                  n = c(length(tagged_df[tagged_df$finaldiagnose_cluster %in% c("MM","PCC","BCC"),]$confidence_doctor_visit)))

temp <- data.frame( se = c(all_malignant_M$sd/sqrt(all_malignant_M$n)),
                    lower.ci = c(all_malignant_M$mean-qt(1-(0.05/2), all_malignant_M$n-1) * (all_malignant_M$sd/sqrt(all_malignant_M$n))),
                    upper.ci = c(all_malignant_M$mean+qt(1-(0.05/2), all_malignant_M$n-1) * (all_malignant_M$sd/sqrt(all_malignant_M$n))),
                    type = c("Patient management"))
all_malignant_M <- cbind(all_malignant_M, temp)

tagged_df_sub_M_1 <- rbind(tagged_df_sub_M_1, all_malignant_M)

#Diagnostic accuracy
all_malignant_A <- data.frame(finaldiagnose_cluster = c("all_malignant"),
                                  mean = c(mean(tagged_df[tagged_df$finaldiagnose_cluster %in% c("MM","PCC","BCC"),]$confidence_diagnosis, na.rm=TRUE)),
                                  sd = c(sd(tagged_df[tagged_df$finaldiagnose_cluster %in% c("MM","PCC","BCC"),]$confidence_diagnosis, na.rm=TRUE)),
                                  n = c(length(tagged_df[tagged_df$finaldiagnose_cluster %in% c("MM","PCC","BCC"),]$confidence_diagnosis)))

temp <- data.frame( se = c(all_malignant_A$sd/sqrt(all_malignant_A$n)),
                    lower.ci = c(all_malignant_A$mean-qt(1-(0.05/2), all_malignant_A$n-1) * (all_malignant_A$sd/sqrt(all_malignant_A$n))),
                    upper.ci = c(all_malignant_A$mean+qt(1-(0.05/2), all_malignant_A$n-1) * (all_malignant_A$sd/sqrt(all_malignant_A$n))),
                    type = c("Patient management"))
all_malignant_A <- cbind(all_malignant_A, temp)

tagged_df_sub_A_1 <- rbind(tagged_df_sub_A_1, all_malignant_A)

## Cluster analysis for pigmented vs non pigmented
tagged_df_sub_M_2 <- tagged_df %>%
  filter(!is.na(finaldiagnose_cluster)) %>%   # clinical photos only
  group_by(majority_pigmented) %>%
  summarise(mean = mean(confidence_doctor_visit, na.rm=TRUE),
            sd = sd(confidence_doctor_visit, na.rm = TRUE),
            n = sum(!is.na(finaldiagnose_cluster))) %>%
  mutate(se = sd / sqrt(n),
         lower.ci = mean - qt(1 - (0.05 / 2), n - 1) * se,
         upper.ci = mean + qt(1 - (0.05 / 2), n - 1) * se)

tagged_df_sub_A_2 <- tagged_df %>%
  filter(!is.na(finaldiagnose_cluster)) %>%   # clinical photos only
  group_by(majority_pigmented) %>%
  summarise(mean = mean(confidence_diagnosis, na.rm=TRUE),
            sd = sd(confidence_diagnosis, na.rm = TRUE),
            n = sum(!is.na(finaldiagnose_cluster))) %>%
  mutate(se = sd / sqrt(n),
         lower.ci = mean - qt(1 - (0.05 / 2), n - 1) * se,
         upper.ci = mean + qt(1 - (0.05 / 2), n - 1) * se)

tagged_df_sub_M_2$type <- "Patient management"
tagged_df_sub_A_2$type <- "Diagnostic accuracy"

names(tagged_df_sub_M_2 )[names(tagged_df_sub_M_2) == "majority_pigmented"] <- "finaldiagnose_cluster"
tagged_df_sub_M_2$finaldiagnose_cluster[tagged_df_sub_M_2$finaldiagnose_cluster == TRUE] <- "Pigmented"
tagged_df_sub_M_2$finaldiagnose_cluster[tagged_df_sub_M_2$finaldiagnose_cluster == "FALSE"] <- "unpigmented"

names(tagged_df_sub_A_2 )[names(tagged_df_sub_A_2) == "majority_pigmented"] <- "finaldiagnose_cluster"
tagged_df_sub_A_2$finaldiagnose_cluster[tagged_df_sub_A_2$finaldiagnose_cluster == TRUE] <- "Pigmented"
tagged_df_sub_A_2$finaldiagnose_cluster[tagged_df_sub_A_2$finaldiagnose_cluster == "FALSE"] <- "unpigmented"


# Combine into one dataframe and format table

tagged_df_sub_M <- rbind(tagged_df_sub_M_1, tagged_df_sub_M_2)
tagged_df_sub_A <- rbind(tagged_df_sub_A_1, tagged_df_sub_A_2)

tagged_df_sub_M$mean_CI <- paste(round(tagged_df_sub_M$mean,2), " (", round(tagged_df_sub_M$lower.ci,2), " - ", round(tagged_df_sub_M$upper.ci, 2), ")", sep = "")
tagged_df_sub_A$mean_CI <- paste(round(tagged_df_sub_A$mean,2), " (", round(tagged_df_sub_A$lower.ci,2), " - ", round(tagged_df_sub_A$upper.ci, 2), ")", sep = "")

tagged_df_sub_M <- as.data.frame(tagged_df_sub_M)
tagged_df_sub_A <- as.data.frame(tagged_df_sub_A)

tagged_df_sub_M <- tagged_df_sub_M[!is.na(tagged_df_sub_M$finaldiagnose_cluster),]
tagged_df_sub_A <- tagged_df_sub_A[!is.na(tagged_df_sub_A$finaldiagnose_cluster),]

# Generates supplemental table 9a and 9b 
# NB note that depending on whether blinded is set to TRUE this will generate table a, set to FALSE will generate table b)
table_confidence <- data.frame(subgroup = c("Title",
                                            "Subheader",
                                            "all pre and malignant",
                                            "All Malignant",
                                            "Melanoma",
                                            "cSCC",
                                            "BCC",
                                            "Pre-malignant",
                                            "Benign lesions",
                                            "Pigmented",
                                            "Unpigmented"),
                               
                               n_pt_management = c("confidence patient management",
                                                   "N",
                                                   tagged_df_sub_M[tagged_df_sub_M$finaldiagnose_cluster=="all_pre_malignant",]$n,
                                                   tagged_df_sub_M[tagged_df_sub_M$finaldiagnose_cluster=="all_malignant",]$n,
                                                   tagged_df_sub_M[tagged_df_sub_M$finaldiagnose_cluster=="MM",]$n,
                                                   tagged_df_sub_M[tagged_df_sub_M$finaldiagnose_cluster=="PCC",]$n,
                                                   tagged_df_sub_M[tagged_df_sub_M$finaldiagnose_cluster=="BCC",]$n,
                                                   tagged_df_sub_M[tagged_df_sub_M$finaldiagnose_cluster=="Pre-malignant",]$n,
                                                   tagged_df_sub_M[tagged_df_sub_M$finaldiagnose_cluster=="Benign",]$n,
                                                   tagged_df_sub_M[tagged_df_sub_M$finaldiagnose_cluster=="Pigmented",]$n,
                                                   tagged_df_sub_M[tagged_df_sub_M$finaldiagnose_cluster=="unpigmented",]$n), #Let op: n staat nu voor aantal tags van deze diagnose. Willen we dat laten zien??
                               
                               confidence_pt_management = c("confidence patient management",
                                                            "Mean (95% CI)",
                                                            tagged_df_sub_M[tagged_df_sub_M$finaldiagnose_cluster=="all_pre_malignant",]$mean_CI,
                                                            tagged_df_sub_M[tagged_df_sub_M$finaldiagnose_cluster=="all_malignant",]$mean_CI,
                                                            tagged_df_sub_M[tagged_df_sub_M$finaldiagnose_cluster=="MM",]$mean_CI,
                                                            tagged_df_sub_M[tagged_df_sub_M$finaldiagnose_cluster=="PCC",]$mean_CI,
                                                            tagged_df_sub_M[tagged_df_sub_M$finaldiagnose_cluster=="BCC",]$mean_CI,
                                                            tagged_df_sub_M[tagged_df_sub_M$finaldiagnose_cluster=="Pre-malignant",]$mean_CI,
                                                            tagged_df_sub_M[tagged_df_sub_M$finaldiagnose_cluster=="Benign",]$mean_CI,
                                                            tagged_df_sub_M[tagged_df_sub_M$finaldiagnose_cluster=="Pigmented",]$mean_CI,
                                                            tagged_df_sub_M[tagged_df_sub_M$finaldiagnose_cluster=="unpigmented",]$mean_CI),
                               
                               n_pt_management = c("confidence diagnostic accuracy",
                                                   "N",
                                                   tagged_df_sub_A[tagged_df_sub_A$finaldiagnose_cluster=="all_pre_malignant",]$n,
                                                   tagged_df_sub_A[tagged_df_sub_A$finaldiagnose_cluster=="all_malignant",]$n,
                                                   tagged_df_sub_A[tagged_df_sub_A$finaldiagnose_cluster=="MM",]$n,
                                                   tagged_df_sub_A[tagged_df_sub_A$finaldiagnose_cluster=="PCC",]$n,
                                                   tagged_df_sub_A[tagged_df_sub_A$finaldiagnose_cluster=="BCC",]$n,
                                                   tagged_df_sub_A[tagged_df_sub_A$finaldiagnose_cluster=="Pre-malignant",]$n,
                                                   tagged_df_sub_A[tagged_df_sub_A$finaldiagnose_cluster=="Benign",]$n,
                                                   tagged_df_sub_A[tagged_df_sub_A$finaldiagnose_cluster=="Pigmented",]$n,
                                                   tagged_df_sub_A[tagged_df_sub_A$finaldiagnose_cluster=="unpigmented",]$n), #Let op: n staat nu voor aantal tags van deze diagnose. Willen we dat laten zien??
                               
                               confidence_pt_management = c("confidence diagnostic accuracy",
                                                            "Mean (95% CI)",
                                                            tagged_df_sub_A[tagged_df_sub_A$finaldiagnose_cluster=="all_pre_malignant",]$mean_CI,
                                                            tagged_df_sub_A[tagged_df_sub_A$finaldiagnose_cluster=="all_malignant",]$mean_CI,
                                                            tagged_df_sub_A[tagged_df_sub_A$finaldiagnose_cluster=="MM",]$mean_CI,
                                                            tagged_df_sub_A[tagged_df_sub_A$finaldiagnose_cluster=="PCC",]$mean_CI,
                                                            tagged_df_sub_A[tagged_df_sub_A$finaldiagnose_cluster=="BCC",]$mean_CI,
                                                            tagged_df_sub_A[tagged_df_sub_A$finaldiagnose_cluster=="Pre-malignant",]$mean_CI,
                                                            tagged_df_sub_A[tagged_df_sub_A$finaldiagnose_cluster=="Benign",]$mean_CI,
                                                            tagged_df_sub_A[tagged_df_sub_A$finaldiagnose_cluster=="Pigmented",]$mean_CI,
                                                            tagged_df_sub_A[tagged_df_sub_A$finaldiagnose_cluster=="unpigmented",]$mean_CI))



################################################################################
####### characteristics of lesions where the AI and reader disagreed ###########
################################################################################

#First define subset of lesions with discordance #

#First test it out for 1 derm to see what kind of output you want to generate#
AI_derm1_discordance <- subset(emc_df_sampled, 
                               emc_df_sampled$algo_test_outcome!=emc_df_sampled$worker_1)

table(AI_derm1_discordance$finaldiagnose_cluster, AI_derm1_discordance$algo_test_outcome, AI_derm1_discordance$worker_1)

#create subsets
AI_derm2_discordance <- subset(emc_df_sampled, 
                               emc_df_sampled$algo_test_outcome!=emc_df_sampled$worker_2)

AI_derm3_discordance <- subset(emc_df_sampled, 
                               emc_df_sampled$algo_test_outcome!=emc_df_sampled$worker_3)

AI_derm4_discordance <- subset(emc_df_sampled, 
                               emc_df_sampled$algo_test_outcome!=emc_df_sampled$worker_4)

AI_derm5_discordance <- subset(emc_df_sampled, 
                               emc_df_sampled$algo_test_outcome!=emc_df_sampled$worker_5)

AI_derm7_discordance <- subset(emc_df_sampled, 
                               emc_df_sampled$algo_test_outcome!=emc_df_sampled$worker_7)


#Next for the entire dataset                          
AI_derm_discordance <- subset(emc_df_sampled, 
                              emc_df_sampled$algo_test_outcome!=emc_df_sampled$worker_1|
                                emc_df_sampled$algo_test_outcome!=emc_df_sampled$worker_2|
                                emc_df_sampled$algo_test_outcome!=emc_df_sampled$worker_3|
                                emc_df_sampled$algo_test_outcome!=emc_df_sampled$worker_4|
                                emc_df_sampled$algo_test_outcome!=emc_df_sampled$worker_5|
                                emc_df_sampled$algo_test_outcome!=emc_df_sampled$worker_7)


table(AI_derm_discordance$finaldiagnose_cluster)

output1 <- AI_derm1_discordance %>%
  group_by(finaldiagnose_cluster) %>%
  summarise(algo_dermratio_benign1 = sum(algo_test_outcome=="TN")/sum(algo_test_outcome=="FP"|algo_test_outcome=="TN"),
            algo_dermratio_malign1 = sum(algo_test_outcome=="TP")/sum(algo_test_outcome=="TP"|algo_test_outcome=="FN"))
output1 <- subset(output1, output1$finaldiagnose_cluster!="malignant other")

output2 <- AI_derm2_discordance %>%
  group_by(finaldiagnose_cluster) %>%
  summarise(algo_dermratio_benign2 = sum(algo_test_outcome=="TN")/sum(algo_test_outcome=="FP"|algo_test_outcome=="TN"),
            algo_dermratio_malign2 = sum(algo_test_outcome=="TP")/sum(algo_test_outcome=="TP"|algo_test_outcome=="FN"))
output2 <- subset(output2, output2$finaldiagnose_cluster!="malignant other")

output3 <- AI_derm3_discordance %>%
  group_by(finaldiagnose_cluster) %>%
  summarise(algo_dermratio_benign3 = sum(algo_test_outcome=="TN")/sum(algo_test_outcome=="FP"|algo_test_outcome=="TN"),
            algo_dermratio_malign3 = sum(algo_test_outcome=="TP")/sum(algo_test_outcome=="TP"|algo_test_outcome=="FN"))
output3 <- subset(output3, output3$finaldiagnose_cluster!="malignant other")

output4 <- AI_derm4_discordance %>%
  group_by(finaldiagnose_cluster) %>%
  summarise(algo_dermratio_benign4 = sum(algo_test_outcome=="TN")/sum(algo_test_outcome=="FP"|algo_test_outcome=="TN"),
            algo_dermratio_malign4 = sum(algo_test_outcome=="TP")/sum(algo_test_outcome=="TP"|algo_test_outcome=="FN"))
output4 <- subset(output4, output4$finaldiagnose_cluster!="malignant other")

output5 <- AI_derm5_discordance %>%
  group_by(finaldiagnose_cluster) %>%
  summarise(algo_dermratio_benign5 = sum(algo_test_outcome=="TN")/sum(algo_test_outcome=="FP"|algo_test_outcome=="TN"),
            algo_dermratio_malign5 = sum(algo_test_outcome=="TP")/sum(algo_test_outcome=="TP"|algo_test_outcome=="FN"))
output5 <- subset(output5, output5$finaldiagnose_cluster!="malignant other")

output7 <- AI_derm7_discordance %>%
  group_by(finaldiagnose_cluster) %>%
  summarise(algo_dermratio_benign7 = sum(algo_test_outcome=="TN")/sum(algo_test_outcome=="FP"|algo_test_outcome=="TN"),
            algo_dermratio_malign7 = sum(algo_test_outcome=="TP")/sum(algo_test_outcome=="TP"|algo_test_outcome=="FN"))
output7 <- subset(output7, output7$finaldiagnose_cluster!="malignant other")

#generate supplemental table 11
output_combined <- data.frame(reader=c(1, 2,3,4,5,7),
                              Benign=c(round((output1[output1$finaldiagnose_cluster=="Benign",]$algo_dermratio_benign1)*100, 2),
                                       round((output2[output2$finaldiagnose_cluster=="Benign",]$algo_dermratio_benign2)*100, 2),
                                       round((output3[output3$finaldiagnose_cluster=="Benign",]$algo_dermratio_benign3)*100, 2),
                                       round((output4[output4$finaldiagnose_cluster=="Benign",]$algo_dermratio_benign4)*100, 2),
                                       round((output5[output5$finaldiagnose_cluster=="Benign",]$algo_dermratio_benign5)*100, 2),
                                       round((output7[output7$finaldiagnose_cluster=="Benign",]$algo_dermratio_benign7)*100, 2)),
                              
                              MM=c(round((output1[output1$finaldiagnose_cluster=="MM",]$algo_dermratio_malign1)*100, 2),
                                   round((output2[output2$finaldiagnose_cluster=="MM",]$algo_dermratio_malign2)*100, 2),
                                   round((output3[output3$finaldiagnose_cluster=="MM",]$algo_dermratio_malign3)*100, 2),
                                   round((output4[output4$finaldiagnose_cluster=="MM",]$algo_dermratio_malign4)*100, 2),
                                   round((output5[output5$finaldiagnose_cluster=="MM",]$algo_dermratio_malign5)*100, 2),
                                   round((output7[output7$finaldiagnose_cluster=="MM",]$algo_dermratio_malign7)*100, 2)),
                              
                              CSCC=c(round((output1[output1$finaldiagnose_cluster=="PCC",]$algo_dermratio_malign1)*100, 2),
                                     round((output2[output2$finaldiagnose_cluster=="PCC",]$algo_dermratio_malign2)*100, 2),
                                     round((output3[output3$finaldiagnose_cluster=="PCC",]$algo_dermratio_malign3)*100, 2),
                                     round((output4[output4$finaldiagnose_cluster=="PCC",]$algo_dermratio_malign4)*100, 2),
                                     round((output5[output5$finaldiagnose_cluster=="PCC",]$algo_dermratio_malign5)*100, 2),
                                     round((output7[output7$finaldiagnose_cluster=="PCC",]$algo_dermratio_malign7)*100, 2)),
                              
                              BCC=c(round((output1[output1$finaldiagnose_cluster=="BCC",]$algo_dermratio_malign1)*100, 2),
                                    round((output2[output2$finaldiagnose_cluster=="BCC",]$algo_dermratio_malign2)*100, 2),
                                    round((output3[output3$finaldiagnose_cluster=="BCC",]$algo_dermratio_malign3)*100, 2),
                                    round((output4[output4$finaldiagnose_cluster=="BCC",]$algo_dermratio_malign4)*100, 2),
                                    round((output5[output5$finaldiagnose_cluster=="BCC",]$algo_dermratio_malign5)*100, 2),
                                    round((output7[output7$finaldiagnose_cluster=="BCC",]$algo_dermratio_malign7)*100, 2)),
                              
                              Premalignant=c(round((output1[output1$finaldiagnose_cluster=="Pre-malignant",]$algo_dermratio_malign1)*100, 2),
                                             round((output2[output2$finaldiagnose_cluster=="Pre-malignant",]$algo_dermratio_malign2)*100, 2),
                                             round((output3[output3$finaldiagnose_cluster=="Pre-malignant",]$algo_dermratio_malign3)*100, 2),
                                             round((output4[output4$finaldiagnose_cluster=="Pre-malignant",]$algo_dermratio_malign4)*100, 2),
                                             round((output5[output5$finaldiagnose_cluster=="Pre-malignant",]$algo_dermratio_malign5)*100, 2),
                                             round((output7[output7$finaldiagnose_cluster=="Pre-malignant",]$algo_dermratio_malign7)*100, 2)))


################################################################################
################################################################################
###################         Error rates stratified           ###################     
################################################################################
################################################################################

# using should visit doctor #
AI_wrong <- subset(emc_df_all, emc_df_all$alg_output=="FN" | emc_df_all$alg_output=="FP") #lesion based
derm_wrong <- subset(tagged_df, tagged_df$ConfusionMatrix_Management=="FN"|tagged_df$ConfusionMatrix_Management=="FP") #tag based
AI_derm_wrong <- subset(tagged_df,
                        (tagged_df$ConfusionMatrix_Management=="FN"|tagged_df$ConfusionMatrix_Management=="FP")
                        & ((tagged_df$id %in% AI_wrong$Assessment_ID_app) == TRUE)) #tag based


#generates supplemental table 12
error_rate <- data.frame(category = c("Lesion diagnosis, n (%)",
                                        "Melanoma",
                                        "BCC",
                                        "PCC",
                                        "Pre-malignant",
                                        "Benign",
                                        "other TBD",
                                        "Phone type, n (%)",
                                        "iOS",
                                        "Android",
                                        "Pigment status, n (%)",
                                        "Pigmented",
                                        "Unpigmented"),
                           
                           ai_wrong = c(length(AI_wrong$Study_ID),
                                        table(AI_wrong$finaldiagnose_cluster)["MM"],
                                        table(AI_wrong$finaldiagnose_cluster)["BCC"],
                                        table(AI_wrong$finaldiagnose_cluster)["PCC"],
                                        table(AI_wrong$finaldiagnose_cluster)["Pre-malignant"],
                                        table(AI_wrong$finaldiagnose_cluster)["Benign"],
                                        table(AI_wrong$finaldiagnose_cluster)["malignant other"],
                                        NA,
                                        table(AI_wrong$Smartphone_type2)["iOS"],
                                        table(AI_wrong$Smartphone_type2)["Android"],
                                        NA,
                                        table(AI_wrong[AI_wrong$pigmented==TRUE,]$pigmented),
                                        table(AI_wrong[AI_wrong$pigmented==FALSE,]$pigmented)),
                           
                           ai_wrong_perc = rep(NA, 13),
                           
                           derm_wrong = c(length(derm_wrong$id),
                                          table(derm_wrong$finaldiagnose_cluster)["MM"],
                                          table(derm_wrong$finaldiagnose_cluster)["BCC"],
                                          table(derm_wrong$finaldiagnose_cluster)["PCC"],
                                          table(derm_wrong$finaldiagnose_cluster)["Pre-malignant"],
                                          table(derm_wrong$finaldiagnose_cluster)["Benign"],
                                          table(derm_wrong$finaldiagnose_cluster)["malignant other"],
                                          NA,
                                          table(derm_wrong$phonetype)["iOS"],
                                          table(derm_wrong$phonetype)["Android"],
                                          NA,
                                          table(derm_wrong[derm_wrong$majority_pigmented==TRUE,]$majority_pigmented),
                                          table(derm_wrong[derm_wrong$majority_pigmented==FALSE,]$majority_pigmented)),
                           
                           derm_wrong_perc = rep(NA, 13),
                           
                           ai_derm_wrong = c(length(AI_derm_wrong$id),
                                             table(AI_derm_wrong$finaldiagnose_cluster)["MM"],
                                             table(AI_derm_wrong$finaldiagnose_cluster)["BCC"],
                                             table(AI_derm_wrong$finaldiagnose_cluster)["PCC"],
                                             table(AI_derm_wrong$finaldiagnose_cluster)["Pre-malignant"],
                                             table(AI_derm_wrong$finaldiagnose_cluster)["Benign"],
                                             table(AI_derm_wrong$finaldiagnose_cluster)["malignant other"],
                                             NA,
                                             table(AI_derm_wrong$phonetype)["iOS"],
                                             table(AI_derm_wrong$phonetype)["Android"],
                                             NA,
                                             table(AI_derm_wrong[AI_derm_wrong$majority_pigmented==TRUE,]$majority_pigmented),
                                             table(AI_derm_wrong[AI_derm_wrong$majority_pigmented==FALSE,]$majority_pigmented)),
                           
                           ai_derm_wrong_perc = rep(NA, 13))

#Calculate corresponding percentages
error_rate$ai_wrong_perc <- round(((error_rate$ai_wrong/length(AI_wrong$Study_ID))*100), 2)
error_rate$derm_wrong_perc <- round(((error_rate$derm_wrong/length(derm_wrong$id))*100), 2)
error_rate$ai_derm_wrong_perc <- round(((error_rate$ai_derm_wrong/length(AI_derm_wrong$id))*100), 2)

#Final formatting
error_rate$ai_wrong <- paste(error_rate$ai_wrong_perc, " (n = ", error_rate$ai_wrong, ")", sep="")
error_rate$derm_wrong <- paste(error_rate$derm_wrong_perc, " (n = ", error_rate$derm_wrong, ")", sep="")
error_rate$ai_derm_wrong <- paste(error_rate$ai_derm_wrong_perc, " (n = ", error_rate$ai_derm_wrong, ")", sep="")

error_rate <- error_rate[,c("category", "ai_wrong", "derm_wrong", "ai_derm_wrong")]


################################################################################
################################################################################
################################ Sankey ########################################
################################################################################
################################################################################

# For Sankey plot (Figure 5) see script  Sankey.R #

################################################################################
################################################################################
########### Repeat main analyses with and without unassesables #################
###########     to evaluate impact of exclusion on results     #################
################################################################################
################################################################################

# Run main analyses with an without unassesables included #
#NOTE: run 4 different scenarios to complete analysis
# 1 BLINDED = TRUE UNASSESSABLES_EXCLUDED = TRUE
# 2 BLINDED = TRUE UNASSESSABLES_EXCLUDED = FALSE
# 3 BLINDED = FALSE UNASSESSABLES_EXCLUDED = TRUE
# 4 BLINDED = FALSE UNASSESSABLES_EXCLUDED = FALSE
USE_FAKE_FILES = FALSE
BLINDED = FALSE
UNASSESSABLES_EXCLUDED = TRUE

lower_threshold <- 0.21
upper_threshold <- 0.93

dfs <- getDataSets(use_fake_files = USE_FAKE_FILES, blinded = BLINDED, exclude_unassessable = UNASSESSABLES_EXCLUDED)
emc_df_all <- dfs$emc_df
tagged_df <- dfs$tagged_d  

##Make sure pigmented aligns across datasets##
pigmented <- read.csv("listofpigmented.csv")

emc_df_all$pigmented <- emc_df_all$Assessment_ID_app %in% pigmented[pigmented$majority_pigmented==TRUE,]$id
tagged_df$majority_pigmented <- tagged_df$id %in% pigmented[pigmented$majority_pigmented==TRUE,]$id

## Use the same photos as the main analysis: start from the fixed list ##
fixed_list <- read.csv("list_of_assessmentids_sampled_blinded.csv")
emc_df_sampled <- subset(emc_df_all, Assessment_ID_app %in% fixed_list$Assessment_ID_app)

# same row order as the main blinded run (the bootstrap draws depend on row order)
if (BLINDED) {
  emc_df_sampled <- emc_df_sampled[order(match(emc_df_sampled$Assessment_ID_app, fixed_list$Assessment_ID_app)), ]
}

if (!UNASSESSABLES_EXCLUDED) {
  # Lesions missing from the fixed list because all their photos were unassessable (blinded):
  # add one photo per lesion
  dropped_lesions <- subset(emc_df_all, !(lesion_identifier %in% emc_df_sampled$lesion_identifier))
  set.seed(24)
  extra <- dropped_lesions %>%
    dplyr::group_by(lesion_identifier) %>%
    dplyr::slice_sample(n = 1) %>%
    dplyr::ungroup()
  emc_df_sampled <- dplyr::bind_rows(emc_df_sampled, extra)
}

# Additionally exclude assessments that were tagged as unassesable in either blinded or unblinded set #
blinded <- read.csv("blinded_tagged_unassessable.csv")
unblinded <- read.csv("unblinded_tagged_unassessable.csv")
remove <- unique(rbind(blinded, unblinded))

if (UNASSESSABLES_EXCLUDED) {
  emc_df_all     <- subset(emc_df_all, !(Assessment_ID_app %in% remove$x))
  emc_df_sampled <- subset(emc_df_sampled, !(Assessment_ID_app %in% remove$x))
  tagged_df      <- subset(tagged_df, !(id %in% remove$x))
}

rm(blinded)
rm(unblinded)
rm(remove)
rm(pigmented)

df_algo_derms <- calc_sens_spec_algo_derm_new(emc_df_sampled) 
df_algo_derms <- df_algo_derms[,c("fpr.fpr", "fpr.lower", "fpr.upper",
                                  "tpr.tpr", "tpr.lower", "tpr.upper",
                                  "category")]

df_combined <- calc_sens_spec_optimal2_new(emc_df_sampled, lower_threshold = lower_threshold, upper_threshold = upper_threshold) # Total dataset
df_combined <- df_combined[,c("fpr.fpr", "fpr.lower", "fpr.upper",
                                  "tpr.tpr", "tpr.lower", "tpr.upper",
                                  "category")]

df_overall_accuracy <- rbind(df_algo_derms, df_combined)

df_overall_accuracy$nrows <- nrow(emc_df_sampled)

#Save blinded or unblinded version, with or without unassesables#
blind_status <- ifelse(BLINDED, "blinded", "unblinded")
assessable_status <- ifelse(UNASSESSABLES_EXCLUDED, "unassessables_excluded", "unassessables_included")
base_name <- paste0(blind_status, "_", assessable_status, "_df_overall_accuracy.csv")
file_name <- file.path(getwd(), base_name)
write.csv(df_overall_accuracy, file_name, row.names = FALSE)

# 1. Read Dataset 1: Blinded & Excluded
set1 <- read.csv("blinded_unassessables_excluded_df_overall_accuracy.csv", header = TRUE)
set1$blinded <- TRUE
set1$unassessables_excluded <- TRUE

# 2. Read Dataset 2: Blinded & Included
set2 <- read.csv("blinded_unassessables_included_df_overall_accuracy.csv", header = TRUE)
set2$blinded <- TRUE
set2$unassessables_excluded <- FALSE

# 3. Read Dataset 3: Unblinded & Excluded
set3 <- read.csv("unblinded_unassessables_excluded_df_overall_accuracy.csv", header = TRUE)
set3$blinded <- FALSE
set3$unassessables_excluded <- TRUE

# 4. Read Dataset 4: Unblinded & Included
set4 <- read.csv("unblinded_unassessables_included_df_overall_accuracy.csv", header = TRUE)
set4$blinded <- FALSE
set4$unassessables_excluded <- FALSE

df_overall_accuracy <- rbind(set1, set2, set3, set4)

#Format
df_overall_accuracy_printable <- df_overall_accuracy
df_overall_accuracy_printable$sens <- paste(round(100*df_overall_accuracy_printable$tpr.tpr, 2),
                                            "% (95% CI ",
                                            round(100*df_overall_accuracy_printable$tpr.lower, 2),
                                            "% - ",
                                            round(100*df_overall_accuracy_printable$tpr.upper, 2),
                                            "%)",
                                            sep="")

df_overall_accuracy_printable$spec <- paste(round(100*(1-df_overall_accuracy_printable$fpr.fpr), 2),
                                            "% (95% CI ",
                                            round(100*(1-df_overall_accuracy_printable$fpr.upper), 2),
                                            "% - ",
                                            round(100*(1-df_overall_accuracy_printable$fpr.lower), 2),
                                            "%)",
                                            sep="")

df_overall_accuracy_printable[,c("sens", "spec", "category", "blinded", "unassessables_excluded", "nrows")]

#Generates supplemental table 10#
supplemental_table_10 <- data.frame(Category=c("column title",
                                              "CNN, sensitivity (95% CI)",
                                              "CNN, specificity (95% CI)",
                                              "Average panel of derms, sensitivity (95% CI)",
                                              "Average panel of derms, specificity (95% CI)",
                                              "Augmented service, sensitivity (95% CI)",
                                              "Augmented service, specificity (95% CI)"),
                                   
                                   Blinded_without_unassesables = c(paste("Blinded without unassesables (n=", subset(df_overall_accuracy_printable, 
                                                                                                                     category == "algo" & blinded == TRUE & unassessables_excluded == TRUE)$nrows, "*)", sep=""), #check n= by running nrow(emc_df_sampled)
                                                                    subset(df_overall_accuracy_printable, 
                                                                           category == "algo" & blinded == TRUE & unassessables_excluded == TRUE)$sens,
                                                                    subset(df_overall_accuracy_printable, 
                                                                           category == "algo" & blinded == TRUE & unassessables_excluded == TRUE)$spec,
                                                                    subset(df_overall_accuracy_printable, 
                                                                           category == "avg_derm" & blinded == TRUE & unassessables_excluded == TRUE)$sens,
                                                                    subset(df_overall_accuracy_printable, 
                                                                           category == "avg_derm" & blinded == TRUE & unassessables_excluded == TRUE)$spec,
                                                                    subset(df_overall_accuracy_printable, 
                                                                           category == "combined_service" & blinded == TRUE & unassessables_excluded == TRUE)$sens,
                                                                    subset(df_overall_accuracy_printable, 
                                                                           category == "combined_service" & blinded == TRUE & unassessables_excluded == TRUE)$spec),
                                   
                                   Blinded_with_unassessables = c(paste("Blinded without unassesables (n=", subset(df_overall_accuracy_printable, 
                                                                                                                   category == "algo" & blinded == TRUE & unassessables_excluded == FALSE)$nrows, "*)", sep=""), #check n= by running nrow(emc_df_sampled)
                                                                  subset(df_overall_accuracy_printable, 
                                                                         category == "algo" & blinded == TRUE & unassessables_excluded == FALSE)$sens,
                                                                  subset(df_overall_accuracy_printable, 
                                                                         category == "algo" & blinded == TRUE & unassessables_excluded == FALSE)$spec,
                                                                  subset(df_overall_accuracy_printable, 
                                                                         category == "avg_derm" & blinded == TRUE & unassessables_excluded == FALSE)$sens,
                                                                  subset(df_overall_accuracy_printable, 
                                                                         category == "avg_derm" & blinded == TRUE & unassessables_excluded == FALSE)$spec,
                                                                  subset(df_overall_accuracy_printable, 
                                                                         category == "combined_service" & blinded == TRUE & unassessables_excluded == FALSE)$sens,
                                                                  subset(df_overall_accuracy_printable, 
                                                                         category == "combined_service" & blinded == TRUE & unassessables_excluded == FALSE)$spec),
                                   
                                   Unblinded_without_unassesables= c(paste("Blinded without unassesables (n=", subset(df_overall_accuracy_printable, 
                                                                                                                      category == "algo" & blinded == FALSE & unassessables_excluded == TRUE)$nrows, "*)", sep=""), #check n= by running nrow(emc_df_sampled)
                                                                     subset(df_overall_accuracy_printable, 
                                                                            category == "algo" & blinded == FALSE & unassessables_excluded == TRUE)$sens,
                                                                     subset(df_overall_accuracy_printable, 
                                                                            category == "algo" & blinded == FALSE & unassessables_excluded == TRUE)$spec,
                                                                     subset(df_overall_accuracy_printable, 
                                                                            category == "avg_derm" & blinded == FALSE & unassessables_excluded == TRUE)$sens,
                                                                     subset(df_overall_accuracy_printable, 
                                                                            category == "avg_derm" & blinded == FALSE & unassessables_excluded == TRUE)$spec,
                                                                     subset(df_overall_accuracy_printable, 
                                                                            category == "combined_service" & blinded == FALSE & unassessables_excluded == TRUE)$sens,
                                                                     subset(df_overall_accuracy_printable, 
                                                                            category == "combined_service" & blinded == FALSE & unassessables_excluded == TRUE)$spec),
                                   
                                   Unblinded_with_unassessables = c(paste("Blinded without unassesables (n=", subset(df_overall_accuracy_printable, 
                                                                                                                     category == "algo" & blinded == FALSE & unassessables_excluded == FALSE)$nrows, "*)", sep=""), 
                                                                    subset(df_overall_accuracy_printable, 
                                                                           category == "algo" & blinded == FALSE & unassessables_excluded == FALSE)$sens,
                                                                    subset(df_overall_accuracy_printable, 
                                                                           category == "algo" & blinded == FALSE & unassessables_excluded == FALSE)$spec,
                                                                    subset(df_overall_accuracy_printable, 
                                                                           category == "avg_derm" & blinded == FALSE & unassessables_excluded == FALSE)$sens,
                                                                    subset(df_overall_accuracy_printable, 
                                                                           category == "avg_derm" & blinded == FALSE & unassessables_excluded == FALSE)$spec,
                                                                    subset(df_overall_accuracy_printable, 
                                                                           category == "combined_service" & blinded == FALSE & unassessables_excluded == FALSE)$sens,
                                                                    subset(df_overall_accuracy_printable, 
                                                                           category == "combined_service" & blinded == FALSE & unassessables_excluded == FALSE)$spec))

# write.xlsx(x = supplemental_table_10, file = "with_without_unassesbale_totalset.xlsx",
#                      col.names = TRUE, row.names = TRUE, append = FALSE)


