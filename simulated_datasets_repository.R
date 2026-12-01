#simulated_datasets_repository#

################################################################################
# simulated_datasets.R
#
# Drop-in replacement for datasets.R. It generates a RANDOM dataset with the same
# structure as the study data, so that the full analysis pipeline can be run
# without access to the (non-shareable) study data.
#
# getDataSets() has the same arguments and return value as in datasets.R:
#   list(emc_df    = one row per clinical photo   (see Data_dictionary_clinical_dataset.xlsx),
#        tagged_df = one row per reader tag       (see Data_dictionary_tags_dataset.xlsx))
#
# The simulated "world" (patients, lesions, photos, CNN output and the reader tags of
# both reading phases) is generated with a fixed seed, so every call returns the same
# photos and IDs; only the requested reading phase (blinded/unblinded) differs.
#
# The data are random. They have roughly realistic properties but do NOT reproduce
# the results of the manuscript.
################################################################################

source("functions_repository.R")
source("panel_functions_repository.R")
library(dplyr)

SIM_READERS <- c(1, 2, 3, 4, 5, 7)   # reader 7 is called "Reader 6" in the manuscript


simulate_study_world <- function(seed = 2026, n_patients = 400, n_lesions = 634,
                                 n_clin_photos = 750, n_prod_photos = 750) {
  
  # do not disturb the random number stream of the calling script
  if (exists(".Random.seed", envir = globalenv())) {
    old_seed <- get(".Random.seed", envir = globalenv())
    on.exit(assign(".Random.seed", old_seed, envir = globalenv()), add = TRUE)
  }
  set.seed(seed)
  
  ## ---- model parameters ---------------------------------------------------
  r_sens  <- c(0.86, 0.83, 0.78, 0.93, 0.92, 0.90)  # blinded sensitivity per reader
  r_spec  <- c(0.80, 0.81, 0.85, 0.68, 0.75, 0.71)  # blinded specificity per reader
  w_read  <- 0.4     # share of the reader latent score driven by how malignant a lesion looks
  c_cnn   <- 0.4     # same for the CNN (so CNN and readers partly make the same errors)
  k_cnn   <- 4.0     # spread of the CNN output on the logit scale (~73% of photos outside 0.21-0.93)
  mu_high <- 1.728   # separation of high vs low risk for the CNN (AUC ~0.89)
  a_cnn   <- qlogis(0.59) - k_cnn * 0.553   # at the 0.59 operating point: Se ~0.88, Sp ~0.71
  p_follow_cnn_unblinded <- 0.15  # unblinded phase: chance that a reader follows the CNN advice
  p_high_production      <- 0.08  # share of high-risk lesions among production photos
  
  ## ---- diagnosis catalogue --------------------------------------------------
  dx <- data.frame(
    finaldiagnose = c("Melanoma", "Lentigo maligna",
                      "Nodular basal cell carcinoma", "Superficial basal cell carcinoma",
                      "Squamous cell carcinoma", "Keratoacanthoma", "Atypical fibroxanthoma",
                      "Actinic keratosis", "Bowens disease", "Dysplastic naevus",
                      "Naevus naevocellularis", "dermale naevus", "Blue naevus", "acral nevus",
                      "Papillomateuze naevus", "Lentigo solaris", "Seborrheic keratosis",
                      "Verruca seborroica", "Inverted keratosis", "Angioma", "Dermatofibroma",
                      "Epidermal cyst", "Scar", "Sebaceous gland hyperplasia", "Fibroma", "Hemangioma"),
    cluster = c("MM", "MM", "BCC", "BCC", "PCC", "PCC", "malignant other",
                "Pre-malignant", "Pre-malignant", "Pre-malignant",
                rep("Benign", 16)),
    top1 = c("mm", "lentigo-maligna", "bcc", "bcc", "scc", "scc", "malignant other",
             "ak", "bowen", "atypical",
             "nevus", "nevus", "nevus", "nevus", "nevus", "solar-lentigo", "seb-keratosis",
             "seb-keratosis", "inverted keratosis", "angioma", "dermatofibroma",
             "epidermal cyst", "scar", "sebaceous gland hyperplasia", "fibroma", "vascular"),
    risk   = c(rep("High", 10), rep("Low", 16)),
    p_pigm = c(0.90, 0.95, 0.15, 0.10, 0.02, 0.02, 0.00, 0.05, 0.10, 0.95,
               0.90, 0.60, 1.00, 0.90, 0.60, 1.00, 0.80, 0.80, 0.50, 0.20, 0.50,
               0.00, 0.10, 0.00, 0.20, 0.20),
    p_pa   = c(1.00, 1.00, 0.95, 0.95, 0.95, 0.95, 1.00, 0.30, 0.80, 1.00,
               0.50, 0.40, 0.60, 0.60, 0.50, 0.10, 0.20, 0.20, 0.60, 0.10, 0.40,
               0.50, 0.30, 0.30, 0.40, 0.20),
    weight = c(50, 12, 140, 136, 65, 10, 3, 91, 30, 16,
               230, 40, 8, 4, 4, 136, 135, 10, 8, 35, 60, 25, 15, 25, 20, 24),
    stringsAsFactors = FALSE)
  
  malig_tags  <- c("mm", "bcc", "scc", "ak", "bowen", "atypical", "lentigo-maligna")
  benign_tags <- c("nevus", "seb-keratosis", "solar-lentigo", "angioma", "dermatofibroma",
                   "ephelis", "hyperpigmentation", "vascular", "wart")
  
  loc_names <- c("wang", "voorhoofd", "neus", "Scalp", "rug", "bovenrug", "Thorax", "abdomen",
                 "bovenarm", "onderarm", "onderbeen", "hand")
  loc_cats  <- c(rep("Head and neck", 4), rep("Back", 2), rep("Thorax and abdomen", 2),
                 rep("Extremities", 4))
  
  ## ---- patients -------------------------------------------------------------
  pts <- data.frame(
    Study_ID = 10000 + seq_len(n_patients),
    Gender   = sample(c("Male", "Female"), n_patients, replace = TRUE, prob = c(0.55, 0.45)),
    Age      = as.integer(pmin(95, pmax(18, round(rnorm(n_patients, 66, 14))))),
    Fitzpatrick_skintype = sample(c("1", "2", "3", "4", "Not available"), n_patients,
                                  replace = TRUE, prob = c(0.15, 0.50, 0.25, 0.05, 0.05)),
    Ziekenhuis = sample(c("EMC", "ASZ"), n_patients, replace = TRUE, prob = c(0.7, 0.3)),
    Inclusion_date = format(as.Date("2021-03-01") + sample(0:700, n_patients, replace = TRUE), "%d-%m-%Y"),
    stringsAsFactors = FALSE)
  
  ## ---- lesions (every patient has at least one) -----------------------------
  les <- data.frame(pt = sort(c(seq_len(n_patients),
                                sample(n_patients, n_lesions - n_patients, replace = TRUE))))
  les$Lesion_number <- ave(les$pt, les$pt, FUN = seq_along)
  les$dx   <- sample(nrow(dx), n_lesions, replace = TRUE, prob = dx$weight)
  les$Z    <- rnorm(n_lesions)                       # how malignant the lesion looks
  les$pigm <- runif(n_lesions) < dx$p_pigm[les$dx]
  les$pa   <- runif(n_lesions) < dx$p_pa[les$dx]     # histopathology verified
  head_prone <- dx$cluster[les$dx] %in% c("BCC", "PCC") | dx$finaldiagnose[les$dx] == "Actinic keratosis"
  les$loc <- ifelse(head_prone,
                    sample(loc_names, n_lesions, replace = TRUE, prob = c(rep(0.15, 4), rep(0.05, 8))),
                    sample(loc_names, n_lesions, replace = TRUE))
  les$Symptoms <- sample(c("No", "Yes", " ", "Missing"), n_lesions, replace = TRUE,
                         prob = c(0.50, 0.38, 0.08, 0.04))
  sym_flag <- function(label, p) ifelse(les$Symptoms == "Yes" & runif(n_lesions) < p, label, " ")
  les$Itching    <- sym_flag("itching", 0.35)
  les$Bleading   <- sym_flag("bleading", 0.25)
  les$Ulcerating <- sym_flag("ulcerating", 0.10)
  les$Changing   <- sym_flag("changing", 0.40)
  
  ## ---- clinical photos (some lesions photographed with both an iOS and an Android phone)
  ph_les <- sort(c(seq_len(n_lesions), sample(n_lesions, n_clin_photos - n_lesions)))
  second_photo <- duplicated(ph_les)
  phone_first  <- sample(c("iOS", "Android"), n_lesions, replace = TRUE, prob = c(0.6, 0.4))
  phone_clin   <- ifelse(second_photo,
                         ifelse(phone_first[ph_les] == "iOS", "Android", "iOS"),
                         phone_first[ph_les])
  
  ## ---- production photos (app users, no clinical record) --------------------
  prod_high <- runif(n_prod_photos) < p_high_production
  hi_rows <- which(dx$risk == "High")
  lo_rows <- which(dx$risk == "Low")
  prod_dx <- ifelse(prod_high,
                    sample(hi_rows, n_prod_photos, replace = TRUE, prob = dx$weight[hi_rows]),
                    sample(lo_rows, n_prod_photos, replace = TRUE, prob = dx$weight[lo_rows]))
  
  ## ---- all photos -----------------------------------------------------------
  N <- n_clin_photos + n_prod_photos
  photos <- data.frame(
    id          = sample(100000:999999, N),
    data_source = rep(c("study", "production"), c(n_clin_photos, n_prod_photos)),
    les_row     = c(ph_les, rep(NA_integer_, n_prod_photos)),
    dx          = c(les$dx[ph_les], prod_dx),
    Smartphone_type2 = c(phone_clin, sample(c("iOS", "Android"), n_prod_photos, replace = TRUE,
                                            prob = c(0.55, 0.45))),
    Age    = c(pts$Age[les$pt[ph_les]],
               as.integer(pmin(90, pmax(18, round(rnorm(n_prod_photos, 50, 15)))))),
    Gender = c(pts$Gender[les$pt[ph_les]],
               sample(c("Male", "Female"), n_prod_photos, replace = TRUE)),
    pigm   = c(les$pigm[ph_les], runif(n_prod_photos) < dx$p_pigm[prod_dx]),
    stringsAsFactors = FALSE)
  photos$high <- dx$risk[photos$dx] == "High"
  photos$top1 <- dx$top1[photos$dx]
  # latent "looks malignant" score per photo; production benign lesions look more clearly benign
  photos$Zp <- c(sqrt(0.8) * les$Z[ph_les] + sqrt(0.2) * rnorm(n_clin_photos),
                 rnorm(n_prod_photos) + ifelse(prod_high, 0, -1.0))
  L <- ifelse(photos$high, mu_high, 0) + sqrt(c_cnn) * photos$Zp + sqrt(1 - c_cnn) * rnorm(N)
  photos$nn_output <- plogis(a_cnn + k_cnn * L)
  photos$bad <- runif(N) < 0.03   # poor quality photo, often tagged unassessable
  
  ## ---- tagging sets: 11 blinded sets with 0%, 10%, ..., 100% clinical photos --
  set_names  <- paste0("blind_", c(4, 1, 3, 5, 0, 10, 2, 9, 7, 6, 8))
  study_frac <- seq(0, 1, by = 0.1)
  n_c <- round(study_frac * n_clin_photos / sum(study_frac))
  n_c[6] <- n_c[6] + n_clin_photos - sum(n_c)
  n_p <- round((1 - study_frac) * n_prod_photos / sum(1 - study_frac))
  n_p[6] <- n_p[6] + n_prod_photos - sum(n_p)
  photos$set_name <- c(sample(rep(set_names, n_c)), sample(rep(set_names, n_p)))
  nonblind_set <- sample(paste0("nonblind_", 0:10), N, replace = TRUE)
  
  ## ---- reader decisions ('should visit a doctor because of possible malignancy')
  n_r <- length(SIM_READERS)
  call_blind <- matrix(FALSE, N, n_r)
  for (j in seq_len(n_r)) {
    R <- sqrt(w_read) * photos$Zp + sqrt(1 - w_read) * rnorm(N)
    call_blind[, j] <- ifelse(photos$high, R > qnorm(1 - r_sens[j]), R > qnorm(r_spec[j]))
  }
  cnn_call <- photos$nn_output >= 0.59
  follow   <- matrix(runif(N * n_r) < p_follow_cnn_unblinded, N, n_r)
  call_unblind <- ifelse(follow, cnn_call, call_blind)
  
  p_unass <- ifelse(photos$bad, 0.75, 0.015)
  unass_blind   <- matrix(runif(N * n_r) < p_unass, N, n_r)
  unass_unblind <- matrix(runif(N * n_r) < p_unass, N, n_r)
  
  ## ---- build the raw tag files (as exported from the tagging tool) -----------
  make_tags <- function(calls, unass, rows, set_label) {
    idx <- rep(rows, times = n_r)
    rj  <- rep(seq_len(n_r), each = length(rows))
    n_t <- length(idx)
    pos <- calls[cbind(idx, rj)]
    un  <- unass[cbind(idx, rj)]
    truth <- photos$top1[idx]
    first <- second <- third <- rep("", n_t)
    svd <- rep(FALSE, n_t)
    for (t in seq_len(n_t)) {
      if (un[t]) next
      if (pos[t]) {
        svd[t]   <- TRUE
        first[t] <- if (truth[t] %in% malig_tags && runif(1) < 0.7) truth[t] else sample(malig_tags, 1)
        pool <- setdiff(c(malig_tags, benign_tags), first[t])
      } else {
        svd[t]   <- runif(1) < 0.1   # e.g. a benign lesion with another reason to see a doctor
        first[t] <- if (truth[t] %in% benign_tags && runif(1) < 0.65) truth[t] else sample(benign_tags, 1)
        pool <- setdiff(benign_tags, first[t])
        # malignancy only in the differential when no doctor visit is advised
        if (!svd[t] && runif(1) < 0.3) pool <- c(pool, malig_tags)
      }
      second[t] <- if (runif(1) < 0.75) sample(pool, 1) else "no-diagnosis"
      third[t]  <- if (second[t] != "no-diagnosis" && runif(1) < 0.6) sample(setdiff(pool, second[t]), 1) else "no-diagnosis"
    }
    pig <- ifelse(un, FALSE, ifelse(photos$pigm[idx], runif(n_t) < 0.9, runif(n_t) < 0.1))
    correct_visit <- pos == photos$high[idx]
    conf_v <- as.integer(pmin(10, pmax(1, round(rnorm(n_t, ifelse(correct_visit, 7.5, 6), 1.6)))))
    conf_d <- as.integer(pmin(10, pmax(1, round(rnorm(n_t, ifelse(first == truth, 7.5, 6), 1.6)))))
    conf_v[un] <- NA
    conf_d[un] <- NA
    data.frame(id = photos$id[idx], worker = SIM_READERS[rj], X = seq_len(n_t) - 1L,
               labeling_set = set_label[idx], is_unassessable = un,
               unassessable_reason = ifelse(un, "image quality", ""),
               first_diag = first, first_diag_other = "",
               second_diag = second, second_diag_other = "",
               third_diag = third, third_diag_other = "",
               is_pigmented = pig, should_visit_doctor = svd,
               confidence_diagnosis = conf_d, confidence_doctor_visit = conf_v,
               stringsAsFactors = FALSE)
  }
  
  study_rows   <- which(photos$data_source == "study")
  tags_blind   <- make_tags(call_blind, unass_blind, seq_len(N), photos$set_name)   # clinical + production
  tags_unblind <- make_tags(call_unblind, unass_unblind, study_rows, nonblind_set)  # clinical only
  
  ## ---- clinical database (one row per clinical photo) ------------------------
  cr <- study_rows
  n  <- length(cr)
  l  <- photos$les_row[cr]
  p  <- les$pt[l]
  d  <- dx[photos$dx[cr], ]
  nn <- photos$nn_output[cr]
  emc <- data.frame(
    Study_ID          = pts$Study_ID[p],
    Assessment_ID_app = photos$id[cr],
    Lesion_number     = les$Lesion_number[l],
    StudyID           = pts$Study_ID[p],
    Lesionnumber      = les$Lesion_number[l],
    StudyIDSVDB       = as.character(pts$Study_ID[p]),
    Smartphone_type   = ifelse(photos$Smartphone_type2[cr] == "Android" & runif(n) < 0.05,
                               "Changed to Android", photos$Smartphone_type2[cr]),
    Inclusion_date    = pts$Inclusion_date[p],
    EMC_pt_ID         = ifelse(pts$Ziekenhuis[p] == "EMC", paste0("E", 500000 + p), NA),
    ASZ_pt_ID         = ifelse(pts$Ziekenhuis[p] == "ASZ", paste0("A", 700000 + p), NA),
    GP_CP             = sample(c("gp referral", "cp dermatologist", "benign control"), n,
                               replace = TRUE, prob = c(0.5, 0.3, 0.2)),
    Soort_foto        = "staff gouden standaard",
    Suspected_control = ifelse(d$risk == "High", "suspected lesion", "control lesion"),
    Gender            = pts$Gender[p],
    Age               = pts$Age[p],
    Fitzpatrick_skintype = pts$Fitzpatrick_skintype[p],
    Symptoms          = les$Symptoms[l],
    Symptoms_free_text = "",
    Bleading          = les$Bleading[l],
    Itching           = les$Itching[l],
    Ulcerating        = les$Ulcerating[l],
    Changing          = les$Changing[l],
    Foto_check        = "Correct",
    Location          = les$loc[l],
    Left_or_right     = sample(c("Left", "Right", " "), n, replace = TRUE),
    Clinical_diagnosis = d$finaldiagnose,
    Clinical_risk     = d$risk,
    SVA_risk          = ifelse(nn >= 0.59, "High", "Low"),
    Unsuccessfull_photo_txt = "",
    TD_risk           = sample(c("see doctor", "monitor ", "no specific advice"), n, replace = TRUE),
    PA_biopsy         = NA,
    PA_excision       = NA,
    PA_def            = ifelse(les$pa[l], d$finaldiagnose, NA),
    PA_def_cat        = ifelse(les$pa[l], d$cluster, NA),
    PA_risk           = ifelse(les$pa[l], d$risk, "NA"),
    Diagnosis_risk    = d$risk,
    Remarks           = "",
    FU_status         = "",
    Remarks_follow_up = "",
    location_plooi    = 1L,
    Location_cat      = loc_cats[match(les$loc[l], loc_names)],
    Photo_taken_by    = "Clinical staff",
    PA_verkregen      = ifelse(les$pa[l], "ja", "nee"),
    Hulp_foto_patient = " ",
    Hoe_foto_gemaakt  = "loodrecht",
    Control_suspicious = ifelse(d$risk == "High", "Suspicious", "Control"),
    Concordantie_soort = "nvt",
    Ziekenhuis        = pts$Ziekenhuis[p],
    Grootte_laesie    = "",
    Time_until_photo  = sample(1:50, n, replace = TRUE),
    Afstand_tot_foto  = as.character(sample(3:15, n, replace = TRUE)),
    Unsuccessfull_photo = "none",
    Algo_outcome      = as.character(round(nn, 5)),
    INFORMED.CONSENT  = "ja",
    Toelichting       = "",
    stringsAsFactors  = FALSE)
  
  emc$combined_pt_ID    <- ifelse(is.na(emc$EMC_pt_ID), emc$ASZ_pt_ID, emc$EMC_pt_ID)
  emc$pt_identifier     <- emc$Study_ID
  emc$lesion_identifier <- paste(emc$pt_identifier, emc$Lesion_number)
  emc$finaldiagnose     <- d$finaldiagnose
  emc$finaldiagnose_cluster    <- d$cluster
  emc$class_for_top1_diagnosis <- d$top1
  emc$PA_Verified       <- les$pa[l]
  emc$Smartphone_type2  <- ifelse(emc$Smartphone_type %in% c("Android", "Changed to Android"), "Android", "iOS")
  emc$nn_output         <- nn
  emc$data_source       <- "study"
  emc$set_name          <- photos$set_name[cr]
  emc$alg_output <- case_when(nn > 0.59 & emc$Diagnosis_risk == "High" ~ "TP",
                              nn < 0.59 & emc$Diagnosis_risk == "High" ~ "FN",
                              nn > 0.59 & emc$Diagnosis_risk == "Low"  ~ "FP",
                              nn < 0.59 & emc$Diagnosis_risk == "Low"  ~ "TN")
  for (v in c("Smartphone_type", "GP_CP", "Soort_foto", "Suspected_control", "Gender",
              "Fitzpatrick_skintype", "Symptoms", "Bleading", "Itching", "Ulcerating", "Changing",
              "Foto_check", "Location", "Left_or_right", "SVA_risk", "TD_risk", "PA_biopsy",
              "PA_excision", "PA_def", "Ziekenhuis", "PA_risk", "Clinical_risk")) {
    emc[[v]] <- as.factor(emc[[v]])
  }
  
  list(photos = photos, emc = emc, tags_blind = tags_blind, tags_unblind = tags_unblind)
}


## ---- tag processing (same derivations as datasets.R) -------------------------

sim_add_tag_derivatives <- function(tags) {
  malignant_diagnoses <- c("mm", "bcc", "lentigo-maligna", "scc", "ak", "bowen", "atypical")
  # the simulated data contain no free-text 'other' diagnoses
  tags$first_diag_other_HL  <- "Low"
  tags$second_diag_other_HL <- "Low"
  tags$third_diag_other_HL  <- "Low"
  tags$first_diag_HL  <- ifelse(tags$first_diag  %in% malignant_diagnoses, "High", "Low")
  tags$second_diag_HL <- ifelse(tags$second_diag %in% malignant_diagnoses, "High", "Low")
  tags$third_diag_HL  <- ifelse(tags$third_diag  %in% malignant_diagnoses, "High", "Low")
  tags$should_visit_doctor_malignant <- tags$should_visit_doctor &
    (tags$first_diag_HL == "High" | tags$second_diag_HL == "High" | tags$third_diag_HL == "High")
  tags
}

sim_process_tags_clinical <- function(tags, emc) {
  tags <- sim_add_tag_derivatives(tags)
  
  # unassessable tags carry no rating
  u <- tags$is_unassessable
  for (v in c("is_pigmented", "should_visit_doctor", "first_diag_other_HL", "second_diag_other_HL",
              "third_diag_other_HL", "first_diag_HL", "second_diag_HL", "third_diag_HL",
              "should_visit_doctor_malignant")) {
    tags[[v]][u] <- NA
  }
  
  gt <- data.frame(id = emc$Assessment_ID_app,
                   Diagnosis_risk = emc$Diagnosis_risk,
                   finaldiagnose_cluster = emc$finaldiagnose_cluster,
                   class_for_top1_diagnosis = emc$class_for_top1_diagnosis,
                   stringsAsFactors = FALSE)
  tags <- merge(tags, gt, by = "id", all = TRUE)
  
  svm <- tags$should_visit_doctor_malignant
  tags$ConfusionMatrix_Management <- case_when(svm == TRUE  & tags$Diagnosis_risk == "High" ~ "TP",
                                               svm == FALSE & tags$Diagnosis_risk == "High" ~ "FN",
                                               svm == TRUE  & tags$Diagnosis_risk == "Low"  ~ "FP",
                                               svm == FALSE & tags$Diagnosis_risk == "Low"  ~ "TN")
  tags$ManagementAccuracy <- ifelse(tags$ConfusionMatrix_Management == "TP" |
                                      tags$ConfusionMatrix_Management == "TN", 1, 0)
  
  tags$ConfusionMatrix_Accuracy <- case_when(tags$first_diag_HL == "High" & tags$Diagnosis_risk == "High" ~ "TP",
                                             tags$first_diag_HL == "Low"  & tags$Diagnosis_risk == "High" ~ "FN",
                                             tags$first_diag_HL == "High" & tags$Diagnosis_risk == "Low"  ~ "FP",
                                             tags$first_diag_HL == "Low"  & tags$Diagnosis_risk == "Low"  ~ "TN")
  tags$DiagnosticAccuracy <- ifelse(tags$ConfusionMatrix_Accuracy == "TP" |
                                      tags$ConfusionMatrix_Accuracy == "TN", 1, 0)
  
  cls <- tags$class_for_top1_diagnosis
  tags$top_1_accuracy <- case_when(tags$first_diag == cls & tags$Diagnosis_risk == "High" ~ "TP",
                                   tags$first_diag != cls & tags$Diagnosis_risk == "High" ~ "FN",
                                   tags$first_diag != cls & tags$Diagnosis_risk == "Low"  ~ "FP",
                                   tags$first_diag == cls & tags$Diagnosis_risk == "Low"  ~ "TN")
  tags$top_1_accuracy[tags$is_unassessable %in% TRUE] <- NA
  
  tags$top3_string <- paste(tags$first_diag, tags$second_diag, tags$third_diag)
  hit3 <- mapply(function(pat, s) if (is.na(pat)) NA else grepl(pat, s, fixed = TRUE),
                 cls, tags$top3_string, USE.NAMES = FALSE)
  tags$top_3_accuracy <- case_when(hit3 == TRUE  & tags$Diagnosis_risk == "High" ~ "TP",
                                   hit3 == FALSE & tags$Diagnosis_risk == "High" ~ "FN",
                                   hit3 == TRUE  & tags$Diagnosis_risk == "Low"  ~ "TN",
                                   hit3 == FALSE & tags$Diagnosis_risk == "Low"  ~ "FP")
  tags$top_3_accuracy[tags$is_unassessable %in% TRUE] <- NA
  tags$top_1_accuracy_others <- NA
  tags$top_3_accuracy_others <- NA
  
  ios_ids     <- emc$Assessment_ID_app[emc$Smartphone_type2 == "iOS"]
  android_ids <- emc$Assessment_ID_app[emc$Smartphone_type2 == "Android"]
  tags$phonetype <- ifelse(tags$id %in% ios_ids, "iOS",
                           ifelse(tags$id %in% android_ids, "Android", "NA"))
  
  tags <- subset(tags, !is.na(tags$worker))
  tags
}

# clinical photos where more than 3 readers tagged unassessable
sim_unassessable_ids <- function(tags, ids) {
  tags <- tags[tags$id %in% ids, ]
  nu <- tapply(tags$is_unassessable, tags$id, sum)
  as.integer(names(nu)[nu > 3])
}

# clinical photos rated pigmented by more than half of the readers who could assess them
sim_pigmented_ids <- function(tags, ids) {
  tags  <- tags[tags$id %in% ids, ]
  n_pig <- tapply(tags$is_pigmented & !tags$is_unassessable, tags$id, sum)
  n_ass <- tapply(!tags$is_unassessable, tags$id, sum)
  pct   <- n_pig / n_ass * 100
  as.integer(names(pct)[!is.na(pct) & pct > 50])
}


## ---- main entry point, same interface as datasets.R --------------------------

getDataSets <- function(use_fake_files = FALSE, blinded = TRUE, exclude_unassessable = TRUE) {
  
  world    <- simulate_study_world()
  tags_raw <- if (blinded) world$tags_blind else world$tags_unblind
  
  if (!use_fake_files) {
    # clinical photos with their clinical/histopathological ground truth
    data     <- world$emc
    clin_ids <- data$Assessment_ID_app
    
    # Helper files that datasets.R writes during a run and the main script reads.
    # Both reading phases are simulated here, so both lists are written at once.
    write.csv(data.frame(x = sim_unassessable_ids(world$tags_blind, clin_ids)),
              "blinded_tagged_unassessable.csv", row.names = FALSE)
    write.csv(data.frame(x = sim_unassessable_ids(world$tags_unblind, clin_ids)),
              "unblinded_tagged_unassessable.csv", row.names = FALSE)
    pig_ids <- sim_pigmented_ids(world$tags_blind, clin_ids)   # defined on the blinded phase, as in datasets.R
    all_ids <- unique(world$tags_blind$id)
    write.csv(data.frame(id = all_ids, majority_pigmented = all_ids %in% pig_ids),
              "listofpigmented.csv", row.names = FALSE)
    
    data$pigmented <- data$Assessment_ID_app %in% pig_ids
    tagged1 <- sim_process_tags_clinical(tags_raw, data)
    tagged1$majority_pigmented <- tagged1$id %in% pig_ids
    
  } else {
    # tags-only mode (USE_FAKE_FILES = TRUE): all tagged photos, reader consensus as reference
    tagged1 <- sim_add_tag_derivatives(tags_raw)
    ph <- world$photos[world$photos$id %in% tagged1$id, ]
    data <- data.frame(Assessment_ID_app = ph$id, stringsAsFactors = FALSE)
    data$Diagnosis_risk   <- unlist(lapply(data$Assessment_ID_app, consensus_risk, tagged1))
    data$Algo_outcome     <- ph$nn_output
    data$nn_output        <- ph$nn_output
    data$data_source      <- ph$data_source
    data$set_name         <- ph$set_name
    data$Smartphone_type  <- ph$Smartphone_type2
    data$Smartphone_type2 <- ph$Smartphone_type2
    data$Age              <- ph$Age
    data$Gender           <- as.factor(ph$Gender)
    data$SVA_risk         <- unlist(lapply(data$nn_output, risk_from_nn_outptut, 0.59))
    data$lesion_identifier <- data$Assessment_ID_app
  }
  
  # remove photos where more than 3 readers tagged unassessable (as in datasets.R)
  if (exclude_unassessable) {
    nu <- tapply(tagged1$is_unassessable, tagged1$id, sum)
    data$nr_unassessable <- as.integer(nu[as.character(data$Assessment_ID_app)])
    print(paste("rows before", nrow(data)))
    data <- data[data$nr_unassessable < 4, ]
    print(paste("rows after ", nrow(data)))
  }
  
  # test outcomes for the CNN and for each reader
  data$algo_test_outcome <- unlist(mapply(test_outcome_from_risk_and_ground_truth,
                                          data$SVA_risk, data$Diagnosis_risk))
  data <- add_individual_derm_test_outcomes(data, tagged1)
  data <- add_individual_derm_should_visit(data, tagged1)
  
  return(list('emc_df' = data, 'tagged_df' = tagged1))
}
