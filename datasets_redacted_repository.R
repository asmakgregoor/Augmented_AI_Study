
source("functions_repository.R")
source("panel_functions_repository.R")
library("rjson")
library(dplyr)


nn_output_from_json <- function(id, json_data){
  return(json_data[[as.character(id)]]$neural_network_output)
}

data_source_from_json <- function(id, json_data){
  return(json_data[[as.character(id)]]$data_source)
}

set_name_from_json <- function(id, json_data){
  return(json_data[[as.character(id)]]$set_name)
}
age_from_json <- function(id, json_data){
  return(json_data[[as.character(id)]]$age)
}
gender_from_json <- function(id, json_data){
  return(json_data[[as.character(id)]]$gender)
}

device_type_from_json <- function(id, json_data){
  device_type = json_data[[as.character(id)]]$device_type
  
 if (device_type == 'android') return('Android')
  else if (device_type == 'iphone') return('iOS')
  else return('None')
  
}


## Load CSV files ####
getDataSets <- function(use_fake_files=FALSE, blinded=TRUE, exclude_unassessable = TRUE){
  
  if (blinded) {
    tagged_set_file = "data/book_of_labels-Study-set-blind-0-10-all-results.csv"
  } else {
    tagged_set_file = "data/book_of_labels-Study-set-nonblind-results.csv"
  }
  
  malignant_diagnoses <- c("mm", "bcc","lentigo-maligna", "scc", "ak", "bowen","atypical")
  
  if (use_fake_files) {
    tagged1 <- read.csv(tagged_set_file,header = T, sep = ";")
    othertags <- read.csv("data/othertags.csv",header = T, sep = ";")
    unique_assessment_ids <- unique(tagged1$id)
    nr_assessments <- length(unique_assessment_ids)
  
    # create a fake DF
    col_names <- c("Study_ID", "Assessment_ID_app", "Lesion_number","StudyID", "Lesionnumber", "StudyIDSVDB",
                   "Smartphone_type","Inclusion_date", "EMC_pt_ID","ASZ_pt_ID","GP_CP","Soort_foto","Suspected_control",
                   "Gender","Age","Fitzpatrick_skintype","Symptoms","Symptoms_free_text", "Bleading","Itching",
                   "Ulcerating","Changing","Foto_check","Location","Left_or_right", "Clinical_diagnosis",
                   "Clinical_risk", "SVA_risk","Unsuccessfull_photo_txt", "TD_risk", "PA_biopsy","PA_excision",
                   "PA_def","PA_def_cat","PA_risk","Diagnosis_risk","Remarks","FU_status", "Remarks_follow_up",
                   "location_plooi","Location_cat","Photo_taken_by", "PA_verkregen","Hulp_foto_patient",
                   "Hoe_foto_gemaakt","Control_suspicious", "Concordantie_soort","Ziekenhuis","Grootte_laesie",
                   "Time_until_photo","Afstand_tot_foto","Unsuccessfull_photo","INFORMED.CONSENT","Toelichting")
    data <- data.frame(matrix(nrow = nr_assessments, ncol = length(col_names)))
    colnames(data) <- col_names
    data["Assessment_ID_app"] <- unique_assessment_ids
    
    #Change othertags and first_diag. second_diag en third_diag into low/high
    tagged1$first_diag_other_HL <- tagged1$first_diag_other %in% othertags[othertags$Risk=="High",]$Diagnose
    tagged1$first_diag_other_HL <- ifelse(tagged1$first_diag_other_HL, "High", "Low")
    tagged1$second_diag_other_HL <- tagged1$second_diag_other %in% othertags[othertags$Risk == "High",]$Diagnose
    tagged1$second_diag_other_HL <- ifelse(tagged1$second_diag_other_HL, "High", "Low")
    tagged1$third_diag_other_HL <- tagged1$third_diag_other %in% othertags[othertags$Risk == "High",]$Diagnose
    tagged1$third_diag_other_HL <- ifelse(tagged1$third_diag_other_HL, "High", "Low")
    
  
    tagged1$first_diag_HL <- ifelse((tagged1$first_diag %in% malignant_diagnoses),
                                    "High", "Low")
    tagged1$second_diag_HL <- ifelse((tagged1$second_diag %in% malignant_diagnoses),
                                     "High", "Low")
    tagged1$third_diag_HL <- ifelse((tagged1$third_diag %in% malignant_diagnoses),
                                    "High", "Low")
    
    #Should visits doctor plus malignancy in dd#
    tagged1$should_visit_doctor_malignant <- tagged1$should_visit_doctor &
                                                  (tagged1$first_diag_HL == "High" |
                                                   tagged1$first_diag_other_HL == "High" |
                                                   tagged1$second_diag_HL == "High" |
                                                   tagged1$second_diag_other_HL == "High" |
                                                   tagged1$third_diag_HL == "High" |
                                                   tagged1$third_diag_other_HL == "High")
                                               

    consensus_risks <- unlist(lapply(data$Assessment_ID_app, consensus_risk, tagged1))
     
    first_diagnosis_risks <-unlist(lapply(data$Assessment_ID_app, risk_from_first_diagnosis, tagged1))
    
    # set Diagnosis_risk to consensus of derms
    data["Diagnosis_risk"] <- consensus_risks
    
#    data["RiskFromFirstDiagnosis"] <-first_diagnosis_risks
    
    
     
    # get the nn-output from the json book of labels
   
    # patientChars <- fromJSON(file="data/aai-labeling-set-12-09-22-patient-char.json")
    extra_data <-  fromJSON(file = sub("csv", "json", tagged_set_file))
    data["Algo_outcome"] <- unlist(lapply(data$Assessment_ID_app, nn_output_from_json, extra_data))
    data["nn_output"] <- unlist(lapply(data$Assessment_ID_app, nn_output_from_json, extra_data))
    print(nrow(data))

    data["data_source"] <- unlist(lapply(data$Assessment_ID_app, data_source_from_json, extra_data))
    data["set_name"] <- unlist(lapply(data$Assessment_ID_app, set_name_from_json, extra_data))
    data['Smartphone_type'] <-unlist(lapply(data$Assessment_ID_app, device_type_from_json, extra_data))
    data['Age'] <- unlist(lapply(data$Assessment_ID_app, age_from_json, extra_data))
    data['Gender'] <- unlist(lapply(data$Assessment_ID_app, gender_from_json, extra_data))
    data$Gender <- as.factor(data$Gender)
    # make SVA_risk from nn-output
    data["SVA_risk"] <- unlist(lapply(data$nn_output, risk_from_nn_outptut, 0.59))  
    
    # add two rows with a case that are not in tagged: just to test incorrect data 
    #data <- rbind(data, c(Assessment_ID_app=99))
    #data <- rbind( c(Assessment_ID_app=98), data)
    # create fake lesion identifier
    data$lesion_identifier <- data$Assessment_ID_app
    
    } else {
    #Main EMC database#
    wd = getwd()
    
    setwd("") #redacted repository
    data <- read.csv("", header = T, sep = ";")  #redacted file name
    
    #Tagged set
    setwd(wd)
    tagged1 <- read.csv(tagged_set_file, header = T, sep = ";")
    
    #other tags
    othertags <- read.csv("data/othertags.csv",header = T, sep = ";")
    
    data <- data[, c(colnames(data)[1],"Assessment_ID_app", "Lesion_number","StudyID", "Lesionnumber", "StudyIDSVDB", "Smartphone_type","Inclusion_date",
                     "EMC_pt_ID","ASZ_pt_ID","GP_CP","Soort_foto","Suspected_control","Gender","Age","Fitzpatrick_skintype","Symptoms","Symptoms_free_text",
                     "Bleading","Itching","Ulcerating","Changing","Foto_check","Location","Left_or_right", "Clinical_diagnosis","Clinical_risk",
                     "SVA_risk","Unsuccessfull_photo_txt", "TD_risk", "PA_biopsy","PA_excision","PA_def","PA_def_cat","PA_risk","Diagnosis_risk","Remarks","FU_status",
                     "Remarks_follow_up","location_plooi","Location_cat","Photo_taken_by", "PA_verkregen","Hulp_foto_patient","Hoe_foto_gemaakt","Control_suspicious",
                     "Concordantie_soort","Ziekenhuis","Grootte_laesie","Time_until_photo","Afstand_tot_foto","Unsuccessfull_photo", "Algo_outcome" , "INFORMED.CONSENT","Toelichting" )]
    
 
    names(data) <- c("Study_ID", "Assessment_ID_app", "Lesion_number","StudyID", "Lesionnumber", "StudyIDSVDB", 
                     "Smartphone_type","Inclusion_date","EMC_pt_ID","ASZ_pt_ID","GP_CP","Soort_foto","Suspected_control",
                     "Gender","Age","Fitzpatrick_skintype","Symptoms","Symptoms_free_text","Bleading","Itching",
                     "Ulcerating","Changing","Foto_check","Location","Left_or_right", "Clinical_diagnosis",
                     "Clinical_risk","SVA_risk","Unsuccessfull_photo_txt", "TD_risk", "PA_biopsy","PA_excision",
                     "PA_def","PA_def_cat","PA_risk","Diagnosis_risk","Remarks","FU_status","Remarks_follow_up",
                     "location_plooi","Location_cat","Photo_taken_by", "PA_verkregen","Hulp_foto_patient",
                     "Hoe_foto_gemaakt","Control_suspicious","Concordantie_soort","Ziekenhuis","Grootte_laesie",
                     "Time_until_photo","Afstand_tot_foto","Unsuccessfull_photo", "Algo_outcome" ,"INFORMED.CONSENT","Toelichting")
    
    #Create unique patient identifier
    #Most have a study ID, 425 lesions only an assessment id, used this in combination with patient id
    data$EMC_pt_ID[data$EMC_pt_ID == " "|data$EMC_pt_ID == ",999"] <- NA
    data$ASZ_pt_ID[data$ASZ_pt_ID == " "|data$ASZ_pt_ID == ",999"] <- NA
    data$combined_pt_ID <- ifelse(is.na(data$EMC_pt_ID), data$ASZ_pt_ID, data$EMC_pt_ID) 
        
    #Use Study_ID as pt_identifier and combined_pt_ID if missing
    data$pt_identifier <- ifelse(is.na(data$Study_ID), data$combined_pt_ID ,data$Study_ID)
    
    ## Clean up lesion number ##
    ## Checked missings in lesion_number, 103 rows NA - these are all separate lesions and can be treated as such
    ## Generate random lesion number ##
    check <- subset(data, is.na(data$Lesion_number))
    check <- check %>%
      group_by(Study_ID) %>%
      mutate(Lesion_number=1:n()) %>%
      ungroup()
    
    data <- subset(data, !is.na(data$Lesion_number))#sub out rows with missing lesion number
    data <- rbind(data, check) #reinsert rows with generated lesion number
    
    #Create unique lesion identifier
    data$lesion_identifier <- paste(data$pt_identifier, data$Lesion_number)
            
    ##Check number of patients and number of lesions before exclusions##
    table(!duplicated(data$pt_identifier))
    table(!duplicated(data$lesion_identifier))

    ##Clean and define PA_def
    data$PA_def[data$PA_def == " "] <- NA
    data$PA_def[data$PA_def == "9999"] <- NA
    data$PA_def[data$PA_def == "not obtained"] <- NA
    data$PA_def[data$PA_def == "By Mohs no malignancy spotted"] <- NA
    data$PA_def[data$PA_biopsy == "Not obtained"&data$PA_excision == "not obtained"] <- NA
    data$PA_def[data$PA_def == "51"] <- "Spongiotische dermatitis" #verified lesions against pathology report
    data$PA_def[data$PA_def == "dermatofibrosarcoma protuberans"] <- "Folliculitis" #verified against pathology report, misclassification
    
    #Create final_diagnosis = combi of PA_def and Clinical diagnosis
    data$finaldiagnose <- data$PA_def
    data$finaldiagnose <- ifelse(is.na(data$finaldiagnose), 
                                 data$Clinical_diagnosis, data$finaldiagnose)
    
    ##Mutate final diagnose in new clustered variable
    #trim final diagnose
    data$finaldiagnose <- trimws(data$finaldiagnose, which = "both")
    
    data <- data %>% mutate(finaldiagnose_cluster
                            =case_when(data$finaldiagnose %in% c("Lentigo maligna",
                                                                 "Melanoma",
                                                                 "Melanoma in situ",
                                                                 "Melanoma malignum",
                                                                 "Superficieel spreidend melanoom")~"MM", 
                                       data$finaldiagnose %in% c("Keratoacanthoma",
                                                                 "Squamous cell carcinoma",
                                                                 "Atypical squamous cell proliferation")~"PCC", 
                                       data$finaldiagnose %in% c("Basal cell carcinoma (type unspecified)",
                                                                 "Infiltrated basal cell carcinoma",
                                                                 "Micronodular basal cell carcinoma",
                                                                 "Mixed nodular and infiltrated BCC",
                                                                 "Mixed nodular superficial and infiltrated BCC",
                                                                 "Mixed superficial and nodular BCC",
                                                                 "Nodular basal cell carcinoma",
                                                                 "Other mixed BCC",
                                                                 "Superficial basal cell carcinoma",
                                                                 "Superficieel en sprieterig groeiend BCC")~"BCC",
                                       data$finaldiagnose %in% c("Actinic keratosis",
                                                                 "Atypical naevus",
                                                                 "Atypische navus",
                                                                 "Bowens disease",
                                                                 "Dysplastic naevus")~"Pre-malignant",
                                       data$finaldiagnose %in% c("acral nevus",
                                                                 "Angioma",
                                                                 "benign",
                                                                 "Benign",
                                                                 "benigne licheno?de keratose",
                                                                 "benigne lichenoïde keratose",
                                                                 "Blue naevus",
                                                                 "Chondrodermatitis",
                                                                 "Cornu cutaneum",
                                                                 "Deep penetrating naevus",
                                                                 "dermale naevus",
                                                                 "Dermatofibroma",
                                                                 "Dermatofibroom",
                                                                 "Eczema",
                                                                 "Ephelide",
                                                                 "Epidermal cyst",
                                                                 "Erythema",
                                                                 "Excoriation",
                                                                 "Fibroma",
                                                                 "fibroma pendulans",
                                                                 "Fibrous papule",
                                                                 "Folliculitis",
                                                                 "Hemangioma",
                                                                 "Hematoma",
                                                                 "hyperkeratotische crust",
                                                                 "Inflammation",
                                                                 "Inverted keratosis",
                                                                 "Lentigo solaris",
                                                                 "lichen simplx chronicus",
                                                                 "Lymphoplasmacytic dermatitis",
                                                                 "Milia",
                                                                 "Naevus flammeus",
                                                                 "Naevus naevocellularis",
                                                                 "Neurofirboma",
                                                                 "neurofibroom",
                                                                 "papillomateuze naevus",
                                                                 "Papillomateuze naevus",
                                                                 "Pickers nodule",
                                                                 "Pityriasis lichenoides",
                                                                 "Porokeratosis",
                                                                 "Psoriasis",
                                                                 "Reactive", 
                                                                 "Scar",
                                                                 "Sebaceous gland hyperplasia",
                                                                 "Seborrheic keratosis",
                                                                 "Spider naevus", 
                                                                 "Spongiotische dermatitis",
                                                                 "Telangiectasia",
                                                                 "Varices",
                                                                 "Vascular malformations", 
                                                                 "Verruca",
                                                                 "Verruca plana",
                                                                 "Verruca seborroica",
                                                                 "Verruca vulgaris",
                                                                 "Wound")~"Benign",
                                       data$finaldiagnose %in% c("Huidadnextumor",
                                                                 "Angiosarcoom",
                                                                 "dermatofibrosarcoma protuberans",
                                                                 "Lymphoma",
                                                                 "Atypical fibroxanthoma")~"malignant other",
                                       data$finaldiagnose %in% c("",
                                                                 "112")~"Missing exclude"))
                                                                 
       data <- data %>% mutate(class_for_top1_diagnosis
                            =case_when(data$finaldiagnose %in% c("Lentigo maligna")~"lentigo-maligna",
                                       
                                       data$finaldiagnose %in% c("Melanoma",
                                                                 "Melanoma in situ",
                                                                 "Melanoma malignum",
                                                                 "Superficieel spreidend melanoom")~"mm",
                                       
                                       data$finaldiagnose %in% c("Keratoacanthoma",
                                                                 "Squamous cell carcinoma",
                                                                 "Atypical squamous cell proliferation")~"scc",
                                       
                                       data$finaldiagnose %in% c("Basal cell carcinoma (type unspecified)",
                                                                 "Infiltrated basal cell carcinoma",
                                                                 "Micronodular basal cell carcinoma",
                                                                 "Mixed nodular and infiltrated BCC",
                                                                 "Mixed nodular superficial and infiltrated BCC",
                                                                 "Mixed superficial and nodular BCC",
                                                                 "Nodular basal cell carcinoma",
                                                                 "Other mixed BCC",
                                                                 "Superficial basal cell carcinoma",
                                                                 "Superficieel en sprieterig groeiend BCC")~"bcc",
                                       
                                       data$finaldiagnose %in% c("Actinic keratosis")~"ak",
                                       
                                       data$finaldiagnose %in% c("Atypical naevus",
                                                                 "Atypische navus",
                                                                 "Dysplastic naevus")~"atypical",
                                       
                                       data$finaldiagnose %in% c("Bowens disease")~"bowen",
                                       
                                       data$finaldiagnose %in% c("Angioma")~"angioma",
                                       
                                       data$finaldiagnose %in% c("Dermatofibroma", "Dermatofibroom")~"dermatofibroma",
                                       
                                       data$finaldiagnose %in% c("Ephelide")~"ephelis",
                                       
                                       data$finaldiagnose %in% c("xyz")~"hyperpigmentation",
                                       
                                       data$finaldiagnose %in% c("acral nevus", "Naevus naevocellularis", "Blue naevus",
                                                                 "Deep penetrating naevus", "dermale naevus", "papillomateuze naevus",
                                                                 "Papillomateuze naevus")~"nevus",
                                       
                                       data$finaldiagnose %in% c("Seborrheic keratosis", "Verruca seborroica")~"seb-keratosis",
                                       
                                       data$finaldiagnose %in% c("Lentigo solaris")~"solar-lentigo",
                                       
                                       data$finaldiagnose %in% c("Hemangioma", "Spider naevus", "Telangiectasia", "Vascular malformations", "Varices")~"vascular",
                                       
                                       data$finaldiagnose %in% c("Verruca", "Verruca plana", "Verruca vulgaris")~"wart",
                                       
                                       # From this point onwards diagnoses that were not amongst the standard tag options #
                                       data$finaldiagnose %in% c("benign",
                                                                 "Benign")~"benign",
                                       
                                       data$finaldiagnose %in% c("benigne licheno?de keratose",
                                                                 "benigne lichenoïde keratose")~"benigne lichneoide keratose",
                                       
                                       data$finaldiagnose %in% c("Chondrodermatitis")~"chondrodermatitis",
                                       
                                       data$finaldiagnose %in% c("Cornu cutaneum")~"cornu cutaneum",
                                       
                                       data$finaldiagnose %in% c("Eczema")~"eczema",
                                       
                                       data$finaldiagnose %in% c("Epidermal cyst")~"epidermal cyst",
                                       
                                       data$finaldiagnose %in% c("Erythema")~"erythema",
                                       
                                       data$finaldiagnose %in% c("Excoriation")~"excoriation",
                                       
                                       data$finaldiagnose %in% c("Fibroma")~"fibroma",
                                       
                                       data$finaldiagnose %in% c("fibroma pendulans")~"fibroma pendulans",
                                       
                                       data$finaldiagnose %in% c("Fibrous papule")~"fibrous papule",
                                       
                                       data$finaldiagnose %in% c("Folliculitis")~"folliculitis",
                                       
                                       data$finaldiagnose %in% c("Hematoma")~"hematoma",
                                       
                                       data$finaldiagnose %in% c("hyperkeratotische crust")~"hyperkeratotische crust",
                                       
                                       data$finaldiagnose %in% c("Inflammation")~"inflammation",
                                       
                                       data$finaldiagnose %in% c("Inverted keratosis")~"inverted keratosis",
                                       
                                       data$finaldiagnose %in% c("lichen simplx chronicus")~"lichen simplex chronicus",
                                       
                                       data$finaldiagnose %in% c("Lymphoplasmacytic dermatitis")~"lymphoplasmacytic dermatitis",
                                       
                                       data$finaldiagnose %in% c("Milia")~"milia",
                                       
                                       data$finaldiagnose %in% c("Naevus flammeus")~"naevus flammeus",
                                       
                                       data$finaldiagnose %in% c("Neurofirboma",
                                                                 "neurofibroom")~"neurofibroma",
                                       
                                       data$finaldiagnose %in% c("Pickers nodule")~"pickers nodule",
                                       
                                       data$finaldiagnose %in% c("Pityriasis lichenoides")~"pityriasis lichenoides",
                                       
                                       data$finaldiagnose %in% c("Porokeratosis")~"porokeratosis",
                                       
                                       data$finaldiagnose %in% c("Psoriasis")~"psoriasis",
                                       
                                       data$finaldiagnose %in% c("Reactive")~"reactive", 
                                       
                                       data$finaldiagnose %in% c("Scar")~"scar",
                                       
                                       data$finaldiagnose %in% c("Sebaceous gland hyperplasia")~"sebaceous gland hyperplasia",
                                       
                                       data$finaldiagnose %in% c("Spongiotische dermatitis")~"spongiotische dermatitis",
                                       
                                       data$finaldiagnose %in% c("Wound")~"wound",
                                       
                                       data$finaldiagnose %in% c("Huidadnextumor",
                                                                 "Angiosarcoom",
                                                                 "dermatofibrosarcoma protuberans",
                                                                 "Lymphoma",
                                                                 "Atypical fibroxanthoma")~"malignant other",
                                       
                                       data$finaldiagnose %in% c("",
                                                                 "112")~"Missing exclude"))
    
    #Create PA_verified yes/no
    data$PA_Verified <- ifelse(!is.na(data$PA_def), TRUE, FALSE)
    
    #Clean location lesion
    data$Location[data$Location == "12"] <- "elleboog"
    data <- data %>% mutate(Location_cat
                            =case_when(data$Location %in% c("hals",
                                                            "Scalp",
                                                            "frontaal",
                                                            "temporaal",
                                                            "oog(rondom)",
                                                            "preauriculair",
                                                            "retroauriculair",
                                                            "oor",
                                                            "wang",
                                                            "ala nasi",
                                                            "dorsum nasi",
                                                            "lip",
                                                            "kin",
                                                            "nasolabiale plooi",
                                                            "nek",
                                                            "neus",
                                                            "wenkbrauw",
                                                            "mondhoek",
                                                            "philtrum",
                                                            "achterhoofd",
                                                            "voorhoofd")~"Head and neck", 
                                       data$Location %in% c("rug",
                                                            "bovenrug",
                                                            "onderrug",
                                                            "flank",
                                                            "bil")~"Back",
                                       data$Location %in% c("Thorax",
                                                            "coeur",
                                                            "abdomen",
                                                            "bovenbuik",
                                                            "onderbuik",
                                                            "mamma",
                                                            "sleutelbeen",
                                                            "oksel")~"Thorax and abdomen",
                                       data$Location %in% c("bovenbeen",
                                                            "knie",
                                                            "onderbeen",
                                                            "voet",
                                                            "schouder",
                                                            "bovenarm",
                                                            "elleboog",
                                                            "onderarm",
                                                            "hand",
                                                            "arm",
                                                            "been",
                                                            "enkel")~"Extremities"))
    
    #make 1 smartphone type#
    data$Smartphone_type2 <- ifelse(data$Smartphone_type=="Android"|data$Smartphone_type=="Changed to Android", "Android", "iOS")
    
    #Classify variable types of data#
    data$Smartphone_type <- as.factor(data$Smartphone_type)
    data$GP_CP <- as.factor(data$GP_CP)
    data$Soort_foto <- as.factor(data$Soort_foto)
    data$Suspected_control <- as.factor(data$Suspected_control)
    data$Gender <- as.factor(data$Gender)
    data$Fitzpatrick_skintype <- as.factor(data$Fitzpatrick_skintype)
    data$Symptoms <- as.factor(data$Symptoms)
    data$Bleading <- as.factor(data$Bleading)
    data$Itching <- as.factor(data$Itching)
    data$Ulcerating <- as.factor(data$Ulcerating)
    data$Changing <- as.factor(data$Changing)
    data$Foto_check <- as.factor(data$Foto_check)
    data$Location <- as.factor(data$Location)
    data$Left_or_right <- as.factor(data$Left_or_right)
    data$SVA_risk <- as.factor(data$SVA_risk)
    data$TD_risk <- as.factor(data$TD_risk)
    data$PA_biopsy <- as.factor(data$PA_biopsy)
    data$PA_excision <- as.factor(data$PA_excision)
    data$PA_def <- as.factor(data$PA_def)
    data$Ziekenhuis <- as.factor(data$Ziekenhuis)
    
    #For Clinical risk en Pa risk, define missings#
    data$PA_risk[data$PA_risk == "Not available"] <- "NA"
    data$PA_risk[data$PA_risk == " "] <- "NA"
    data$PA_risk[data$PA_risk == "3"] <- "High" 
    table(data$PA_risk)
    data$PA_risk <- as.factor(data$PA_risk)
    
    data$Clinical_risk[data$Clinical_risk == " "] <- "NA"
    table(data$Clinical_risk)
    data$Clinical_risk <- as.factor(data$Clinical_risk)
    
    #Add in missing Diagnosis_risk classifications based on PA_risk en Clinical_risk
    table(data$Diagnosis_risk)
    data <- data %>% mutate(Diagnosis_risk = case_when(data$PA_risk == "High"~"High",
                                                     data$PA_risk == "Low"~"Low",
                                                     (data$PA_risk == "NA"&Clinical_risk == "High")~"High",
                                                     (data$PA_risk == "NA"&Clinical_risk == "Low")~"Low"))
    table(data$Diagnosis_risk)
    
    ## Redacted
    ## Manually corrected 22 misclassifications of the risk, checked and verified against database
    
    ## determine pa verified unique lesions for flowchart
    uniquelesions <-subset(data, !duplicated(data$lesion_identifier))
    table(uniquelesions$finaldiagnose_cluster, uniquelesions$PA_Verified)
    
    ## Check number of lesions with missing diagnoses
    check <- subset(data, data$finaldiagnose_cluster == "Missing exclude")
    
    # Dataset starts with 1525 lesions
    # Exclude cases with missing diagnosis : Note these are 5 lesions, are represented in flow chart as well# 
    data <- subset(data, data$finaldiagnose_cluster != "Missing exclude")
    
    table(!duplicated(data$pt_identifier))
    table(!duplicated(data$lesion_identifier))
    ## Excluded are 1 people, 5 lesions 
    
    ##Other exclusions
    data <- subset(data, data$Assessment_ID_app != "REDACTED_ID" & data$Assessment_ID_app != "REDACTED_ID") # were not tagged
    data <- subset(data, data$Assessment_ID_app != "REDACTED_ID") # Either a faulty PA or risk ID, since it could not be 
                                                            # retrieved which was true = excluded, count as final diagnosis
                                                            # missing since we don't know the correct ground truth
    
    table(!duplicated(data$pt_identifier))
    table(!duplicated(data$lesion_identifier))
    ## Excluded are 1 people, 3 lesions
    
    #Change othertags and first_diag. second_diag en third_diag into low/high
    tagged1$first_diag_other_HL <- tagged1$first_diag_other %in% othertags[othertags$Risk == "High",]$Diagnose
    tagged1$first_diag_other_HL <- ifelse(tagged1$first_diag_other_HL, "High", "Low")
    tagged1$second_diag_other_HL <- tagged1$second_diag_other %in% othertags[othertags$Risk == "High",]$Diagnose
    tagged1$second_diag_other_HL <- ifelse(tagged1$second_diag_other_HL, "High", "Low")
    tagged1$third_diag_other_HL <- tagged1$third_diag_other %in% othertags[othertags$Risk == "High",]$Diagnose
    tagged1$third_diag_other_HL <- ifelse(tagged1$third_diag_other_HL, "High", "Low")
    
    
    
    tagged1$first_diag_HL <- ifelse((tagged1$first_diag %in% malignant_diagnoses),
                                    "High", "Low")
    tagged1$second_diag_HL <- ifelse((tagged1$second_diag %in% malignant_diagnoses),
                                    "High", "Low")
    tagged1$third_diag_HL <- ifelse((tagged1$third_diag %in% malignant_diagnoses),
                                    "High", "Low")
    
    #Should visits doctor plus malignancy in dd#
    tagged1$should_visit_doctor_malignant <- tagged1$should_visit_doctor  &
                                              (tagged1$first_diag_HL == "High" |
                                               tagged1$first_diag_other_HL == "High" |
                                               tagged1$second_diag_HL == "High" |
                                               tagged1$second_diag_other_HL == "High" |
                                               tagged1$third_diag_HL == "High" |
                                               tagged1$third_diag_other_HL == "High")
                                               
     ## Make sure unassessables are still rated as unassessable  ##
    tagged1$is_pigmented <- ifelse(tagged1$is_unassessable==TRUE, NA, tagged1$is_pigmented)
    tagged1$should_visit_doctor <- ifelse(tagged1$is_unassessable==TRUE, NA, tagged1$should_visit_doctor)
    
    tagged1$first_diag_other_HL <- ifelse(tagged1$is_unassessable==TRUE, NA, tagged1$first_diag_other_HL)
    tagged1$second_diag_other_HL <- ifelse(tagged1$is_unassessable==TRUE, NA, tagged1$second_diag_other_HL)
    tagged1$third_diag_other_HL <- ifelse(tagged1$is_unassessable==TRUE, NA, tagged1$third_diag_other_HL)
    
    tagged1$first_diag_HL <- ifelse(tagged1$is_unassessable==TRUE, NA, tagged1$first_diag_HL)
    tagged1$second_diag_HL <- ifelse(tagged1$is_unassessable==TRUE, NA, tagged1$second_diag_HL)
    tagged1$third_diag_HL <- ifelse(tagged1$is_unassessable==TRUE, NA, tagged1$third_diag_HL)
    
    
    tagged1$should_visit_doctor_malignant <- ifelse(tagged1$is_unassessable==TRUE, NA, tagged1$should_visit_doctor_malignant)                                          


    tagged1 <- data %>%
      rename(id=Assessment_ID_app) %>%
      select(id, Diagnosis_risk, finaldiagnose_cluster, class_for_top1_diagnosis) %>%
      merge(tagged1, ., by="id", all = TRUE)
      
      #probable misclassifications
    check <- subset(tagged1,
                    (tagged1$Diagnosis_risk=="Low" & tagged1$finaldiagnose_cluster=="BCC")|
                      (tagged1$Diagnosis_risk=="Low" & tagged1$finaldiagnose_cluster=="PCC")|
                      (tagged1$Diagnosis_risk=="Low" & tagged1$finaldiagnose_cluster=="Pre-malignant")|
                      (tagged1$Diagnosis_risk=="High" & tagged1$finaldiagnose_cluster=="Benign")
    )
    
    check <- subset(check, !duplicated(check$id))
    #subset these lesions in the main database to see whats wrong
    check_for_export <- subset(data, data$Assessment_ID_app %in% check$id)
    #write.csv(check_for_export, file = "data/check_for_possible_misclassifications.csv")

    ## Make confusion matrix_management and management_accuracy
    tagged1$ConfusionMatrix_Management <- case_when(tagged1$should_visit_doctor_malignant ==TRUE & tagged1$Diagnosis_risk=="High" ~ "TP",
                                                   tagged1$should_visit_doctor_malignant ==FALSE & tagged1$Diagnosis_risk=="High" ~ "FN",
                                                   tagged1$should_visit_doctor_malignant ==TRUE & tagged1$Diagnosis_risk=="Low" ~ "FP",
                                                   tagged1$should_visit_doctor_malignant ==FALSE & tagged1$Diagnosis_risk=="Low" ~ "TN")


    tagged1$ManagementAccuracy <- ifelse(tagged1$ConfusionMatrix_Management=="TP"|tagged1$ConfusionMatrix_Management=="TN", 1, 0)


    #tagged1$overlap <- ifelse(tagged1$should_visit_doctor!=tagged1$should_visit_doctor_malignant_diagnoses, TRUE, FALSE)
    
    tagged1$ConfusionMatrix_Accuracy <- case_when(tagged1$first_diag_HL=="High" & tagged1$Diagnosis_risk=="High" ~ "TP",
                                                  tagged1$first_diag_HL=="Low" & tagged1$Diagnosis_risk=="High" ~ "FN",
                                                  tagged1$first_diag_HL=="High" & tagged1$Diagnosis_risk=="Low" ~ "FP",
                                                  tagged1$first_diag_HL=="Low" & tagged1$Diagnosis_risk=="Low" ~ "TN")

    tagged1$DiagnosticAccuracy <- ifelse(tagged1$ConfusionMatrix_Accuracy=="TP" | tagged1$ConfusionMatrix_Accuracy=="TN", 1, 0)
    
    ## Top 1 diagnosis accuracy derms ## 
    tagged1$top_1_accuracy <- case_when((tagged1$first_diag == tagged1$class_for_top1_diagnosis) & tagged1$Diagnosis_risk=="High" ~ "TP",
                                        (tagged1$first_diag != tagged1$class_for_top1_diagnosis) & tagged1$Diagnosis_risk=="High" ~ "FN",
                                        (tagged1$first_diag != tagged1$class_for_top1_diagnosis) & tagged1$Diagnosis_risk=="Low" ~ "FP",
                                        (tagged1$first_diag == tagged1$class_for_top1_diagnosis) & tagged1$Diagnosis_risk=="Low" ~ "TN")
    tagged1$top_1_accuracy <- ifelse(tagged1$is_unassessable==TRUE, NA, tagged1$top_1_accuracy)
    
    
    ## Top 3 diagnosis accuracy derms ## 
    tagged1$top3_string <- paste(tagged1$first_diag, tagged1$second_diag, tagged1$third_diag) 
    tagged1$top_3_accuracy <- mapply(grepl, tagged1$class_for_top1_diagnosis, tagged1$top3_string)
    tagged1$top_3_accuracy <- case_when(tagged1$top_3_accuracy == TRUE & tagged1$Diagnosis_risk=="High" ~ "TP",
                                        tagged1$top_3_accuracy == FALSE & tagged1$Diagnosis_risk=="High" ~ "FN",
                                        tagged1$top_3_accuracy == TRUE & tagged1$Diagnosis_risk=="Low" ~ "TN",
                                        tagged1$top_3_accuracy == FALSE & tagged1$Diagnosis_risk=="Low" ~ "FP")
    tagged1$top_3_accuracy <- ifelse(tagged1$is_unassessable==TRUE, NA, tagged1$top_3_accuracy)
    
    ## Incorporate cases with other
    check_others_in_first_diag <- subset(tagged1, tagged1$first_diag=="other")
    check_others_in_dd <- subset(tagged1, tagged1$first_diag=="other"|tagged1$second_diag=="other"|tagged1$third_diag=="other")
    
    ## These are probably easiest if we just manually check whether they are correct and override the code with our assessment ##
    check_others_in_dd <- check_others_in_dd[,c("id", "worker", "first_diag", "first_diag_other",
                                                "second_diag", "second_diag_other", "third_diag", "third_diag_other",
                                                "Diagnosis_risk", "finaldiagnose_cluster", "class_for_top1_diagnosis", "top3_string")]
    #exclude production data 
    check_others_in_dd <- subset(check_others_in_dd, !is.na(check_others_in_dd$finaldiagnose_cluster))
    #write.xlsx(check_others_in_dd, file="data/other_tags_for_top1_top3_accuracy.xlsx")
    
    ## Correct top 1 and top 3 class_accuracy for other tags ##
    class_others <- read.csv("data/20240508_edited_other_tags_for_top1_top3_accuracy.csv", header = T, sep = ",")
    names(class_others)[names(class_others) == "top_1_accuracy_consensus"] <- "top_1_accuracy_others"
    names(class_others)[names(class_others) == "top_3_accuracy_consensus"] <- "top_3_accuracy_others"
    
    class_others$top_1_accuracy_others <- ifelse(is.na(class_others$top_1_accuracy_others), "exclude", class_others$top_1_accuracy_others)
    class_others$top_3_accuracy_others <- ifelse(is.na(class_others$top_3_accuracy_others), "exclude", class_others$top_3_accuracy_others)
    
    tagged1 <- merge(tagged1, class_others[,c("id", "worker" ,
                                                 "top_1_accuracy_others",
                                                 "top_3_accuracy_others")],
                       by = c("id", "worker"), all = TRUE)
    
    tagged1$top_1_accuracy <- case_when(tagged1$top_1_accuracy_others == "TRUE" & tagged1$Diagnosis_risk=="High" ~ "TP",
                                        tagged1$top_1_accuracy_others == "FALSE" & tagged1$Diagnosis_risk=="High" ~ "FN",
                                        tagged1$top_1_accuracy_others == "TRUE" & tagged1$Diagnosis_risk=="Low" ~ "TN",
                                        tagged1$top_1_accuracy_others == "FALSE" & tagged1$Diagnosis_risk=="Low" ~ "FP",
                                        is.na(tagged1$top_1_accuracy_others) ~ tagged1$top_1_accuracy,
                                        tagged1$top_1_accuracy_others == "exclude" ~ NA)
    
    tagged1$top_3_accuracy <- case_when(tagged1$top_3_accuracy_others == "TRUE" & tagged1$Diagnosis_risk=="High" ~ "TP",
                                        tagged1$top_3_accuracy_others == "FALSE" & tagged1$Diagnosis_risk=="High" ~ "FN",
                                        tagged1$top_3_accuracy_others == "TRUE" & tagged1$Diagnosis_risk=="Low" ~ "TN",
                                        tagged1$top_3_accuracy_others == "FALSE" & tagged1$Diagnosis_risk=="Low" ~ "FP",
                                        is.na(tagged1$top_3_accuracy_others) ~ tagged1$top_3_accuracy,
                                        tagged1$top_3_accuracy_others == "exclude" ~ NA)

    # get neural_network_output, data_source and set_name
    extra_data <-  fromJSON(file = sub("csv", "json", "data/book_of_labels-Study-set-blind-0-10-all-results.csv"))
    data["nn_output"] <- unlist(lapply(data$Assessment_ID_app, nn_output_from_json, extra_data))
    data["data_source"] <- unlist(lapply(data$Assessment_ID_app, data_source_from_json, extra_data))
    data["set_name"] <- unlist(lapply(data$Assessment_ID_app, set_name_from_json, extra_data))


    
    cutoff <- 0.59

    data$alg_output <- case_when(data$nn_output > cutoff & data$Diagnosis_risk=="High" ~ "TP",
                                 data$nn_output < cutoff & data$Diagnosis_risk=="High" ~ "FN",
                                 data$nn_output > cutoff & data$Diagnosis_risk=="Low" ~ "FP",
                                 data$nn_output < cutoff & data$Diagnosis_risk=="Low" ~ "TN")
    test <- tagged1 %>%
      select(id, is_pigmented, is_unassessable) %>%
      group_by(id) %>%
      mutate(sumpigmented = sum(is_pigmented, na.rm=TRUE)) %>%
      ungroup()
    
    test <- test %>%
      group_by(id) %>%
      mutate(sumassesed = sum(is_unassessable, na.rm=TRUE)) %>%
      subset(!duplicated(id)) %>%
      ungroup()
    
    test$sumassesed <- 6 - test$sumassesed
    test$percentagepigmented <- (test$sumpigmented/test$sumassesed)*100

    data$pigmented <- data$Assessment_ID_app %in% test[test$percentagepigmented > 50,]$id
    
    tagged1$majority_pigmented <- tagged1$id %in% data[data$pigmented ==TRUE,]$Assessment_ID_app
    
    pigmented <- tagged1[, c("id", "majority_pigmented")]
    
    if (BLINDED) {
      wd <- getwd()
      file_name <- file.path(wd, "listofpigmented.csv")
      write.csv(pigmented, file_name, row.names = FALSE)
    }

    tagged1$phonetypeios <- tagged1$id %in% data[data$Smartphone_type2=="iOS",]$Assessment_ID_app
    tagged1$phonetypeandroid <- tagged1$id %in% data[data$Smartphone_type2=="Android",]$Assessment_ID_app
    tagged1$phonetypeios[tagged1$phonetypeios==TRUE] <- "iOS"
    tagged1$phonetypeandroid[tagged1$phonetypeandroid==TRUE] <- "Android"
    tagged1$phonetype <- case_when(tagged1$phonetypeios=="iOS"~"iOS",
                                   tagged1$phonetypeandroid=="Android"~"Android",
                                   tagged1$phonetypeios!="iOS"&tagged1$phonetypeandroid!="Android"~"NA")
    tagged1 <- tagged1 %>%
      select(-phonetypeios, -phonetypeandroid)
      
      # Remove row with missing value for worker #
      tagged1 <- subset(tagged1, !is.na(tagged1$worker))
      
      ##check number of lesions before exclusion of unassesables ##
      laesiondata <- subset(data, !duplicated(data$lesion_identifier))
      table(laesiondata$finaldiagnose_cluster, laesiondata$PA_Verified)


   
  }
  
  if (exclude_unassessable) data <- remove_more_than_3_derms_unassessable(data, tagged1)
  # determine test outcomes for algo
  data$algo_test_outcome <- unlist(mapply(test_outcome_from_risk_and_ground_truth, data$SVA_risk, data$Diagnosis_risk)) #let op dermconsensus=ground truth, deze kun je aanpassen op diagnose_def (High/lwo risk), plus willen we ipv SVA_risk nn-output gebruiken en omscoren?
  # determine test outcomes for each derm
  data <- add_individual_derm_test_outcomes(data, tagged1)
  data <- add_individual_derm_should_visit(data, tagged1)
  
  

  return(list('emc_df' = data, 'tagged_df' = tagged1))
}  

# remove rows of photos where more than 3 derms tag unassessable
remove_more_than_3_derms_unassessable <- function(df, tagged_data){
  nr_unassessable <- function(id, df1){
     return(df1[df1$id == id, ]$is_unassessable)
  }

  print("removing if more than 3 derms tag unassessable:")
  nr_unassessable_per_assessment <- aggregate(is_unassessable ~ id, tagged_data, sum)
  print(paste("rows before", nrow(df)))

  df$nr_unassessable <- unlist(lapply(df$Assessment_ID_app, nr_unassessable, nr_unassessable_per_assessment))
  unassesable_id <- subset(df, nr_unassessable > 3)
  unassesable_id <- unassesable_id$Assessment_ID_app
  df <- subset(df, nr_unassessable < 4)
  print(paste("rows after ", nrow(df)))

  if (BLINDED) {
    wd <- getwd()
    file_name <- file.path(wd, "blinded_tagged_unassessable.csv")
    write.csv(unassesable_id, file_name, row.names = FALSE)
  } else {
    wd <- getwd()
    file_name <- file.path(wd, "unblinded_tagged_unassessable.csv")
    write.csv(unassesable_id, file_name, row.names = FALSE)
  }

  return(df)


}


