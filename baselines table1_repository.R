##
#Script Baselines table 1


#Baselines table (run on clinical data)
ptdata <- subset(emc_df_all, !duplicated(emc_df_all$pt_identifier))
laesiedata <- subset(emc_df_all, !duplicated(emc_df_all$lesion_identifier))
npt <-length(ptdata$pt_identifier)
nls <- length(laesiedata$lesion_identifier)

## Symptoms other
symptoms_other <- subset(laesiedata, laesiedata$Symptoms=="Yes" & laesiedata$Itching==" "& laesiedata$Bleading==" "& laesiedata$Ulcerating==" " & laesiedata$Changing==" ")
nrow(symptoms_other)

table1_studydata <- data.frame(datatype = c("Patient characteristics",
                                            "Age, (yrs)",
                                            "Sex, % (n)",
                                            "Sex, % (n)",
                                            "Skintype, % (n)",
                                            "Skintype, % (n)",
                                            "Skintype, % (n)",
                                            "Skintype, % (n)",
                                            "Skintype, % (n)",
                                            "Lesion characteristics",
                                            "Location, % (n)",
                                            "Location, % (n)",
                                            "Location, % (n)",
                                            "Location, % (n)",
                                            "Symptoms, % (n)",
                                            "Symptoms, % (n)",
                                            "Symptoms, % (n)",
                                            "Symptoms, % (n)",
                                            "Symptoms, % (n)",
                                            "Symptoms, % (n)",
                                            "Symptoms, % (n)",
                                            "Photos",
                                            "iOS, % (n)",
                                            "Android, % (n)"),
                               vartype = c("Patient characteristics",
                                           "Age, (yrs)",
                                           "Male",
                                           "Female",
                                           "Fitzpatrick 1",
                                           "Fitzpatrick 2",
                                           "Fitzpatrick 3",
                                           "Fitzpatrick 4",
                                           "Missing",
                                           "Lesion characteristics",
                                           "Back",
                                           "Head and neck",
                                           "Thorax and abdomen",
                                           "Extremities",
                                           "None",
                                           "Itching",
                                           "Bleading",
                                           "Ulcerating",
                                           "Changing",
                                           "Other",
                                           "Missing",
                                           "Photos",
                                           "iOS",
                                           "Android"),
                               studydata = c(paste("N = ", npt, sep=""),
                                             paste(mean(ptdata$Age), " (", sd(ptdata$Age), ")"),
                                             
                                             paste((round(((table(ptdata$Gender)["Male"]/npt)*100), 2))," (" ,table(ptdata$Gender)["Male"],")" ),
                                             paste((round(((table(ptdata$Gender)["Female"]/npt)*100), 2)), " (" ,table(ptdata$Gender)["Female"],")"),
                                             
                                             paste((round(((table(ptdata$Fitzpatrick_skintype)["1"]/npt)*100), 2)), " (", table(ptdata$Fitzpatrick_skintype)["1"],")"),
                                             paste((round(((table(ptdata$Fitzpatrick_skintype)["2"]/npt)*100), 2)), " (", table(ptdata$Fitzpatrick_skintype)["2"],")"),
                                             paste((round(((table(ptdata$Fitzpatrick_skintype)["3"]/npt)*100), 2)), " (", table(ptdata$Fitzpatrick_skintype)["3"],")"),
                                             paste((round(((table(ptdata$Fitzpatrick_skintype)["4"]/npt)*100), 2)), " (", table(ptdata$Fitzpatrick_skintype)["4"],")"),
                                             paste((round(((table(ptdata$Fitzpatrick_skintype)["Not available"]/npt)*100), 2)), " (", table(ptdata$Fitzpatrick_skintype)["Not available"],")"),
                                             paste("N = ", nls, sep=""), 
                                             paste((round(((table(laesiedata$Location_cat)["Back"]/nls)*100), 2)), " (", table(laesiedata$Location_cat)["Back"],")"),
                                             paste((round(((table(laesiedata$Location_cat)["Head and neck"]/nls)*100), 2)), " (", table(laesiedata$Location_cat)["Head and neck"],")"),
                                             paste((round(((table(laesiedata$Location_cat)["Thorax and abdomen"]/nls)*100), 2)), " (", table(laesiedata$Location_cat)["Thorax and abdomen"],")"),
                                             paste((round(((table(laesiedata$Location_cat)["Extremities"]/nls)*100), 2)), " (", table(laesiedata$Location_cat)["Extremities"],")"),
                                             
                                             paste((round((((table(laesiedata$Symptoms)["No"]+table(laesiedata$Symptoms)[" "])/nls)*100),2)), " (", table(laesiedata$Symptoms)["No"]+table(laesiedata$Symptoms)[" "],")"),
                                             paste((round(((table(laesiedata$Itching)["itching"]/nls)*100),2)), " (", table(laesiedata$Itching)["itching"],")"),
                                             paste((round(((table(laesiedata$Bleading)["bleading"]/nls)*100),2)), " (", table(laesiedata$Bleading)["bleading"],")"),
                                             paste((round(((table(laesiedata$Ulcerating)["ulcerating"]/nls)*100),2)), " (", table(laesiedata$Ulcerating)["ulcerating"],")"),
                                             paste((round(((table(laesiedata$Changing)["changing"]/nls)*100),2)), " (", table(laesiedata$Changing)["changing"],")"),
                                             paste((round(((nrow(symptoms_other)/nls)*100),2)), " (", nrow(symptoms_other),")"), #other
                                             paste((round(((table(laesiedata$Symptoms)["Missing"]/nls)*100),2)), " (", table(laesiedata$Symptoms)["Missing"],")"),
                                             
                                             paste("N = ", length(emc_df_all$pt_identifier), sep=""),
                                             paste((round(((table(emc_df_all$Smartphone_type2)["iOS"]/length(emc_df_all$pt_identifier))*100),2)), " (", table(emc_df_all$Smartphone_type2)["iOS"],")"),
                                             paste((round(((table(emc_df_all$Smartphone_type2)["Android"]/length(emc_df_all$pt_identifier))*100),2)), " (", table(emc_df_all$Smartphone_type2)["Android"],")" )))


