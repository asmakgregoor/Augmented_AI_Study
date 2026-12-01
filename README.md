# Augmented AI: combining a skin cancer CNN with a teledermatology reader panel

Analysis code for:
Augmented Intelligence for smartphone-based skin cancer triage
Anna M Smak Gregoor1 MD*, Tobias E Sangers1 MD PhD*, Henk van der Molen2 PhD*,
Justine Staal3, PhD, Gennady V Roshchupkin 4,5 PhD, Laura Zwaan3 PhD, Tamar Nijsten1 MD PhD, Marlies Wakkee1 MD PhD

1Department of Dermatology, Erasmus MC Cancer Institute, Rotterdam, the Netherlands
2 SkinVision, Amsterdam, The Netherlands
3 Erasmus Medical Center Rotterdam, Institute of Medical Education Research Rotterdam, Rotterdam, The Netherlands.
4 Department of Radiology and Nuclear Medicine, Erasmus MC University Medical Center Rotterdam, Rotterdam, the Netherlands.
5 Department of Epidemiology, Erasmus MC University Medical Center Rotterdam, Rotterdam, the Netherlands.


Authors of the code: A.M. Smak Gregoor, T. Sangers, H. van der Molen, J Staal.

## What the analysis does

Smartphone photos of skin lesions were assessed by a CNN and by six teledermatologists (readers). The readers assessed every photo twice: once **blinded** (without the CNN output) and once **unblinded** (with the CNN output).

Analyses focus on
1) Reader evaluation (individual, panel accuracy, prevalence effect, confidence)
2) Threshold evaluation of the CNN, readers, augmented service
3) Optimal delta F1 (augmented service-reader panel) of the combined service
4) Sensitivity analyses (blinded vs unblinded)
5) Subgroup analyses: clinical diagnoses, device type (iOS, Android), skintype, age, sex, real world impact


## Repository contents

| File | Purpose |
|---|---|
| `script_augmented_AI_repository.R` | Main analysis: all figures and tables except Figure 5 |
| `datasets_repository.R` | Reads and cleans the study data (getDataSets()); needs the study data, which are not public |
| `simulated_datasets_repository.R` | Generates a random dataset with the same structure (getDataSets() with the same interface); used when SIMULATED = TRUE |
| `functions_repository.R` | Accuracy measures, panel vote, bootstrap, threshold grid, cross-validation |
| `panel_functions_repository.R` | Reader- and panel-level helper functions |
| `plot_functions_repository.R` | ROC, aggregation and prevalence plots |
| `baselines_table1_repository.R` | Baseline characteristics (Supplementary Table 6); sourced by the main script |
| `sankey_repository.R` | Patient flow through the augmented service in production data (Figure 5) |
| `install_required_packages_repository.R` | Installs and loads the R packages |


| `Data_dictionary_clinical_dataset.xlsx` | All variables of the clinical (photo-level) dataset emc_df_all |
| `Data_dictionary_tags_dataset.xlsx` | All variables of the reader tag dataset tagged_df |

## Data

Since patients and participating readers did not consent to the publication of their data in repositories the underlying data 
collected for this study will not be made publicly available. Source data for Figures 2–4, Supplementary Figures 4–6, and 8–11 are provided in Supplementary Data 1. Additional summary statistics and study protocol can be shared on request for non-commercial, academic purposes. 
Proposals should be directed to m.wakkee@erasmusmc.nl and should include a short research proposal and the planned analyses. 
It will be reviewed by the study team who will respond within 2 months of receipt. Before access is granted, the requester must 
sign a data use agreement with the Erasmus MC. Under this agreement, the data may be used only for the approved purpose, 
may not be shared with third parties, may not be linked with other data or used to try to re-identify participants, 
must be stored securely, and must be destroyed when the project ends.

To run the code without the original data, simulated_datasets.R generates random data in the same format as the study data: 400 patients, 634 lesions, 750 clinical photos (assessed by all 6 readers in both phases) and 750 production photos (blinded phase only), divided over 11 tagging sets with 0% to 100% clinical photos. The simulation is built to have roughly realistic properties (blinded reader sensitivity about 0.78–0.93 and specificity about 0.68–0.85, CNN AUC about 0.89, about 73% of photos outside 0.21–0.93), but the simulated data do not reproduce the results of the manuscript. The data are generated with a fixed seed, so every run uses the same simulated data. It should be noted that simulated_datasets_repository.R was written using Claude (Opus 5.5), using input from the data dictionary files and other R.scripts provided in the repository.

## Requirements

* R ⟨version used, e.g. 4.5.2⟩
* Packages: data.table, dplyr, lubridate, corrplot, ROCR, rjson, PropCIs, ggplot2, gridExtra, cowplot, grid, gt, patchwork, caret, networkD3, htmltools, irr. `install_required_packages_repository.R` installs any that are missing.

## How to run

1) Set the working directory to the repository folder. Each script has its settings at the top.

2) Set own directory in install.packages_repository.

3) script_augmented_AI_repository.R is the main file.
Run analyses from there.
Note that multiple analyses require both BLINDED=TRUE and BLINDED=FALSE to have been run before the figures/tables can be generated. This follows logically in the run order when reading through the script.

Note: USE_FAKE_FILES = TRUE is a separate, tags-only mode. It uses the readers' consensus as the reference and is used for the production photos, which have no clinical record. All accuracy analyses run with USE_FAKE_FILES = FALSE, for the simulated data as for the study data.


## Reproducibility

Random steps use fixed seeds: 24 for the photo sample, 42 for the bootstrap, and 2026 for the cross-validation folds. With the same data and package versions, the results are identical between runs.

The parts of `datasets_repository.R` marked `REDACTED` hold study-specific corrections and exclusions of individual records. They are not needed to run the code on the simulated data.

## Citation

If you use this code, please cite the article above.
