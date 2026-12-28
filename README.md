# Supplementary Materials for the manuscript "Cumulative/Dynamic Time-Dependent ROC Analysis for Left-Truncated and Right-Censored Data"  
Code to implement the time-dependent ROC and reproduce the simulation studies and OPTN data application for the manuscript "Cumulative/Dynamic Time-Dependent ROC Analysis for Left-Truncated and Right-Censored Data"  

- **functions_timeROC_A1A2**: code for time-dependent AUC estimators and inference by bootstrap in Scenario A (right censoring can only occur after study entry);
- **functions_timeROC_B1B2**: code for time-dependent AUC estimators and inference by bootstrap in Scenario B (right censoring may occur before study entry);
- **run_sim_common_A1A2, run_sim_common_B1B2, run_sim_rare_A1A2, run_sim_rare_B1B2**: code for simulation studies in Scenario A or B, with a common outcome or a rare outcome.
- **report_sim_common_A1A2, report_sim_common_B1B2, report_sim_rare_A1A2, report_sim_rare_B1B2**: tabulate the simulation results.

The subdirectory **OPTNdata** contains the code used for the data application of the OPTN data.

- **kidpan_data_format**: column names and data types of the OPTN dataset;
- **data_prep**: load and preprocess the data, and split the dataset into the training and validation data;
- **descriptive**: provide summary statistics of the dataset;
- **model_training**: fitting the prediction model for mortality using the training data;
- **model_AUC**: evaluate the time-dependent AUC of the prediction model using the validation data;
- **plot_OPTN_ROC**: plot the time-dependent ROC curves;
- **plot_OPTN_AUC**: plot the time-dependent AUCs over time;
- **functions_timeROC_A1A2**: functions for time-dependent AUC estimators and inference by bootstrap;
- **functions_timeROC_curves_A1A2**: functions for time-dependent sensitivity and specificity estimators. 
