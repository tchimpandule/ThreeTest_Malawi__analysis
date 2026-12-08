# ==================================================================================================
# Comparative performance, implementation fidelity, and costs of the WHO three-test HIV testing
# strategy in Malawi: a national retrospective programme evaluation
#
# Script:   run_all.R
# Purpose:  Runs scripts 02-08 in order (01 optional)
# In paper: All results
# Input:    Restricted encounter-level data in Data/ (see README.md)
# Output:   output/<script name>/
# Author:   Tiwonge Chimpandule
# Updated:  7 December 2026 (revised manuscript)
# R:        4.6.1
# ==================================================================================================
# Runs the analysis scripts in order. Needs the restricted data in Data/ (see README.md).
# In RStudio: open ThreeTest_Malawi_analysis.Rproj, then open this file and click Source.
# Each script runs in its own fresh R session, so memory is released between scripts
# (the datasets are large). Output from each script is shown in the console.
# Script 01 builds the merged dataset from the raw register extract; set RUN_DATA_LOADING to TRUE to run it.
here::i_am("run_all.R")
RUN_DATA_LOADING <- FALSE

scripts <- c("01_data_loading.R", "02_analytic_dataset.R", "03_flowchart.R", "04_table1_ppv.R",
             "05_adjustment_factor.R", "06_table2_regression.R", "07_costs.R", "08_uncertainty_psa.R")
if (!RUN_DATA_LOADING) scripts <- scripts[-1]

rscript <- file.path(R.home("bin"), "Rscript")
old_wd <- setwd(here::here())
for (s in scripts) {
  cat("\n================", s, "================\n")
  status <- system2(rscript, c("--no-save", "--no-restore", shQuote(file.path("scripts", s))))
  if (status != 0) { setwd(old_wd); stop(s, " stopped with an error (see the messages above).") }
}
setwd(old_wd)
cat("\nAll scripts finished. Results are in the output/ folder.\n")
