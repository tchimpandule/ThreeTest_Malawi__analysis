# Analysis code: WHO three-test HIV testing strategy in Malawi

**Comparative performance, implementation fidelity, and costs of the WHO three-test HIV testing strategy in Malawi: a national retrospective programme evaluation**

These are the R scripts used for the analysis in the paper, in the order they are run. They are shared so that the methods can be checked and reused.

**They need the encounter-level HIV testing data, which are not public, and will not run without them.** The main results can be reproduced from aggregated data with the companion package `ThreeTest_Malawi_Reproducibility`.

## Changes made for sharing

The scripts are the ones used for the analysis, with these changes:
- data are read from `Data/` with `here::here()`, instead of fixed paths on the analyst's computer;
- results are written to `output/<script name>/`;
- each script starts with a header giving the paper, what the script does, the tables and figures it produces, its input and output, the author and the date;
- comments that referred to old file names or table numbers were updated;
- analyses not reported in the paper were removed: the repeat-encounter analysis (repeat encounters are discussed as a limitation only), a subgroup table, the missing-indicator sensitivity model and a check of the irregular records. The complete-case check of the table 2 model is kept because the response to Reviewer 6 (comment 4) cites it;
- the reviewer checks and the figure S5 script were merged into the scripts they belong with, and the scripts were renumbered 01–08 (the old numbers are listed in `CHANGES_TO_SCRIPTS.txt`);
- the fidelity CI is now calculated from the data rather than from typed-in counts;
- the table 2 script also saves the intercept and the SD of the facility random intercept, which were added to table 2 at peer review.

Every change is listed in `CHANGES_TO_SCRIPTS.txt`. No other analysis code was changed.

## Scripts

| Script | What it does | Paper |
|---|---|---|
| `01_data_loading.R` | Reads the HTS register extract, codes the variables and links facilities; saves `hts_merged.feather` | Methods |
| `02_analytic_dataset.R` | Assigns algorithm pathways, compliance and interpretation; applies inclusion and exclusion; saves the analytic datasets; tables of irregular records | Appendix figure S1, tables S1 and S2 |
| `03_flowchart.R` | Counts for the flow diagram; implementation fidelity with its 95% CI; number of facilities with data | Appendix figure S1; Results (fidelity; 863 of 867 facilities) |
| `04_table1_ppv.R` | Classifications under both strategies, PPV, specificity, potential false positives, overall and by subgroup | Table 1 |
| `05_adjustment_factor.R` | Links retesting and reference-laboratory results for clients with a T1+/T2+/T3− result; adjustment factor overall and by sex and age; facility-level validation; figure S5 | Appendix S2 and S4 (figures S5, S6 and S7) |
| `06_table2_regression.R` | Bayesian logistic regression (INLA) with a facility random effect; intercept and SD of the facility random intercept; missing values by covariate; previous result of recent retesters; complete-case check | Table 2; appendix S1.1 and table S3; Discussion; response to Reviewer 6, comment 4 |
| `07_costs.R` | Kit use and costs of each strategy; cost per false-positive diagnosis averted; cost offset; sensitivity analyses; incremental cost and time to cost offset by persistent discordance and wastage (section 19); full diagnostic testing cost of each strategy (section 20) | Table 3, appendix S5 and figure S8 |
| `08_uncertainty_psa.R` | Uncertainty in the adjustment factor; scenario analyses; probabilistic sensitivity analysis; verification-before-ART and duration scenarios | Appendix table S4, S5.8 (inputs in table S10) and table S11; uncertainty intervals in table 3 |

`run_all.R` runs scripts 02–08 in order. Script 01 needs the raw register extract; to include it, set `RUN_DATA_LOADING <- TRUE` in `run_all.R`.

## Data needed (not included)

Put the restricted data in a `Data/` folder inside this project. The `.gitignore` file keeps `Data/` and `output/` out of the repository, so the data are never committed:

| File | Used by |
|---|---|
| `Data/raw/HTS.csv` | 01: HTS register extract (ScanForm), Nov 1, 2022, to Dec 19, 2025 |
| `Data/processed/dhamis_facility.feather` | 01, 03: facility list |
| `Data/processed/hts_merged.feather` | 02, 05: made by script 01 |
| `Data/raw/Lab_Inconclusive_dataset.dta` | 05: national reference laboratory results for inconclusive samples |

Scripts 02 and 01 save the datasets they make in `Data/processed/`.

## How to run

1. Install R (tested with R 4.6.1). Install the packages loaded at the top of each script, and INLA, which is not on CRAN:
   ```r
   install.packages("INLA", repos = c(INLA = "https://inla.r-inla-download.org/R/stable", getOption("repos")), dep = TRUE)
   ```
   Script 02 uses `pacman`, which installs any missing packages itself.
2. Put the data in `Data/` as above.
3. Open `ThreeTest_Malawi_analysis.Rproj` in RStudio, then open `run_all.R` and click **Source**. Or run each script in order.

Notes:
- **Short path:** put the folder somewhere with a short path, such as the Desktop. On Windows, long folder paths (over 260 characters) can make RStudio fail.
- **pandoc:** script 02 saves tables as Word documents, which needs pandoc. Pandoc comes with RStudio. Outside RStudio, install pandoc or set the `RSTUDIO_PANDOC` environment variable to RStudio's pandoc folder.
- **Run time:** scripts 02–08 take about 35 minutes. Script 02, which reads the 1·2 GB merged dataset, takes about 13 minutes.

## Test of the shared scripts

The shared scripts were run from a fresh copy of this folder, starting from the merged dataset (script 02 onwards). The analytic dataset made by script 02 was identical to the one used for the paper: 9,862,908 encounters, with all 87 variables the same. The results matched the paper, including:
- the encounter counts and PPV (table 1);
- the adjustment factor (0·825);
- the odds ratios (table 2);
- the costs and cost offset (table 3);
- the scenario and probabilistic sensitivity analyses;
- the values plotted in figure S8;
- implementation fidelity (99·98%), the missing-value counts (table S3) and figure S5, after these checks were merged into scripts 03, 05 and 06.

The scripts were run again on 7 December 2026 after merging and renumbering. All outputs were the same as before the merge.

Script 01 was not re-run. It needs the original register extract.

## Data ownership and permissions

The encounter-level data belong to the Malawi Ministry of Health (Department of HIV, STIs and Viral Hepatitis) and were analysed with the approval of the National Health Sciences Research Committee (protocol 23/12/4275). Requests for the data should be made to the corresponding author and the Ministry of Health.
