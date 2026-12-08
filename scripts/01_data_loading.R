# ==================================================================================================
# Comparative performance, implementation fidelity, and costs of the WHO three-test HIV testing
# strategy in Malawi: a national retrospective programme evaluation
#
# Script:   01_data_loading.R
# Purpose:  Reads the HTS register extract, codes the variables and links facilities
# In paper: Methods (data source)
# Input:    Data/raw/HTS.csv; Data/processed/dhamis_facility.feather (restricted)
# Output:   Data/processed/hts_merged.feather
# Author:   Tiwonge Chimpandule
# Updated:  7 December 2026 (revised manuscript)
# R:        4.6.1
# ==================================================================================================
here::i_am("scripts/01_data_loading.R")
OUT <- here::here("output", "01_data_loading"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# ==================================================================
# 📌 R Script: HTS Data Processing & Transformation
# Description: Loads, processes, and transforms HIV testing data
# ==================================================================

# ----------------------------
# 1️⃣ SETUP: Working Directory & Load Libraries
# ----------------------------

# Set working directory (adjust as needed)
# setwd() removed: file locations use here()

# Install & Load Required Packages (avoid duplicates)
if (!require(pacman)) install.packages("pacman")
pacman::p_load(
  tidyverse,     # Data manipulation and visualization
  here,          # Construct file paths
  patchwork,     # Combine ggplot2 plots
  janitor,       # Data cleaning functions
  esquisse,      # Interactive ggplot2 visualization
  flextable,     # Create tables
  readxl,        # Read Excel files
  tibble,        # Enhanced data frames
  kableExtra,    # Beautify tables
  knitr,         # Dynamic report generation
  DT,           # Interactive tables
  dplyr,         # Data manipulation
  forcats,       # Factor handling
  lubridate,     # Date/time manipulation
  stringr,       # String manipulation
  arrow,         # Read/write Feather files
  survival,      # Survival analysis functions
  ggplot2,       # Plotting
  tidyr,         # Data tidying
  readr,         # Reading rectangular data
  haven,         # Importing Stata files
  summarytools,  # Data summaries
  gtsummary      # Summary tables
)

# Increase memory limit (only applies on Windows)
memory.limit(size = 16000)  # Set to 16GB

# ----------------------------
# 2️⃣ LOAD DATA FROM Feather Files (Previously converted from Stata)
# ----------------------------

# Define Processed Feather File Paths (assuming conversion has been done)
dhamis_facility_feather_path <- here("Data", "processed", "dhamis_facility.feather")

HTS                                      <- read.csv(here("Data", "raw", "HTS.csv"))
names(HTS) <- tolower(names(HTS))

# Load Feather Files using the arrow package
hts_appended <- HTS  
dhamis_facility <- read_feather(dhamis_facility_feather_path)

# ----------------------------
# 3️⃣ DATA MANAGEMENT & MERGING
# ----------------------------

# Select relevant columns from the appended data, create a numeric merge key,
# merge with facility data, and filter out unsuccessful merges.
hts_merged <- hts_appended %>%
  select(htilinkid, htclinkid, htifacilityname, htidhamisid, htcdhamisid, 
         htivisitdate, htiaccesspointcode, htcaccesspointcode, htisex, htcsex, 
         htiagedays, htcagedays, htilasthivtest, htitimesincelasthivtestdays, 
         hticlientriskcategory, htitestone, htctesttwo, htctestthree, 
         htctestonerepeat, htcresultgiven, htihepatitisb, htisyphilis, 
         htipartnerpresent, htipartnerhivstatus, hticondomsmale, 
         hticondomsfemale, htievertakenarv, htitimesincelasttakenarvdays,htcrtriresult,htcproviderid,htiproviderid ) %>%
  mutate(dhamisfacid = as.numeric(htidhamisid)) %>%  # Create merge key
  left_join(dhamis_facility, by = "dhamisfacid") %>%   # Merge facility data
  filter(!is.na(dhamisfacid))                          # Remove unsuccessful merges

# ----------------------------
# 4️⃣ DATE MANAGEMENT
# ----------------------------

# Convert visit dates from character to Date format.
# First attempt using ymd; if NA, try dmy.
hts_merged <- hts_merged %>%
  mutate(
    # Parse htivisitdate using both "ymd" and "dmy" orders. This will try ymd first, then dmy.
    visitdate = parse_date_time(htivisitdate, orders = c("ymd", "dmy")),
    # Create additional date variables:
    visitmonth = floor_date(visitdate, "month"),
    visitquart = paste(year(visitdate), "Q", quarter(visitdate), sep = ""),
    visityear = year(visitdate)
  )


# ----------------------------
# 5️⃣ CATEGORIZE TESTING MODALITIES (ACCESS POINTS)
# ----------------------------


hts_merged <- hts_merged %>%
  # Create numeric version of access point from primary code; if missing, use secondary code
  mutate(
    accpoint_num = as.numeric(as.character(htiaccesspointcode)),
    accpoint_num = if_else(is.na(accpoint_num),
                           as.numeric(as.character(htcaccesspointcode)),
                           accpoint_num)
  ) %>%
  # Map numeric codes to labels (using your label definitions)
  mutate(
    accpoint = case_when(
      accpoint_num == 1  ~ "Fac VCT",
      accpoint_num == 2  ~ "Fac ANC 1st",
      accpoint_num == 3  ~ "Fac inpatient",
      accpoint_num == 4  ~ "Fac STI",
      accpoint_num == 5  ~ "Fac PMTCT FUP",
      accpoint_num == 6  ~ "Fac index",
      accpoint_num == 7  ~ "Fac paeds",
      accpoint_num == 8  ~ "Fac VMMC",
      accpoint_num == 9  ~ "Fac malnutr",
      accpoint_num == 10 ~ "Fac TB",
      accpoint_num == 11 ~ "Fac OPD",
      accpoint_num == 12 ~ "Fac oth PITC",
      accpoint_num == 13 ~ "Com VMMC",
      accpoint_num == 14 ~ "Com index",
      accpoint_num == 15 ~ "Com mobile",
      accpoint_num == 16 ~ "Com VCT",
      accpoint_num == 17 ~ "Com Oth",
      accpoint_num == 18 ~ "Fac SNS",
      accpoint_num == 19 ~ "Com SNS",
      TRUE ~ NA_character_
    ),
    # Create testing location flag: set to 1 ("Com") if accpoint_num is in {13,14,15,16,19}; otherwise 0 ("Fac")
    accloc = if_else(!is.na(accpoint_num) & accpoint_num %in% c(13, 14, 15, 16, 19),
                     1, 0),
    accloc = if_else(is.na(accpoint_num), NA_real_, accloc),
    accloc = factor(accloc, levels = c(0, 1), labels = c("Fac", "Com"))
  ) %>%
  # Recode access point into testing modality (Goals model)
  # Note: We use the original numeric code (accpoint_num) for recoding.
  mutate(
    accmode_num = case_when(
      accpoint_num %in% c(2, 3, 4, 5, 7, 8, 9, 10, 11, 12) ~ 1,  # PITC
      accpoint_num == 1 ~ 2,                                           # VCT
      accpoint_num %in% c(15, 17) ~ 3,                                 # mobile
      accpoint_num %in% c(13, 16) ~ 4,                                 # outreach
      accpoint_num %in% c(18, 19) ~ 5,                                 # SNS
      accpoint_num == 14 ~ 6,                                          # active index
      accpoint_num == 6 ~ 7,                                           # passive index
      TRUE ~ NA_real_
    ),
    accmode = factor(accmode_num, 
                     levels = c(1,2,3,4,5,6,7),
                     labels = c("PITC", "VCT", "mobile", "outreach", "SNS", "active index", "passive index"))
  ) %>%
  select(-accpoint_num, -accmode_num)  # remove temporary numeric columns
# ----------------------------
# 6️⃣ AGE & SEX VARIABLES
# ----------------------------
hts_merged <- hts_merged %>%
  mutate(
    # Age in years from days (primary and confirmation)
    ageyrs = as.integer(as.numeric(htiagedays) / 365),
    conf_ageyrs = as.integer(as.numeric(htcagedays) / 365),
    ageyrs = if_else(is.na(ageyrs), conf_ageyrs, ageyrs),
    
    # Create age groups
    visitage5_cat = cut(ageyrs, breaks = seq(0, 100, 5), right = FALSE, include.lowest = TRUE),
    visitage_15 = cut(ageyrs, breaks = seq(0, 100, 15), right = FALSE, include.lowest = TRUE),
    visitage_5 = cut(
      ageyrs,
      breaks = c(0, 5, 10, 15, 25, 50, Inf),
      labels = c("0-4", "5-9", "10-14", "15-24", "25-49", "50+"),
      right = FALSE,
      include.lowest = TRUE
    )
  )


hts_merged <- hts_merged %>%
  mutate(
    # Encode primary sex variable (htisex)
    sex_disag = case_when(
      str_detect(htisex, "^F") ~ 1,  # Female categories start with "F"
      str_detect(htisex, "^M") ~ 0,  # Male categories start with "M"
      TRUE ~ NA_real_                 # Missing values remain missing
    ),
    
    # Encode backup sex variable (htcsex)
    conf_sex_disag = case_when(
      str_detect(htcsex, "^F") ~ 1,
      str_detect(htcsex, "^M") ~ 0,
      TRUE ~ NA_real_
    ),
    
    # Replace sex_disag with conf_sex_disag if sex_disag is missing
    sex_disag = if_else(is.na(sex_disag), conf_sex_disag, sex_disag),
    
    # Convert sex_disag into a labeled factor (0 = "M", 1 = "F")
    sex = factor(sex_disag, levels = c(0, 1), labels = c("M", "F"))
  )


# ----------------------------
# 7️⃣ HIV TEST RESULTS
# ----------------------------

hts_merged <- hts_merged %>%
  mutate(
    # Encode last HIV test status as factor (using htilasthivtest)
    lasthivtest = factor(htilasthivtest),
    # Calculate months since last HIV test (using an average month length of 30.4 days)
    lasthivtestmonths = as.integer(as.numeric(htitimesincelasthivtestdays) / 30.4),
    # Categorize months using specified breakpoints
    lasthivtestmcat = cut(lasthivtestmonths, 
                          breaks = c(0, 3, 6, 12, 24, 36, 48, 60, 1000),
                          right = TRUE, include.lowest = TRUE),
    # Convert raw days
    lasthivtestdays = as.numeric(htitimesincelasthivtestdays),
    # Categorize days into intervals; here we assign custom labels similar to Stata’s intervalcat
    lasthivtesttimecat = cut(lasthivtestdays,
                             breaks = c(0, 1, 7, 14, 21, 30, 61, 91, 183, 365, 730, 1095, 1460, 1825, 50000),
                             right = TRUE, include.lowest = TRUE,
                             labels = c("same day", "(1-6] days", "(1-2] weeks", "(2-3] weeks", 
                                        "(3-4] weeks", "(1-2] months", "(2-3] months", "(3-6] months", 
                                        "(6-12] months", "(1-2] years", "(2-3] years", "(3-4] years", 
                                        "(4-5] years", "5+ years")),
    # Compute years since last HIV test and set to missing if greater than 25
    lasthivtestyears = as.integer(lasthivtestdays / 365),
    lasthivtestyears = if_else(lasthivtestyears > 25, NA_integer_, lasthivtestyears)
  )


# ----------------------------
# 9️⃣ OTHER VARIABLES & FINAL DATA TRANSFORMATIONS
# ----------------------------

hts_merged <- hts_merged %>%
  mutate(
    HIVRisk = factor(hticlientriskcategory),
    
    # HIV test 1: 0 for "Neg", 1 for "Pos"
    hivtest1 = case_when(
      htitestone == "Neg" ~ 0,
      htitestone == "Pos" ~ 1,
      TRUE ~ NA_real_
    ),
    hivtest1 = factor(hivtest1, levels = c(0, 1), labels = c("neg", "pos")),
    
    # HIV test 2:
    hivtest2 = case_when(
      htctesttwo == "Neg" ~ 0,
      htctesttwo == "Pos" ~ 1,
      TRUE ~ NA_real_
    ),
    hivtest2 = factor(hivtest2, levels = c(0, 1), labels = c("neg", "pos")),
    
    # HIV test 3:
    hivtest3 = case_when(
      htctestthree == "Neg" ~ 0,
      htctestthree == "Pos" ~ 1,
      TRUE ~ NA_real_
    ),
    hivtest3 = factor(hivtest3, levels = c(0, 1), labels = c("neg", "pos")),
    
    # HIV test 1 repeat:
    hivtest1rep = case_when(
      htctestonerepeat == "Neg" ~ 0,
      htctestonerepeat == "Pos" ~ 1,
      TRUE ~ NA_real_
    ),
    hivtest1rep = factor(hivtest1rep, levels = c(0, 1), labels = c("neg", "pos"))
  ) %>%
  # HIV result based on htcresultgiven and test results; note that comparisons to empty strings or missing values
  mutate(
    hivresult = case_when(
      htcresultgiven == "Neg" ~ 0,
      htcresultgiven == "New Pos" ~ 1,
      htcresultgiven == "Pos Re-test" ~ 2,
      htcresultgiven == "New Inconcl." ~ 4,
      htcresultgiven == "Inconcl. Re-test" ~ 5,
      htcresultgiven == "Exp. Infant" ~ 6,
      htcresultgiven == "Testing was not completed" ~ 7,
      TRUE ~ NA_real_
    ),
    # If no new HIV result but test1 indicates negative, assume 0; if test1 indicates positive and htcresultgiven is empty, assign 3.
    hivresult = if_else(!is.na(hivtest1) & as.character(hivtest1) == "neg" & is.na(hivresult), 0, hivresult),
    hivresult = if_else(!is.na(hivtest1) & as.character(hivtest1) == "pos" & htcresultgiven == "", 3, hivresult),
    hivresult = factor(hivresult, levels = c(0,1,2,3,4,5,6,7),
                       labels = c("neg", "pos new", "pos retest", "pos initial", "inconcl new", "inconcl retest", "exp infant","not concluded"))
  ) %>%
  # HBV test:
  mutate(
    hbvtest = case_when(
      htihepatitisb == "Neg" ~ 0,
      htihepatitisb == "Pos" ~ 1,
      TRUE ~ NA_real_
    ),
    hbvtest = factor(hbvtest, levels = c(0,1), labels = c("neg", "pos"))
  ) %>%
  # Syphilis test:
  mutate(
    syphtest = case_when(
      htisyphilis == "Neg" ~ 0,
      htisyphilis == "Pos" ~ 1,
      TRUE ~ NA_real_
    ),
    syphtest = factor(syphtest, levels = c(0,1), labels = c("neg", "pos"))
  )



hts_merged <- hts_merged %>%
  mutate(
    hivnegpos = if_else(hivresult %in% c("neg", "pos new"), 
                        as.character(hivresult), 
                        NA_character_),
    hivnegpos = factor(hivnegpos, levels = c("neg", "pos new"))
  )




# --- Summary of Testing Status -----------------------------------------------
hts_merged <- hts_merged %>%
  mutate(
    testedhiv = if_else(!is.na(hivresult), "Yes", "No"),
    testedhbv = if_else(!is.na(hbvtest), "Yes", "No"),
    testedsyp = if_else(!is.na(syphtest), "Yes", "No")
  ) %>%
  arrange(testedhiv, testedsyp, testedhbv) %>%
  mutate(
    testedcomb = interaction(testedhiv, testedsyp, testedhbv, drop = TRUE)
  )

# --- Partner Status -----------------------------------------------------------
hts_merged <- hts_merged %>%
  mutate(
    partpres = case_when(
      htipartnerpresent == "No" ~ 0,
      htipartnerpresent == "Yes" ~ 1,
      TRUE ~ NA_real_
    ),
    partpres = factor(partpres, levels = c(0,1), labels = c("no", "yes")),
    parthivstat = case_when(
      htipartnerhivstatus == "No P" ~ 0,
      htipartnerhivstatus == "P-" ~ 1,
      htipartnerhivstatus == "P?" ~ 2,
      htipartnerhivstatus == "ART?" ~ 3,
      htipartnerhivstatus == "ART" ~ 4,
      htipartnerhivstatus == "no ART" ~ 5,
      TRUE ~ NA_real_
    ),
    parthivstat = factor(parthivstat, levels = 0:5,
                         labels = c("no partner", "hiv neg", "hiv unk", "hiv pos ART unk", "hiv pos on ART", "hiv pos no ART"))
  )

# --- Condoms ------------------------------------------------------------------
hts_merged <- hts_merged %>%
  mutate(
    condoms_m = hticondomsmale,
    condoms_f = hticondomsfemale
  )

# --- Last ARV Use -------------------------------------------------------------
hts_merged <- hts_merged %>%
  mutate(
    lastarv = case_when(
      htievertakenarv == "No" ~ 0,
      htievertakenarv == "PEP" ~ 1,
      htievertakenarv == "PrEP" ~ 2,
      htievertakenarv == "ART" ~ 3,
      TRUE ~ NA_real_
    ),
    lastarv = factor(lastarv, levels = c(0,1,2,3),
                     labels = c("none", "PEP", "PrEP", "ART")),
    lastarvdays = as.numeric(htitimesincelasttakenarvdays),
    lastarvtimecat = cut(lastarvdays,
                         breaks = c(0,1,7,14,21,30,61,91,183,365,730,1095,1460,1825,50000),
                         right = TRUE, include.lowest = TRUE,
                         labels = c("same day", "(1-6] days", "(1-2] weeks", "(2-3] weeks", 
                                    "(3-4] weeks", "(1-2] months", "(2-3] months", "(3-6] months", 
                                    "(6-12] months", "(1-2] years", "(2-3] years", "(3-4] years", 
                                    "(4-5] years", "5+ years"))
  )


# --- HIV Status ---------------------------------------------------------------
hts_merged <- hts_merged %>%
  mutate(
    # Create hivstatus: "neg" becomes 0, "pos new" becomes 1
    hivstatus = case_when(
      hivnegpos == "neg"    ~ 0,
      hivnegpos == "pos new" ~ 1,
      TRUE ~ NA_real_
    ),
    # If lasthivtest equals "Prof.+", set hivstatus to 2
    hivstatus = if_else(!is.na(lasthivtest) & as.character(lasthivtest) == "Prof.+", 2, hivstatus),
    # If hivstatus is missing and lastarv equals "ART", set hivstatus to 2
    hivstatus = if_else(is.na(hivstatus) & as.character(lastarv) == "ART", 2, hivstatus),
    # Convert hivstatus to a factor with labels
    hivstatus = factor(hivstatus, levels = c(0, 1, 2),
                       labels = c("neg", "pos new", "pos prev"))
  )

# --- HIV and ART Status -------------------------------------------------------
hts_merged <- hts_merged %>%
  mutate(
    # Copy hivstatus into hivartstatus
    hivartstatus = as.character(hivstatus),
    # For clients with "pos prev": if lastarv is "ART" and lastarvdays < 8, classify as "PosPrevOnART"
    hivartstatus = case_when(
      hivstatus == "neg" ~ "Neg",
      hivstatus == "pos new" ~ "PosNew",
      hivstatus == "pos prev" & as.character(lastarv) == "ART" & lastarvdays < 8 ~ "PosPrevOnART",
      hivstatus == "pos prev" ~ "PosPrevNoART",
      TRUE ~ NA_character_
    ),
    hivartstatus = factor(hivartstatus, levels = c("Neg", "PosNew", "PosPrevNoART", "PosPrevOnART"))
  )

# --- TestHistory Creation -------------------------------------------------------
hts_merged <- hts_merged %>%
  mutate(
    TestHistory = case_when(
      htilasthivtest == "Nev." ~ "Never tested",
      htilasthivtest == "Init.+" ~ "Initial Pos",
      htilasthivtest %in% c("Prof.+", "Self+") ~ "Previous Pos",
      htilasthivtest %in% c("Prof.-", "Self-") ~ "Previous Neg",
      htilasthivtest %in% c("Inc?", "Self?") ~ "Inconclusive/Invalid",
      htilasthivtest == "Einf." ~ "Exposed Infants",
      TRUE ~ NA_character_
    ),
    TestHistory = factor(TestHistory,
                         levels = c("Never tested", "Initial Pos", "Previous Pos", 
                                    "Previous Neg", "Inconclusive/Invalid", "Exposed Infants"))
  )

# --- SelfTestUse Creation -------------------------------------------------------
hts_merged <- hts_merged %>%
  mutate(
    SelfTestUse = case_when(
      htilasthivtest == "Self-" ~ "Previous Self Neg",
      htilasthivtest == "Self+" ~ "Previous Self Pos",
      htilasthivtest == "Self?" ~ "Previous Self invalid",
      TRUE ~ "No self test use"
    ),
    SelfTestUse = factor(SelfTestUse, levels = c("No self test use", 
                                                 "Previous Self Pos", 
                                                 "Previous Self Neg", 
                                                 "Previous Self invalid"))
  )

# --- Modify TestHistory Based on ART Criteria -------------------------------------------------------
hts_merged <- hts_merged %>%
  mutate(
    TestHistory = case_when(
      TestHistory == "Previous Pos" & as.character(lastarv) == "ART" & lastarvdays < 8 ~ "PosPrevOnART",
      TestHistory == "Previous Pos" & as.character(lastarv) != "ART" & lastarvdays > 8 ~ "PosPrevNoART",
      TRUE ~ as.character(TestHistory)
    ),
    TestHistory = factor(TestHistory,
                         levels = c("Never tested", "Initial Pos", "PosPrevOnART", "PosPrevNoART", 
                                    "Previous Pos", "Previous Neg", "Inconclusive/Invalid", "Exposed Infants"))
  )



# --- Survival Analysis Preparation -------------------------------------------
hts_merged <- hts_merged %>%
  mutate(
    # Create risk_years from lasthivtestyears if hivnegpos is not missing
    risk_years = if_else(!is.na(hivnegpos), as.numeric(lasthivtestyears), NA_real_),
    # For clients with lasthivtest equal to "6" (assumed last professional negative) and hivresult "pos new",
    # halve the lasthivtestyears
    risk_years = if_else(!is.na(lasthivtest) & lasthivtest == "6" & hivresult == "pos new" & !is.na(hivnegpos),
                         as.numeric(lasthivtestyears) / 2, risk_years)
  )




# Define the vector of factor variables (adjust if needed)
factor_vars <- c("accmode", "accpoint", "sex", "visitage_15","HIVRisk", 
                 "hivresult", "TestHistory", "SelfTestUse", "hivartstatus", 
                 "partpres")


library(gtsummary)


# ------------------------------------------------------------------------------
# Table 1: Summary for individuals Tested for HIV
# ------------------------------------------------------------------------------
table_hiv <- hts_merged %>%
  filter(testedhiv == "Yes") %>%  # Filter to include only those tested for HIV
  tbl_summary(
    include = c("ageyrs", factor_vars),  # Include continuous and factor variables
    type = list(ageyrs ~ "continuous"),   # Specify that ageyrs is continuous
    statistic = list(
      all_continuous() ~ "{mean} ({sd})",   # Mean (SD) for continuous variables
      all_categorical() ~ "{n} ({p}%)"        # Count and percentage for factor variables
    ),
    missing = "no"  # Do not show missing values in the summary
  )

# ------------------------------------------------------------------------------
# Table 2: Summary for individuals Tested for Syphilis
# ------------------------------------------------------------------------------
table_syp <- hts_merged %>%
  filter(testedsyp == "Yes") %>%  # Filter to include only those tested for Syphilis
  tbl_summary(
    include = c("ageyrs", factor_vars),
    type = list(ageyrs ~ "continuous"),
    statistic = list(
      all_continuous() ~ "{mean} ({sd})",
      all_categorical() ~ "{n} ({p}%)"
    ),
    missing = "no"
  )

# ------------------------------------------------------------------------------
# Table 3: Summary for individuals Tested for HBV
# ------------------------------------------------------------------------------
table_hbv <- hts_merged %>%
  filter(testedhbv == "Yes") %>%  # Filter to include only those tested for HBV
  tbl_summary(
    include = c("ageyrs", factor_vars),
    type = list(ageyrs ~ "continuous"),
    statistic = list(
      all_continuous() ~ "{mean} ({sd})",
      all_categorical() ~ "{n} ({p}%)"
    ),
    missing = "no"
  )

# Display the tables (in an interactive R session or RMarkdown)
table_hiv
table_syp
table_hbv



# ----------------------------
# 🔟 SAVE PROCESSED DATA
# ----------------------------

# Save the entire workspace (optional) for future use
#save.image("project_workspace.RData")
# Write the processed data to a Feather file for fast I/O
write_feather(hts_merged, here("Data", "processed", "hts_merged.feather"))

# Final message to confirm successful processing
print("✅ Data processing completed successfully!")





