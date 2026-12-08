# ==================================================================================================
# Comparative performance, implementation fidelity, and costs of the WHO three-test HIV testing
# strategy in Malawi: a national retrospective programme evaluation
#
# Script:   02_analytic_dataset.R
# Purpose:  Assigns algorithm pathways, compliance and interpretation; applies inclusion and
#           exclusion; saves the analytic datasets; tables of irregular records
# In paper: Appendix figure S1; appendix tables S1 and S2
# Input:    Data/processed/hts_merged.feather (made by script 01)
# Output:   Data/processed/hts_analysis_all_tested.rds, hts_analysis_correct_algorithm.rds,
#           hts_final_analytic.rds; tables in output/02_analytic_dataset/
# Author:   Tiwonge Chimpandule
# Updated:  7 December 2026 (revised manuscript)
# R:        4.6.1
# ==================================================================================================
here::i_am("scripts/02_analytic_dataset.R")
OUT <- here::here("output", "02_analytic_dataset"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# Retrospective Analysis: Three-Test Algorithm Compliance
# Malawi HIV Program | Tiwonge Chimpandule
#
# OUTPUTS:
#   - hts_analysis_all_tested.rds
#   - hts_analysis_correct_algorithm.rds
#   - hts_final_analytic.rds              (FINAL ANALYTIC DATASET)
#   - Table A: Inclusion/Exclusion Summary (Top Table)
#   - Table B: Detailed Misinterpretations (Compliant but wrong)  
#   - Table B3: Initial positives (Pathway 3) split by Fac vs Com
#   - Table C: Detailed Incorrect Algorithm (Non-compliant patterns × result given) 
#   - Combined Word report (A + B + B3 + C)
#   - Excel workbook with raw tables
# ============================================================

# ---------------------------
# 0. Packages
# ---------------------------
if (!require(pacman)) install.packages("pacman")

pacman::p_load(
  tidyverse, arrow, janitor, stringr, lubridate,
  gt, scales, writexl, officer, gto
)

# ---------------------------
# 1. Read Data (ROBUST)
# ---------------------------
file_path <- here::here("Data", "processed", "hts_merged.feather")

# NOTE: If you still get memory errors here, use Arrow lazy loading.
hts_analysis <- read_feather(file_path) %>%
  clean_names() %>%
  filter(testedhiv == "Yes")

# ---------------------------
# 2. Helper functions
# ---------------------------
is_blank <- function(x) is.na(x) | trimws(as.character(x)) == ""

standardize_test <- function(x) {
  x <- str_to_upper(str_trim(as.character(x)))
  case_when(
    is_blank(x) ~ NA_character_,
    x %in% c("NEG", "N") ~ "Neg",
    x %in% c("POS", "P") ~ "Pos",
    x %in% c("ND", "NOT DONE", "NOTDONE") ~ "ND",
    TRUE ~ str_to_title(x)
  )
}

# Replace NA/blank with dash FOR REPORTING TABLES ONLY
dashify <- function(df) {
  df %>%
    mutate(across(where(is.character), ~if_else(is_blank(.x), "–", .x)))
}

# ---------------------------
# 3. Standardize test step values (Test 1/2/3/Repeat) + accloc
# ---------------------------
hts_analysis <- hts_analysis %>%
  mutate(
    htitestone = standardize_test(htitestone),
    htctesttwo = standardize_test(htctesttwo),
    htctestthree = standardize_test(htctestthree),
    htctestonerepeat = standardize_test(htctestonerepeat),
    
    # Use exact names for splitting initial positives (Fac/Com), keep Missing if blank
    accloc = if_else(is_blank(accloc), "Missing", as.character(accloc))
  )

# ---------------------------
# 4. Standardize final HIV result (result given to client)
# ---------------------------
hts_analysis <- hts_analysis %>%
  mutate(
    hivresult_std = str_to_lower(str_trim(hivresult)),
    hivresult_std = case_when(
      hivresult_std %in% c("neg", "negative") ~ "Neg",
      hivresult_std %in% c("pos new", "posnew", "positive new") ~ "Pos New",
      hivresult_std %in% c("pos retest", "posretest", "positive retest") ~ "Pos Retest",
      hivresult_std %in% c("pos initial", "posinitial", "positive initial") ~ "Pos Initial",
      hivresult_std %in% c("inconcl new", "inconcl retest", "inconclusive new", "inconclusive retest",
                           "inc new", "inc retest") ~ "Inconclusive",
      hivresult_std %in% c("exp infant", "exposed infant", "infant exposed") ~ "Exp Infant",
      hivresult_std %in% c("not concluded", "notconcluded") ~ "Not Concluded",
      TRUE ~ str_to_title(str_trim(hivresult))
    )
  )

# ---------------------------
# 5. Define Malawi 3-Test Algorithm Pathways STRICTLY BY PATTERN
# ---------------------------
hts_analysis <- hts_analysis %>%
  mutate(
    pathway = case_when(
      htitestone == "Neg" &
        is_blank(htctesttwo) & is_blank(htctestthree) & is_blank(htctestonerepeat) ~ "1",
      
      htitestone == "Pos" & htctesttwo == "Pos" & htctestthree == "Pos" &
        is_blank(htctestonerepeat) ~ "2",
      
      htitestone == "Pos" & is_blank(htctesttwo) & is_blank(htctestthree) &
        is_blank(htctestonerepeat) ~ "3",
      
      htitestone == "Pos" & htctesttwo == "Neg" & is_blank(htctestthree) &
        htctestonerepeat == "Pos" ~ "4",
      
      htitestone == "Pos" & htctesttwo == "Neg" & is_blank(htctestthree) &
        htctestonerepeat == "Neg" ~ "5",
      
      htitestone == "Pos" & htctesttwo == "Pos" & htctestthree == "Neg" &
        is_blank(htctestonerepeat) ~ "6",
      
      TRUE ~ "Other"
    ),
    
    pathway_compliance = if_else(pathway %in% c("1", "2", "3", "4", "5", "6"),
                                 "Compliant",
                                 "Non-compliant")
  )

# ---------------------------
# 6. Interpretation correctness based on allowed final results per pathway
#  
# ---------------------------
hts_analysis <- hts_analysis %>%
  mutate(
    allowed_final_result = case_when(
      pathway == "1" ~ "Neg",
      pathway == "2" ~ "Pos New|Pos Retest|Exp Infant",
      pathway == "3" ~ "Pos Initial|Not Concluded",
      pathway == "4" ~ "Inconclusive",
      pathway == "5" ~ "Neg",
      pathway == "6" ~ "Inconclusive",
      TRUE ~ NA_character_
    ),
    
    interpretation_correctness = case_when(
      pathway_compliance == "Non-compliant" ~ NA_character_,
      is_blank(hivresult_std) ~ "Incorrect",
      str_detect(hivresult_std, regex(allowed_final_result)) ~ "Correct",
      TRUE ~ "Incorrect"
    )
  )

# ============================================================
# 7. FINAL ANALYTIC DATASET (INCLUSION CRITERIA)
#   - compliant algorithm
#   - correct interpretation
#   - exclude initial positives (pathway 3)
# ============================================================
hts_final_analytic <- hts_analysis %>%
  filter(
    pathway_compliance == "Compliant",
    interpretation_correctness == "Correct",
    pathway != "3"
  )

# ============================================================
# 8. SAVE DATASETS
# ============================================================
out_dir <- here::here("Data", "processed")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

saveRDS(hts_analysis, file.path(out_dir, "hts_analysis_all_tested.rds"))
saveRDS(hts_analysis %>% filter(pathway_compliance == "Compliant"),
        file.path(out_dir, "hts_analysis_correct_algorithm.rds"))
saveRDS(hts_final_analytic,
        file.path(out_dir, "hts_final_analytic.rds"))

message("✅ Saved datasets:")
message(" - hts_analysis_all_tested.rds")
message(" - hts_analysis_correct_algorithm.rds")
message(" - hts_final_analytic.rds  (FINAL analytic dataset)")

# ============================================================
# 9. SUMMARY COUNTS
# ============================================================
total_all <- nrow(hts_analysis)
total_included <- nrow(hts_final_analytic)

excluded_incorrect_algo <- hts_analysis %>% filter(pathway_compliance == "Non-compliant") %>% nrow()
excluded_incorrect_interp <- hts_analysis %>% filter(pathway_compliance == "Compliant",
                                                     interpretation_correctness == "Incorrect") %>% nrow()
excluded_initial_pos <- hts_analysis %>% filter(pathway == "3") %>% nrow()

total_excluded <- excluded_incorrect_algo + excluded_incorrect_interp + excluded_initial_pos

message("\n================ SUMMARY =================")
message("Total tested: ", scales::comma(total_all))
message("Included (final analytic): ", scales::comma(total_included),
        " (", round(total_included/total_all*100, 2), "%)")
message("Excluded total: ", scales::comma(total_excluded),
        " (", round(total_excluded/total_all*100, 2), "%)")
message("  - Excluded (initial positives, pathway 3): ", scales::comma(excluded_initial_pos))
message("  - Excluded (incorrect algorithm): ", scales::comma(excluded_incorrect_algo))
message("  - Excluded (incorrect interpretation): ", scales::comma(excluded_incorrect_interp))
message("=========================================\n")

# ============================================================
# TABLE A (TOP TABLE): Inclusion/Exclusion Summary
#   UPDATED: split initial positives (pathway 3) by accloc (Fac vs Com)
# ============================================================

# INCLUDED (final analytic inclusion rules)
included_A <- hts_analysis %>%
  filter(pathway_compliance == "Compliant",
         interpretation_correctness == "Correct",
         pathway != "3") %>%
  group_by(htitestone, htctesttwo, htctestthree, htctestonerepeat) %>%
  summarise(client_records = n(), .groups = "drop") %>%
  mutate(
    percent = round(client_records / total_all * 100, 2),
    group = "Included: Correct algorithm + correct interpretation (excluding pathway 3)"
  ) %>%
  arrange(desc(client_records))

subtotal_included_A <- included_A %>%
  summarise(client_records = sum(client_records),
            percent = sum(percent)) %>%
  mutate(htitestone = "Subtotal", htctesttwo = "–", htctestthree = "–", htctestonerepeat = "–",
         hivresult_std = "–",
         group = "Included: Correct algorithm + correct interpretation (excluding pathway 3)")

# EXCLUDED: Initial positives (Pathway 3) split by Fac vs Com (exact names)
excluded_initial_pos_by_accloc <- hts_analysis %>%
  filter(pathway == "3") %>%
  count(accloc, name = "client_records") %>%
  mutate(
    percent = round(client_records / total_all * 100, 2),
    group = paste0("Excluded: Initial positives (Pathway 3) - ", accloc),
    htitestone = "Pos", htctesttwo = "–", htctestthree = "–", htctestonerepeat = "–",
    hivresult_std = "–"
  ) %>%
  select(group, htitestone, htctesttwo, htctestthree, htctestonerepeat,
         hivresult_std, client_records, percent)

subtotal_excluded_initial_pos <- excluded_initial_pos_by_accloc %>%
  summarise(
    client_records = sum(client_records),
    percent = sum(percent)
  ) %>%
  mutate(
    group = "Excluded: Initial positives (Pathway 3) - Subtotal",
    htitestone = "Subtotal", htctesttwo = "–", htctestthree = "–", htctestonerepeat = "–",
    hivresult_std = "–"
  ) %>%
  select(group, htitestone, htctesttwo, htctestthree, htctestonerepeat,
         hivresult_std, client_records, percent)

# EXCLUDED: Incorrect algorithm (non-compliant) - minimal summary lines for Table A
excluded_algo_raw <- hts_analysis %>%
  filter(pathway_compliance == "Non-compliant") %>%
  group_by(htitestone, htctesttwo, htctestthree, htctestonerepeat) %>%
  summarise(client_records = n(), .groups = "drop") %>%
  mutate(
    percent = round(client_records / total_all * 100, 2),
    group = "Excluded: Incorrect algorithm (non-compliant)"
  ) %>%
  arrange(desc(client_records))

# Keep Table A compact: Top 3 + Other (still OK for Table A)
top3_excluded_algo <- excluded_algo_raw %>% slice(1:3)

other_excluded_algo <- excluded_algo_raw %>%
  slice(-(1:3)) %>%
  summarise(client_records = sum(client_records),
            percent = sum(percent)) %>%
  mutate(
    htitestone = "Other (Remaining Incorrect Algorithm)",
    htctesttwo = "–", htctestthree = "–", htctestonerepeat = "–",
    hivresult_std = "–",
    group = "Excluded: Incorrect algorithm (non-compliant)"
  )

excluded_algo <- bind_rows(top3_excluded_algo, other_excluded_algo)

subtotal_excluded_algo <- excluded_algo %>%
  summarise(client_records = sum(client_records),
            percent = sum(percent)) %>%
  mutate(htitestone = "Subtotal", htctesttwo = "–", htctestthree = "–", htctestonerepeat = "–",
         hivresult_std = "–",
         group = "Excluded: Incorrect algorithm (non-compliant)")

# EXCLUDED: Incorrect interpretation (compliant but misinterpreted) - minimal summary lines for Table A
excluded_interp_raw <- hts_analysis %>%
  filter(pathway_compliance == "Compliant",
         interpretation_correctness == "Incorrect") %>%
  group_by(htitestone, htctesttwo, htctestthree, htctestonerepeat, hivresult_std) %>%
  summarise(client_records = n(), .groups = "drop") %>%
  mutate(
    percent = round(client_records / total_all * 100, 2),
    group = "Excluded: Incorrect interpretation (compliant but misinterpreted)"
  ) %>%
  arrange(desc(client_records))

top3_excluded_interp <- excluded_interp_raw %>% slice(1:3)

other_excluded_interp <- excluded_interp_raw %>%
  slice(-(1:3)) %>%
  summarise(client_records = sum(client_records),
            percent = sum(percent)) %>%
  mutate(
    htitestone = "Other (Remaining Incorrect Interpretation)",
    htctesttwo = "–", htctestthree = "–", htctestonerepeat = "–",
    hivresult_std = "–",
    group = "Excluded: Incorrect interpretation (compliant but misinterpreted)"
  )

excluded_interp <- bind_rows(top3_excluded_interp, other_excluded_interp)

subtotal_excluded_interp <- excluded_interp %>%
  summarise(client_records = sum(client_records),
            percent = sum(percent)) %>%
  mutate(
    htitestone = "Subtotal", htctesttwo = "–", htctestthree = "–", htctestonerepeat = "–",
    hivresult_std = "–",
    group = "Excluded: Incorrect interpretation (compliant but misinterpreted)"
  )

# Combine final Table A
tab_A <- bind_rows(
  included_A, subtotal_included_A,
  excluded_initial_pos_by_accloc, subtotal_excluded_initial_pos,  # ✅ split only for pathway 3
  excluded_algo, subtotal_excluded_algo,
  excluded_interp, subtotal_excluded_interp
) %>%
  dashify()

# Overall total row
tab_A <- bind_rows(
  tab_A,
  tibble(
    htitestone = "–", htctesttwo = "–", htctestthree = "–", htctestonerepeat = "–",
    hivresult_std = "–",
    client_records = total_all, percent = 100,
    group = "Overall Total"
  )
) %>% dashify()

gt_A <- tab_A %>%
  gt(groupname_col = "group") %>%
  cols_label(
    htitestone = "Test 1",
    htctesttwo = "Test 2",
    htctestthree = "Test 3",
    htctestonerepeat = "Test 1 Repeat",
    hivresult_std = "Result given (only for misinterpretation)",
    client_records = "Client Records",
    percent = "%"
  ) %>%
  fmt_number(columns = client_records, decimals = 0, use_seps = TRUE) %>%
  fmt_number(columns = percent, decimals = 2) %>%
  tab_header(
    title = "Analytic cohort inclusion and exclusion summary",
    subtitle = "Included excludes pathway 3; initial positives (pathway 3) split by accloc (Fac vs Com)"
  ) %>%
  tab_style(style = cell_text(weight = "bold"), locations = cells_row_groups()) %>%
  tab_options(row_group.as_column = FALSE, table.width = pct(100))

gt_A

# ============================================================
# TABLE B (DETAILED): Misinterpretations (Compliant but wrong)
#   EXPANDED: ALL patterns (no Top3/Other)
# ============================================================

tab_B <- hts_analysis %>%
  filter(pathway_compliance == "Compliant",
         interpretation_correctness == "Incorrect") %>%
  group_by(pathway, htitestone, htctesttwo, htctestthree, htctestonerepeat,
           hivresult_std, allowed_final_result) %>%
  summarise(client_records = n(), .groups = "drop") %>%
  mutate(
    percent = round(client_records / total_all * 100, 4),
    group = "Excluded: Incorrect interpretation (Compliant pathways)"
  ) %>%
  arrange(desc(client_records)) %>%
  dashify()

gt_B <- tab_B %>%
  gt(groupname_col = "group") %>%
  cols_label(
    pathway = "Pathway",
    htitestone = "Test 1",
    htctesttwo = "Test 2",
    htctestthree = "Test 3",
    htctestonerepeat = "Test 1 Repeat",
    hivresult_std = "Result Given",
    allowed_final_result = "Allowed Results",
    client_records = "Client Records",
    percent = "% of all tested"
  ) %>%
  fmt_number(columns = client_records, decimals = 0, use_seps = TRUE) %>%
  fmt_number(columns = percent, decimals = 4) %>%
  tab_header(
    title = "Detailed exclusions due to incorrect interpretation",
    subtitle = "All compliant algorithm patterns with incorrect final results (no aggregation)"
  ) %>%
  tab_style(style = cell_text(weight = "bold"), locations = cells_row_groups()) %>%
  tab_options(row_group.as_column = FALSE, table.width = pct(100))

gt_B

# ============================================================
# TABLE B (DETAILED): Misinterpretations (Compliant but wrong)
#   FULL: no Top3 / no Other aggregation
# ============================================================

tab_B <- hts_analysis %>%
  filter(pathway_compliance == "Compliant",
         interpretation_correctness == "Incorrect") %>%
  group_by(pathway, htitestone, htctesttwo, htctestthree, htctestonerepeat,
           hivresult_std, allowed_final_result) %>%
  summarise(client_records = n(), .groups = "drop") %>%
  mutate(
    percent = round(client_records / total_all * 100, 4),
    group = "Excluded: Incorrect interpretation (Compliant pathways)"
  ) %>%
  arrange(desc(client_records)) %>%
  dashify()

gt_B <- tab_B %>%
  gt(groupname_col = "group") %>%
  cols_label(
    pathway = "Pathway",
    htitestone = "Test 1",
    htctesttwo = "Test 2",
    htctestthree = "Test 3",
    htctestonerepeat = "Test 1 Repeat",
    hivresult_std = "Result Given",
    allowed_final_result = "Allowed Results",
    client_records = "Client Records",
    percent = "% of all tested"
  ) %>%
  fmt_number(columns = client_records, decimals = 0, use_seps = TRUE) %>%
  fmt_number(columns = percent, decimals = 4) %>%
  tab_header(
    title = "Detailed exclusions due to incorrect interpretation",
    subtitle = "All compliant algorithm patterns with incorrect final results (no aggregation)"
  ) %>%
  tab_options(row_group.as_column = FALSE, table.width = pct(100))


# ============================================================
# TABLE C (DETAILED): Incorrect algorithm patterns × final result given
#   FULL: no Top10 / no Other aggregation
# ============================================================

incorrect_algo <- hts_analysis %>%
  filter(pathway_compliance == "Non-compliant") %>%
  mutate(
    incorrect_pattern = paste0(
      "T1=", if_else(is_blank(htitestone), "–", htitestone),
      " | T2=", if_else(is_blank(htctesttwo), "–", htctesttwo),
      " | T3=", if_else(is_blank(htctestthree), "–", htctestthree),
      " | T1R=", if_else(is_blank(htctestonerepeat), "–", htctestonerepeat)
    ),
    final_result_given = if_else(is_blank(hivresult_std), "–", hivresult_std)
  )

total_incorrect_algo <- nrow(incorrect_algo)

tab_C <- incorrect_algo %>%
  count(incorrect_pattern, final_result_given, name = "client_records") %>%
  group_by(incorrect_pattern) %>%
  mutate(
    percent_within_pattern = round(client_records / sum(client_records) * 100, 4)
  ) %>%
  ungroup() %>%
  mutate(
    percent_of_all_tested = round(client_records / total_all * 100, 4)
  ) %>%
  arrange(desc(client_records)) %>%
  dashify()

gt_C <- tab_C %>%
  gt(groupname_col = "incorrect_pattern") %>%
  cols_label(
    incorrect_pattern = "Incorrect algorithm pattern (ALL patterns)",
    final_result_given = "Final result given",
    client_records = "Client Records",
    percent_of_all_tested = "% of all tested",
    percent_within_pattern = "% within pattern"
  ) %>%
  fmt_number(columns = client_records, decimals = 0, use_seps = TRUE) %>%
  fmt_number(columns = c(percent_of_all_tested, percent_within_pattern), decimals = 4) %>%
  tab_header(
    title = "Detailed exclusions due to incorrect algorithm (non-compliant pathways)",
    subtitle = "All non-compliant patterns and final result given (no aggregation)"
  ) %>%
  tab_source_note(
    md(paste0("Total non-compliant pathway records (n = ", scales::comma(total_incorrect_algo), ")."))
  ) %>%
  tab_options(row_group.as_column = FALSE, table.width = pct(100))


# ============================================================
# 12. EXPORT TABLES (Standalone + Combined Word report + Excel)
# ============================================================

gtsave(gt_A, file.path(OUT, "Table_A_Inclusion_Exclusion_Summary.docx"))
gtsave(gt_B, file.path(OUT, "Table_B_Detailed_Misinterpretations_ALL.docx"))
gtsave(gt_C, file.path(OUT, "Table_C_Detailed_IncorrectAlgorithm_FinalResultGiven_ALL.docx"))

doc <- read_docx()
doc <- body_add_par(doc, "Three-Test Algorithm Analytic Cohort Tables", style = "heading 1")

doc <- body_add_par(doc, "Table A. Analytic cohort inclusion/exclusion summary", style = "heading 2")
doc <- body_add_gt(doc, value = gt_A)

doc <- body_add_par(doc, "Table B. Detailed exclusions due to incorrect interpretation (ALL patterns)", style = "heading 2")
doc <- body_add_gt(doc, value = gt_B)


doc <- body_add_par(doc, "Table C. Detailed exclusions due to incorrect algorithm (ALL patterns)", style = "heading 2")
doc <- body_add_gt(doc, value = gt_C)

print(doc, target = file.path(OUT, "HTS_AnalyticCohort_Inclusion_Exclusion_Report.docx"))

write_xlsx(
  list(
    Table_A_Inclusion_Exclusion = tab_A,
    Table_B_Misinterpretations_ALL = tab_B,
    Table_C_IncorrectAlgorithm_FinalResults_ALL = tab_C
  ),
  file.path(OUT, "HTS_Inclusion_Exclusion_Tables.xlsx")
)

message("✅ Tables exported successfully (Word + Excel).")

# ============================================================
# 13. MEMORY CLEANUP
# ============================================================


message("✅ Script complete. Final analytic dataset saved as: hts_final_analytic.rds")
