# ==================================================================================================
# Comparative performance, implementation fidelity, and costs of the WHO three-test HIV testing
# strategy in Malawi: a national retrospective programme evaluation
#
# Script:   03_flowchart.R
# Purpose:  Counts for the flow diagram of encounters; implementation fidelity with its 95% CI;
#           number of facilities with data
# In paper: Appendix figure S1; Results (implementation fidelity; 863 of 867 facilities)
# Input:    Data/processed/hts_final_analytic.rds, hts_analysis_all_tested.rds,
#           dhamis_facility.feather (restricted; see README.md)
# Output:   output/03_flowchart/
# Author:   Tiwonge Chimpandule
# Updated:  7 December 2026 (revised manuscript)
# R:        4.6.1
# ==================================================================================================
here::i_am("scripts/03_flowchart.R")
OUT <- here::here("output", "03_flowchart"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# FLOWCHART NODE TABLE FOR FINAL ANALYTIC COHORT
# Uses pre-built hts_final_analytic.rds (authoritative cohort)
# ============================================================

library(dplyr)
library(stringr)
library(gt)
library(scales)

# ---------------------------
# Helper
# ---------------------------
is_blank <- function(x) is.na(x) | trimws(as.character(x)) == ""

# ---------------------------
# Load FINAL analytic dataset
# ---------------------------
hts_final_analytic <- readRDS(
  here::here("Data", "processed", "hts_final_analytic.rds")
)

total_final <- nrow(hts_final_analytic)

# ============================================================
# STEP 1: Test 1 outcomes (A1)
# ============================================================
step1 <- hts_final_analytic %>%
  mutate(Node = case_when(
    htitestone == "Neg" ~ "A1− (Test 1 Negative)",
    htitestone == "Pos" ~ "A1+ (Test 1 Positive)",
    TRUE ~ "Other"
  )) %>%
  count(Node, name = "Count") %>%
  mutate(
    Cohort = "Final analytic cohort",
    Step = "Step 1: Test 1 (A1)",
    `% within step` = round(100 * Count / sum(Count), 2)
  )

# ============================================================
# STEP 2: Test 2 outcomes among A1+
# ============================================================
step2 <- hts_final_analytic %>%
  filter(htitestone == "Pos") %>%
  mutate(Node = case_when(
    is_blank(htctesttwo) ~ "A1+ → A2 blank (Pathway 3)",
    htctesttwo == "Pos"  ~ "A1+ → A2+ (Test 2 Positive)",
    htctesttwo == "Neg"  ~ "A1+ → A2− (Test 2 Negative)",
    TRUE ~ "Other"
  )) %>%
  count(Node, name = "Count") %>%
  mutate(
    Cohort = "Final analytic cohort",
    Step = "Step 2: Test 2 (A2) among A1+",
    `% within step` = round(100 * Count / sum(Count), 2)
  )

# ============================================================
# STEP 3: Repeat Test 1 among A1+;A2−
# ============================================================
step3 <- hts_final_analytic %>%
  filter(htitestone == "Pos", htctesttwo == "Neg") %>%
  mutate(Node = case_when(
    htctestonerepeat == "Pos" ~ "A1+;A2− → Repeat A1+ (Pathway 4)",
    htctestonerepeat == "Neg" ~ "A1+;A2− → Repeat A1− (Pathway 5)",
    TRUE ~ "Other"
  )) %>%
  count(Node, name = "Count") %>%
  mutate(
    Cohort = "Final analytic cohort",
    Step = "Step 3: Repeat Test 1 among A1+;A2−",
    `% within step` = round(100 * Count / sum(Count), 2)
  )

# ============================================================
# STEP 4: Test 3 outcomes among A1+;A2+
# ============================================================
step4 <- hts_final_analytic %>%
  filter(htitestone == "Pos", htctesttwo == "Pos") %>%
  mutate(Node = case_when(
    htctestthree == "Pos" ~ "A1+;A2+ → A3+ (Pathway 2)",
    htctestthree == "Neg" ~ "A1+;A2+ → A3− (Pathway 6)",
    TRUE ~ "Other"
  )) %>%
  count(Node, name = "Count") %>%
  mutate(
    Cohort = "Final analytic cohort",
    Step = "Step 4: Test 3 (A3) among A1+;A2+",
    `% within step` = round(100 * Count / sum(Count), 2)
  )

# ============================================================
# Combine all node tables
# ============================================================
flowchart_nodes_final <- bind_rows(step1, step2, step3, step4) %>%
  select(Cohort, Step, Node, Count, `% within step`)

# ============================================================
# Display as a GT table
# ============================================================
gt_flowchart <- flowchart_nodes_final %>%
  gt(groupname_col = "Step") %>%
  cols_label(
    Cohort = "Cohort",
    Node = "Node",
    Count = "N",
    `% within step` = "% within step"
  ) %>%
  fmt_number(columns = Count, decimals = 0, use_seps = TRUE) %>%
  fmt_number(columns = `% within step`, decimals = 2) %>%
  tab_header(
    title = "Flowchart node counts within the final analytic cohort",
    subtitle = "A1 → A2 → Repeat A1 → A3 test outcome nodes (Malawi three-test algorithm)"
  ) %>%
  tab_options(row_group.as_column = FALSE)

gt_flowchart

# ============================================================
# Implementation fidelity (Results; Reviewer 6, comment 7)
# Encounters with individual-level records under the three-test algorithm that followed the
# guideline-stipulated sequence with a consistent recorded result, with an exact 95% CI.
# ============================================================
hts_all <- readRDS(here::here("Data", "processed", "hts_analysis_all_tested.rds"))
irregular <- hts_all$pathway_compliance == "Non-compliant" | hts_all$interpretation_correctness %in% "Incorrect"
fid_n <- nrow(hts_all); fid_met <- sum(!irregular)
b <- binom.test(fid_met, fid_n)
fidelity <- tibble(eligible = fid_n, met = fid_met, irregular = sum(irregular),
                   percent = 100 * b$estimate, lower = 100 * b$conf.int[1], upper = 100 * b$conf.int[2])
cat(sprintf("\nImplementation fidelity %.3f%% (%s/%s; 95%% CI %.3f-%.3f)\n", fidelity$percent,
            format(fid_met, big.mark = ","), format(fid_n, big.mark = ","), fidelity$lower, fidelity$upper))
write.csv(fidelity, file.path(OUT, "implementation_fidelity.csv"), row.names = FALSE)

# ============================================================
# Facilities with data (Methods: 863 of Malawi's 867 HIV-testing facilities)
# ============================================================
fac <- arrow::read_feather(here::here("Data", "processed", "dhamis_facility.feather"))
per_fac <- hts_all %>% count(htidhamisid, accloc) %>%
  tidyr::pivot_wider(names_from = accloc, values_from = n, values_fill = 0)
facilities <- tibble(
  measure = c("Facility list (DHAMIS) rows", "Facility IDs, all tested", "Facility IDs, diagnostic cohort",
              "IDs with facility-based records", "IDs with only community records", "IDs with <100 encounters"),
  n = c(nrow(fac), n_distinct(hts_all$htidhamisid), n_distinct(hts_final_analytic$htidhamisid),
        sum(per_fac$Fac > 0), sum(per_fac$Fac == 0), sum((per_fac$Fac + per_fac$Com) < 100)))
print(as.data.frame(facilities))
write.csv(facilities, file.path(OUT, "facility_counts.csv"), row.names = FALSE)
