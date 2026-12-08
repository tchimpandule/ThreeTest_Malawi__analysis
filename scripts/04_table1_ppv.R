# ==================================================================================================
# Comparative performance, implementation fidelity, and costs of the WHO three-test HIV testing
# strategy in Malawi: a national retrospective programme evaluation
#
# Script:   04_table1_ppv.R
# Purpose:  Classifications under the two-test and three-test strategies; PPV, specificity and
#           potential false positives, overall and by subgroup
# In paper: Table 1
# Input:    Data/processed/hts_final_analytic.rds (restricted; see README.md)
# Output:   output/04_table1_ppv/
# Author:   Tiwonge Chimpandule
# Updated:  7 December 2026 (revised manuscript)
# R:        4.6.1
# ==================================================================================================
here::i_am("scripts/04_table1_ppv.R")
OUT <- here::here("output", "04_table1_ppv"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# FULL ANALYSIS SCRIPT: 3-Test Algorithm Outputs + GT Tables
# - Frequentist (exact binomial CI using qbeta)
# - Misdiagnoses per 100,000 HIV negative + inconclusive (non-positives)
# - Replace PPV with 1-PPV (%)
# - Subgroup misdiagnosis counts use UNADJUSTED (raw) numerator
# - Word-safe line breaks (use \n not <br>)
# ============================================================

library(dplyr)
library(tidyr)
library(purrr)
library(gt)
library(ggplot2)
library(scales)
library(stringr)

# -----------------------------
# Load Dataset
# -----------------------------
data_path <- here::here("Data", "processed", "hts_final_analytic.rds")
hts <- readRDS(data_path)

# -----------------------------
# Collapse time since last HIV test (needed for appendix table)
# -----------------------------
hts <- hts %>%
  mutate(
    hivtest_timecat_collapsed = case_when(
      lasthivtesttimecat == "same day" ~ "same day",
      lasthivtesttimecat == "(1-6] days" ~ "(1-6] days",
      lasthivtesttimecat == "(1-2] weeks" ~ "(1-2] weeks",
      lasthivtesttimecat == "(2-3] weeks" ~ "(2-3] weeks",
      lasthivtesttimecat == "(3-4] weeks" ~ "(3-4] weeks",
      lasthivtesttimecat == "(1-2] months" ~ "(1-2] months",
      lasthivtesttimecat == "(2-3] months" ~ "(2-3] months",
      lasthivtesttimecat == "(3-6] months" ~ "(3-6] months",
      lasthivtesttimecat %in% c(
        "(6-12] months", "(1-2] years", "(2-3] years",
        "(3-4] years", "(4-5] years", "5+ years"
      ) ~ ">6 months",
      is.na(lasthivtesttimecat) ~ "Never tested/missing time",
      TRUE ~ "Never tested/missing time"
    )
  )

# -----------------------------
# Adjustment factor
# -----------------------------
adjustment_factor <- 0.825

# -----------------------------
# Prepare Dataset
# -----------------------------
hts_processed <- hts %>%
  mutate(
    hivresult = as.character(hivresult),
    
    Three_Test_Positive = as.integer(htitestone == "Pos" & htctesttwo == "Pos" & htctestthree == "Pos"),
    Two_Test_Positive   = as.integer(htitestone == "Pos" & htctesttwo == "Pos"),
    
    Misdiagnosis_Prevented = as.integer(htitestone == "Pos" & htctesttwo == "Pos" & htctestthree == "Neg"),
    Misdiagnosis_Prevented_Adjusted = Misdiagnosis_Prevented * adjustment_factor,
    
    Two_Test_Negative    = as.integer(htitestone == "Neg"),
    Three_Test_Negative  = as.integer(str_to_lower(hivresult) == "neg"),
    
    # Descriptive only (not used in PPV, false-positive or cost estimates): T1+/T2- encounters
    # expected to remain discordant after same-session repeat under the two-test algorithm,
    # using the 40% from two-test-period programme data (appendix S5.4; was 0.9 in an early draft).
    Inconclusive_2_Test = as.integer(htitestone == "Pos" & htctesttwo == "Neg") * 0.40,
    Inconclusive_3_Test = as.integer(
      (htitestone == "Pos" & htctesttwo == "Neg" & htctestonerepeat == "Pos") |
        (htitestone == "Pos" & htctesttwo == "Pos" & htctestthree == "Neg")
    )
  ) %>%
  select(
    visitquart, accpoint, lasthivtest, sex, hiv_risk, accloc, lastarv,
    hivtest_timecat_collapsed, visitage_5, accmode,
    hivresult,
    Three_Test_Positive, Two_Test_Positive,
    Misdiagnosis_Prevented, Misdiagnosis_Prevented_Adjusted,
    Two_Test_Negative, Three_Test_Negative,
    Inconclusive_2_Test, Inconclusive_3_Test
  )

# -----------------------------
# Helper Function: Exact binomial CI
# -----------------------------
binom_ci <- function(success, total, conf.level = 0.95) {
  if (is.na(success) | is.na(total) | total == 0) {
    return(c(lower = NA, upper = NA))
  }
  failure <- total - success
  alpha <- (1 - conf.level) / 2
  lower <- qbeta(alpha, success + 1, failure + 1)
  upper <- qbeta(1 - alpha, success + 1, failure + 1)
  c(lower = lower, upper = upper)
}

# ============================================================
# MAIN TOP SUMMARY TABLE
# ============================================================

TP_2 <- sum(hts_processed$Three_Test_Positive, na.rm = TRUE)
FP_2_raw <- sum(hts_processed$Misdiagnosis_Prevented, na.rm = TRUE)
FP_2_adj <- sum(hts_processed$Misdiagnosis_Prevented_Adjusted, na.rm = TRUE)

TN_2 <- sum(hts_processed$Two_Test_Negative, na.rm = TRUE)

neg_3 <- sum(hts_processed$Three_Test_Negative, na.rm = TRUE)
inc_3 <- round(sum(hts_processed$Inconclusive_3_Test, na.rm = TRUE))
denom_nonpos <- neg_3 + inc_3

# -----------------------------
# Misdiagnoses prevented per 100,000 non-positives (Adjusted)
# -----------------------------
misdiag_adj_n <- round(FP_2_adj)
misdiag_per100k <- ifelse(denom_nonpos > 0, FP_2_adj / denom_nonpos * 100000, NA)

misdiag_ci <- binom_ci(round(FP_2_adj), denom_nonpos)
misdiag_per100k_ci_lower <- misdiag_ci["lower"] * 100000
misdiag_per100k_ci_upper <- misdiag_ci["upper"] * 100000

misdiag_per100k_str <- sprintf("%.1f\n(%.1f–%.1f)",
                               misdiag_per100k,
                               misdiag_per100k_ci_lower,
                               misdiag_per100k_ci_upper)

# -----------------------------
# Specificity (2-test)
# -----------------------------
spec_2 <- ifelse((TN_2 + FP_2_raw) > 0, TN_2 / (TN_2 + FP_2_raw), NA)
spec_2_ci <- binom_ci(TN_2, TN_2 + FP_2_raw)
spec_2_str <- sprintf("%.2f\n(%.2f–%.2f)", spec_2 * 100, spec_2_ci["lower"] * 100, spec_2_ci["upper"] * 100)

# -----------------------------
# 1 - PPV (false-positive proportion among positives)
# -----------------------------
one_minus_ppv <- ifelse((TP_2 + FP_2_raw) > 0, FP_2_raw / (TP_2 + FP_2_raw), NA)
one_minus_ppv_ci <- binom_ci(FP_2_raw, TP_2 + FP_2_raw)
one_minus_ppv_str <- sprintf("%.2f\n(%.2f–%.2f)",
                             one_minus_ppv * 100,
                             one_minus_ppv_ci["lower"] * 100,
                             one_minus_ppv_ci["upper"] * 100)

# Counts
neg_2 <- sum(hts_processed$Two_Test_Negative, na.rm = TRUE)
pos_2 <- sum(hts_processed$Two_Test_Positive, na.rm = TRUE)
pos_3 <- sum(hts_processed$Three_Test_Positive, na.rm = TRUE)

neg_2_str <- format(neg_2, big.mark = ",")
neg_3_str <- format(neg_3, big.mark = ",")
pos_2_str <- format(pos_2, big.mark = ",")
pos_3_str <- format(pos_3, big.mark = ",")
false_pos_str <- format(round(FP_2_raw), big.mark = ",")
misdiag_adj_str <- format(misdiag_adj_n, big.mark = ",")

# Build top summary table
top_summary_table <- tibble(
  Diagnostic = c(
    "HIV-negative",
    "HIV-positive",
    "HIV-inconclusive",
    "False HIV-positive (Raw N)",
    "Misdiagnoses prevented (Adjusted N)",
    "Misdiagnoses prevented per 100,000 non-positives (Adjusted)",
    "Specificity (%)",
    "False-positive proportion (1−PPV) (%)"
  ),
  `2-Test` = c(
    neg_2_str,
    pos_2_str,
    format(round(sum(hts_processed$Inconclusive_2_Test, na.rm = TRUE)), big.mark = ","),
    false_pos_str,
    "–",
    "–",
    spec_2_str,
    one_minus_ppv_str
  ),
  `3-Test (Reference)` = c(
    neg_3_str,
    pos_3_str,
    format(round(sum(hts_processed$Inconclusive_3_Test, na.rm = TRUE)), big.mark = ","),
    "0",
    misdiag_adj_str,
    misdiag_per100k_str,
    "100",
    "0"
  )
)

# GT function
generate_summary_gt_table <- function(tbl) {
  tbl %>%
    mutate(
      Group = case_when(
        Diagnostic %in% c("HIV-negative", "HIV-positive", "HIV-inconclusive") ~ "1. Testing outputs",
        Diagnostic %in% c("False HIV-positive (Raw N)", "Misdiagnoses prevented (Adjusted N)", "Misdiagnoses prevented per 100,000 non-positives (Adjusted)") ~ "2. Algorithm accuracy",
        TRUE ~ "3. Diagnostic metrics"
      ),
      Diagnostic = paste0("\u00a0\u00a0", Diagnostic)
    ) %>%
    relocate(Group, .before = Diagnostic) %>%
    gt(groupname_col = "Group") %>%
    cols_hide(columns = Group) %>%
    tab_header(
      title = md("**Summary of Three-Test Algorithm Outputs**"),
      subtitle = md("Comparison of Two-Test vs Three-Test HIV Algorithms (Frequentist)")
    ) %>%
    cols_label(
      Diagnostic = md("Diagnostic"),
      `2-Test` = md("2-Test"),
      `3-Test (Reference)` = md("**3-Test (Reference)**")
    ) %>%
    tab_style(style = cell_text(weight = "bold"), locations = cells_row_groups()) %>%
    tab_style(style = cell_text(weight = "bold"), locations = cells_body(columns = `3-Test (Reference)`)) %>%
    cols_align(align = "right", columns = c(`2-Test`, `3-Test (Reference)`)) %>%
    tab_options(table.font.size = 13, data_row.padding = px(6), table.width = pct(100)) %>%
    tab_source_note(md("*False HIV-positive counts are raw. Misdiagnoses prevented (N) and misdiagnoses per 100,000 are adjusted using the adjustment factor. Denominator for per-100,000 metric is (3-test negatives + 3-test inconclusives).*"))
}

summary_gt <- generate_summary_gt_table(top_summary_table)
print(summary_gt)
gtsave(summary_gt, filename = file.path(OUT, "Top_Level_Diagnostic_Summary.html"))


# ============================================================
# QUARTER PLOT: Yield + Positivity + Misdiagnoses per 100,000
# ============================================================

hts_processed <- hts_processed %>%
  mutate(visitquart = factor(visitquart, levels = unique(visitquart), ordered = TRUE))

yield_data <- hts_processed %>%
  group_by(visitquart) %>%
  summarise(
    Pos_New = sum(hivresult == "pos new", na.rm = TRUE),
    Pos_Retest = sum(hivresult == "pos retest", na.rm = TRUE),
    Neg = sum(hivresult == "neg", na.rm = TRUE),
    Exp_Infant = sum(hivresult == "exp infant", na.rm = TRUE),
    Misdiagnosis_Adjusted_Q = sum(Misdiagnosis_Prevented_Adjusted, na.rm = TRUE),
    Inconclusive_3_Test_Q = sum(Inconclusive_3_Test, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    Yield = ifelse((Pos_New + Neg + Exp_Infant) > 0, Pos_New / (Pos_New + Neg + Exp_Infant) * 100, NA),
    Positivity = ifelse((Pos_New + Pos_Retest + Neg + Exp_Infant) > 0,
                        (Pos_New + Pos_Retest) / (Pos_New + Pos_Retest + Neg + Exp_Infant) * 100, NA),
    
    denom_nonpos_Q = Neg + Inconclusive_3_Test_Q,
    
    Misdiagnosis_per100k = ifelse(denom_nonpos_Q > 0,
                                  Misdiagnosis_Adjusted_Q / denom_nonpos_Q * 100000, NA)
  )

yield_data <- yield_data %>%
  mutate(
    yield_ci_lower = map2_dbl(Pos_New, Pos_New + Neg + Exp_Infant, ~ binom_ci(.x, .y)["lower"] * 100),
    yield_ci_upper = map2_dbl(Pos_New, Pos_New + Neg + Exp_Infant, ~ binom_ci(.x, .y)["upper"] * 100),
    
    pos_ci_lower   = map2_dbl(Pos_New + Pos_Retest, Pos_New + Pos_Retest + Neg + Exp_Infant,
                              ~ binom_ci(.x, .y)["lower"] * 100),
    pos_ci_upper   = map2_dbl(Pos_New + Pos_Retest, Pos_New + Pos_Retest + Neg + Exp_Infant,
                              ~ binom_ci(.x, .y)["upper"] * 100),
    
    mis_ci_lower   = map2_dbl(round(Misdiagnosis_Adjusted_Q), denom_nonpos_Q,
                              ~ binom_ci(.x, .y)["lower"] * 100000),
    mis_ci_upper   = map2_dbl(round(Misdiagnosis_Adjusted_Q), denom_nonpos_Q,
                              ~ binom_ci(.x, .y)["upper"] * 100000)
  )

yield_long <- bind_rows(
  yield_data %>% transmute(visitquart, Metric = "Yield (%)", Value = Yield, lower = yield_ci_lower, upper = yield_ci_upper),
  yield_data %>% transmute(visitquart, Metric = "Positivity (%)", Value = Positivity, lower = pos_ci_lower, upper = pos_ci_upper),
  yield_data %>% transmute(visitquart, Metric = "Misdiagnoses prevented per 100,000", Value = Misdiagnosis_per100k,
                           lower = mis_ci_lower, upper = mis_ci_upper)
)

yield_plot <- ggplot(yield_long, aes(x = visitquart, y = Value, group = Metric, color = Metric)) +
  geom_line(size = 1) +
  geom_point(size = 2) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = Metric), alpha = 0.2, color = NA) +
  theme_minimal(base_size = 13) +
  labs(
    title = "Yield, Positivity, and Misdiagnoses Prevented per 100,000 by Visit Quarter",
    subtitle = "Frequentist exact 95% confidence intervals",
    x = "Visit Quarter", y = "Value", color = "Metric"
  ) +
  guides(fill = "none") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

print(yield_plot)


# ============================================================
# APPENDIX TABLE (Memory-safe!)
# ============================================================

generate_diagnostic_gt_table <- function(hts_df, characteristics_order, characteristic_labels) {
  
  # -----------------------------
  # Define desired subgroup ordering
  # -----------------------------
  
  # Age order (edit if your actual labels differ)
  age_levels <- c(
    "0-14", "15-19", "20-24", "25-29", "30-34",
    "35-39", "40-44", "45-49", "50+"
  )
  
  # Time since last test (exactly as your collapsed categories)
  time_levels <- c(
    "same day",
    "(1-6] days",
    "(1-2] weeks",
    "(2-3] weeks",
    "(3-4] weeks",
    "(1-2] months",
    "(2-3] months",
    "(3-6] months",
    ">6 months",
    "Never tested/missing time"
  )
  
  # Function to assign subgroup order depending on characteristic
  get_subgroup_order <- function(characteristic, subgroup) {
    
    # Remove leading indent
    subgroup_clean <- str_trim(gsub("\u00a0\u00a0", "", subgroup))
    
    if (characteristic == "Age group") {
      return(match(subgroup_clean, age_levels))
    }
    
    if (characteristic == "Time since last HIV test") {
      return(match(subgroup_clean, time_levels))
    }
    
    # Default: keep original order as it appears (fallback = NA)
    return(NA_integer_)
  }
  
  # -----------------------------
  # 1) Create OVERALL row
  # -----------------------------
  overall_sum <- hts_df %>%
    summarise(
      Tested = n(),
      Diagnosed_Positive = sum(Three_Test_Positive, na.rm = TRUE),
      Misdiagnosis_N = sum(Misdiagnosis_Prevented, na.rm = TRUE),
      TN = sum(Two_Test_Negative, na.rm = TRUE),
      FP = sum(Misdiagnosis_Prevented, na.rm = TRUE),
      Neg_3 = sum(Three_Test_Negative, na.rm = TRUE),
      Inc_3 = round(sum(Inconclusive_3_Test, na.rm = TRUE))
    ) %>%
    mutate(
      Positivity = ifelse(Tested > 0, Diagnosed_Positive / Tested * 100, NA_real_),
      denom_nonpos = Neg_3 + Inc_3,
      Misdiagnosis_per100k = ifelse(denom_nonpos > 0,
                                    Misdiagnosis_N / denom_nonpos * 100000, NA_real_),
      Specificity = ifelse((TN + FP) > 0, TN / (TN + FP) * 100, NA_real_),
      OneMinusPPV = ifelse((Diagnosed_Positive + Misdiagnosis_N) > 0,
                           Misdiagnosis_N / (Diagnosed_Positive + Misdiagnosis_N) * 100, NA_real_)
    ) %>%
    mutate(
      pos_lower = binom_ci(Diagnosed_Positive, Tested)["lower"] * 100,
      pos_upper = binom_ci(Diagnosed_Positive, Tested)["upper"] * 100,
      mis_lower = binom_ci(Misdiagnosis_N, denom_nonpos)["lower"] * 100000,
      mis_upper = binom_ci(Misdiagnosis_N, denom_nonpos)["upper"] * 100000,
      spec_lower = binom_ci(TN, TN + FP)["lower"] * 100,
      spec_upper = binom_ci(TN, TN + FP)["upper"] * 100,
      omp_lower = binom_ci(Misdiagnosis_N, Diagnosed_Positive + Misdiagnosis_N)["lower"] * 100,
      omp_upper = binom_ci(Misdiagnosis_N, Diagnosed_Positive + Misdiagnosis_N)["upper"] * 100
    ) %>%
    mutate(
      Positivity_Cell = sprintf("%.2f\n(%.2f–%.2f)", Positivity, pos_lower, pos_upper),
      Misdiagnosis_Cell = sprintf("%.1f\n(%.1f–%.1f)", Misdiagnosis_per100k, mis_lower, mis_upper),
      Specificity_Cell = sprintf("%.2f\n(%.2f–%.2f)", Specificity, spec_lower, spec_upper),
      OneMinusPPV_Cell = sprintf("%.2f\n(%.2f–%.2f)", OneMinusPPV, omp_lower, omp_upper),
      Characteristic = "Overall",
      Subgroup = "\u00a0\u00a0Overall",
      Characteristic_Order = 0,
      Subgroup_Order = 0
    ) %>%
    select(
      Characteristic, Subgroup, Tested, Diagnosed_Positive, Positivity_Cell,
      Misdiagnosis_N, Misdiagnosis_Cell, Specificity_Cell, OneMinusPPV_Cell,
      Characteristic_Order, Subgroup_Order
    )
  
  # -----------------------------
  # 2) Subgroup summaries
  # -----------------------------
  subgroup_table <- map_dfr(seq_along(characteristics_order), function(i) {
    
    var <- characteristics_order[i]
    
    if (!var %in% names(hts_df)) {
      message("Skipping missing variable: ", var)
      return(NULL)
    }
    
    char_label <- characteristic_labels[[var]]
    
    df_sum <- hts_df %>%
      filter(!is.na(.data[[var]])) %>%
      group_by(!!sym(var)) %>%
      summarise(
        Tested = n(),
        Diagnosed_Positive = sum(Three_Test_Positive, na.rm = TRUE),
        Misdiagnosis_N = sum(Misdiagnosis_Prevented, na.rm = TRUE),
        TN = sum(Two_Test_Negative, na.rm = TRUE),
        FP = sum(Misdiagnosis_Prevented, na.rm = TRUE),
        Neg_3 = sum(Three_Test_Negative, na.rm = TRUE),
        Inc_3 = round(sum(Inconclusive_3_Test, na.rm = TRUE)),
        .groups = "drop"
      ) %>%
      mutate(
        Positivity = ifelse(Tested > 0, Diagnosed_Positive / Tested * 100, NA_real_),
        denom_nonpos = Neg_3 + Inc_3,
        Misdiagnosis_per100k = ifelse(denom_nonpos > 0,
                                      Misdiagnosis_N / denom_nonpos * 100000, NA_real_),
        Specificity = ifelse((TN + FP) > 0, TN / (TN + FP) * 100, NA_real_),
        OneMinusPPV = ifelse((Diagnosed_Positive + Misdiagnosis_N) > 0,
                             Misdiagnosis_N / (Diagnosed_Positive + Misdiagnosis_N) * 100, NA_real_)
      ) %>%
      mutate(
        pos_lower = map2_dbl(Diagnosed_Positive, Tested, ~ binom_ci(.x, .y)["lower"] * 100),
        pos_upper = map2_dbl(Diagnosed_Positive, Tested, ~ binom_ci(.x, .y)["upper"] * 100),
        mis_lower = map2_dbl(Misdiagnosis_N, denom_nonpos, ~ binom_ci(.x, .y)["lower"] * 100000),
        mis_upper = map2_dbl(Misdiagnosis_N, denom_nonpos, ~ binom_ci(.x, .y)["upper"] * 100000),
        spec_lower = map2_dbl(TN, TN + FP, ~ binom_ci(.x, .y)["lower"] * 100),
        spec_upper = map2_dbl(TN, TN + FP, ~ binom_ci(.x, .y)["upper"] * 100),
        omp_lower = map2_dbl(Misdiagnosis_N, Diagnosed_Positive + Misdiagnosis_N,
                             ~ binom_ci(.x, .y)["lower"] * 100),
        omp_upper = map2_dbl(Misdiagnosis_N, Diagnosed_Positive + Misdiagnosis_N,
                             ~ binom_ci(.x, .y)["upper"] * 100)
      ) %>%
      mutate(
        Positivity_Cell = sprintf("%.2f\n(%.2f–%.2f)", Positivity, pos_lower, pos_upper),
        Misdiagnosis_Cell = sprintf("%.1f\n(%.1f–%.1f)", Misdiagnosis_per100k, mis_lower, mis_upper),
        Specificity_Cell = sprintf("%.2f\n(%.2f–%.2f)", Specificity, spec_lower, spec_upper),
        OneMinusPPV_Cell = sprintf("%.2f\n(%.2f–%.2f)", OneMinusPPV, omp_lower, omp_upper),
        Characteristic = char_label,
        Subgroup = paste0("\u00a0\u00a0", as.character(.data[[var]])),
        Characteristic_Order = i,
        Subgroup_Order = get_subgroup_order(char_label, Subgroup)
      ) %>%
      select(
        Characteristic, Subgroup, Tested, Diagnosed_Positive, Positivity_Cell,
        Misdiagnosis_N, Misdiagnosis_Cell, Specificity_Cell, OneMinusPPV_Cell,
        Characteristic_Order, Subgroup_Order
      )
    
    df_sum
  })
  
  # -----------------------------
  # 3) Combine overall + subgroup + apply order
  # -----------------------------
  appendix_table <- bind_rows(overall_sum, subgroup_table) %>%
    group_by(Characteristic) %>%
    mutate(
      Subgroup_Order = ifelse(is.na(Subgroup_Order),
                              row_number(), Subgroup_Order)
    ) %>%
    ungroup() %>%
    arrange(Characteristic_Order, Subgroup_Order)
  
  # -----------------------------
  # 4) GT output
  # -----------------------------
  appendix_gt <- appendix_table %>%
    select(-Characteristic_Order, -Subgroup_Order) %>%
    gt(groupname_col = "Characteristic") %>%
    cols_hide(columns = c(Characteristic)) %>%
    tab_header(
      title = md("**Appendix: Three-Test Diagnostic Overview by Subgroup**"),
      subtitle = md("Exact binomial 95% confidence intervals; misdiagnosis N unadjusted; rates per 100,000 non-positives")
    ) %>%
    cols_label(
      Subgroup = md("Subgroup"),
      Tested = md("Tested<br>(N)"),
      Diagnosed_Positive = md("Diagnosed<br>Positive (N)"),
      Positivity_Cell = md("Positivity<br>(%)"),
      Misdiagnosis_N = md("Misdiagnoses<br>(Raw N)"),
      Misdiagnosis_Cell = md("Misdiagnoses prevented<br>per 100,000"),
      Specificity_Cell = md("Specificity<br>(%)"),
      OneMinusPPV_Cell = md("False-positive<br>proportion<br>(1−PPV) (%)")
    ) %>%
    fmt_number(columns = c(Tested, Diagnosed_Positive, Misdiagnosis_N),
               decimals = 0, use_seps = TRUE) %>%
    tab_spanner(
      label = md("2-Test Algorithm Simulation"),
      columns = c(Misdiagnosis_N, Misdiagnosis_Cell, Specificity_Cell, OneMinusPPV_Cell)
    ) %>%
    tab_style(style = cell_text(weight = "bold"), locations = cells_row_groups()) %>%
    tab_options(table.font.size = 12, data_row.padding = px(4), table.width = pct(100))
  
  appendix_gt
}


# -----------------------------
# Run Appendix Table
# -----------------------------
characteristics_order <- c(
  "sex", "accloc", "visitage_5", "accmode",
  "lasthivtest", "hivtest_timecat_collapsed", "lastarv"
)

characteristic_labels <- c(
  "sex" = "Sex",
  "accloc" = "Access location",
  "visitage_5" = "Age group",
  "accmode" = "Testing modality",
  "lasthivtest" = "HIV testing history",
  "hivtest_timecat_collapsed" = "Time since last HIV test",
  "lastarv" = "ARV use history"
)

appendix_gt <- generate_diagnostic_gt_table(
  hts_df = hts_processed,
  characteristics_order = characteristics_order,
  characteristic_labels = characteristic_labels
)

print(appendix_gt)
gtsave(appendix_gt, filename = file.path(OUT, "Appendix_ThreeTest_Diagnostic_Overview_BySubgroup.html"))

message("✅ Finished: Summary table + quarter plot + appendix table exported.")
