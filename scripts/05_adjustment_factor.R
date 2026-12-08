# ==================================================================================================
# Comparative performance, implementation fidelity, and costs of the WHO three-test HIV testing
# strategy in Malawi: a national retrospective programme evaluation
#
# Script:   05_adjustment_factor.R
# Purpose:  Links facility retesting and reference-laboratory results for clients with a
#           T1+/T2+/T3- result; adjustment factor overall and by sex and age; facility-level validation
# In paper: Appendix S2 and S4 (figures S5, S6 and S7)
# Input:    Data/raw/Lab_Inconclusive_dataset.dta; Data/processed/hts_merged.feather
#           (restricted)
# Output:   output/05_adjustment_factor/
# Author:   Tiwonge Chimpandule
# Updated:  7 December 2026 (revised manuscript)
# R:        4.6.1
# ==================================================================================================
here::i_am("scripts/05_adjustment_factor.R")
OUT <- here::here("output", "05_adjustment_factor"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# =============================================================================
# Adjustment Factor Derivation Pipeline (Reviewer-fixed | v2.6)
# CORRECT Adjustment factor:
#   AF = neg_prop + (inc_prop × lab_neg_prop)
#
# OUTPUTS:
#   - CSV tables
#   - SVG plots (journal-ready vector)
#   - PDF plots (vector backup)
#   - PNG plots at 600 dpi (high-res backup)
#   - Word report with all tables
# =============================================================================

# =============================================================================
# 0) Setup
# =============================================================================

library(tidyverse)
library(lubridate)
library(janitor)
library(stringr)
library(scales)
library(haven)
library(arrow)
library(officer)
library(flextable)
library(viridis)
library(svglite)
library(ragg)

options(scipen = 999)

# ---- Paths ----
lab_path <- here::here("Data", "raw", "Lab_Inconclusive_dataset.dta")
hts_feather_path <- here::here("Data", "processed", "hts_merged.feather")
hts_parquet_dir <- here::here("Data", "processed", "hts_merged_parquet")

output_dir <- OUT
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

message("✅ Output directory: ", output_dir)

# =============================================================================
# 1) Helper functions
# =============================================================================

make_age_group <- function(ageyrs) {
  cut(
    ageyrs,
    breaks = c(-Inf, 14, 19, 24, 29, 34, 39, 44, 49, Inf),
    labels = c("0-14", "15-19", "20-24", "25-29", "30-34",
               "35-39", "40-44", "45-49", "50+"),
    right = TRUE
  )
}

age_levels <- c("0-14", "15-19", "20-24", "25-29", "30-34",
                "35-39", "40-44", "45-49", "50+")

safe_as_numeric <- function(x) suppressWarnings(as.numeric(as.character(x)))

convert_feather_to_parquet <- function(feather_path, parquet_dir) {
  if (!dir.exists(parquet_dir)) {
    message("⚠️ Parquet dataset not found. Creating Feather → Parquet...")
    dir.create(parquet_dir, recursive = TRUE, showWarnings = FALSE)
    
    ds <- open_dataset(feather_path, format = "feather")
    write_dataset(ds, path = parquet_dir, format = "parquet")
    
    message("✅ Conversion complete! Parquet saved at: ", parquet_dir)
  } else {
    message("✅ Parquet already exists: ", parquet_dir)
  }
}

load_hts_parquet_minimal <- function(parquet_dir) {
  message("⏳ Loading HTS from Parquet (memory safe)...")
  
  hts <- open_dataset(parquet_dir, format = "parquet") %>%
    select(
      testedhiv,
      sex,
      ageyrs,
      lasthivtest,
      lasthivtesttimecat,
      hivresult,
      htidhamisid,
      visitdate
    ) %>%
    filter(testedhiv == "Yes") %>%
    collect()
  
  message("✅ HTS collected successfully: ", comma(nrow(hts)), " rows")
  hts
}

# ---- Lancet-friendly export helper ----
save_plot <- function(p, filename_base, w = 9, h = 6) {
  
  base_path <- file.path(output_dir, filename_base)
  
  # SVG: preferred editable vector
  ggsave(
    filename = paste0(base_path, ".svg"),
    plot = p,
    device = svglite::svglite,
    width = w,
    height = h,
    units = "in",
    bg = "white",
    limitsize = FALSE
  )
  
  # PDF: vector backup
  ggsave(
    filename = paste0(base_path, ".pdf"),
    plot = p,
    device = cairo_pdf,
    width = w,
    height = h,
    units = "in",
    bg = "white",
    limitsize = FALSE
  )
  
  # PNG: high-resolution backup
  ggsave(
    filename = paste0(base_path, ".png"),
    plot = p,
    device = ragg::agg_png,
    width = w,
    height = h,
    units = "in",
    dpi = 600,
    bg = "white",
    limitsize = FALSE
  )
}

review_theme <- function() {
  theme_minimal(base_size = 16) +
    theme(
      plot.title = element_text(face = "bold", size = 18, lineheight = 1.05),
      plot.subtitle = element_text(size = 14, lineheight = 1.05),
      axis.title = element_text(size = 15),
      axis.text = element_text(size = 13, color = "black"),
      legend.title = element_text(size = 13),
      legend.text = element_text(size = 12),
      legend.position = "bottom",
      legend.box = "horizontal",
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      axis.line = element_line(color = "black", linewidth = 0.4),
      axis.ticks = element_line(color = "black"),
      plot.margin = margin(12, 18, 12, 12)
    )
}

# =============================================================================
# 2) Convert + Load
# =============================================================================

convert_feather_to_parquet(hts_feather_path, hts_parquet_dir)

hts_raw <- load_hts_parquet_minimal(hts_parquet_dir) %>% clean_names()
lab_raw <- read_dta(lab_path) %>% clean_names()

message("✅ Lab rows: ", comma(nrow(lab_raw)))

# =============================================================================
# 3) HTS Standardisation
# =============================================================================

valid_timecats_3mo <- c(
  "(1-6] days", "(1-2] weeks", "(2-3] weeks", "(3-4] weeks",
  "(1-2] months", "(2-3] months"
)

valid_timecats <- valid_timecats_3mo
window_label <- "≤3 months (pragmatic follow-up)"

hts_clean <- hts_raw %>%
  mutate(
    sex_std = case_when(
      sex %in% c("M", "Male", "male") ~ "Male",
      sex %in% c("F", "Female", "female") ~ "Female",
      TRUE ~ NA_character_
    ),
    age_group = make_age_group(ageyrs),
    age_group = factor(age_group, levels = age_levels, ordered = TRUE),
    
    hivresult_std = str_to_lower(str_trim(as.character(hivresult))),
    hivresult_std = case_when(
      hivresult_std %in% c("neg", "negative") ~ "neg",
      hivresult_std %in% c("pos new", "posnew", "positive new") ~ "pos_new",
      hivresult_std %in% c("pos retest", "posretest", "positive retest") ~ "pos_retest",
      hivresult_std %in% c("pos initial", "posinitial", "positive initial") ~ "pos_initial",
      hivresult_std %in% c(
        "inconcl new", "inconcl retest", "inconclusive new", "inconclusive retest",
        "inc new", "inc retest"
      ) ~ "inconclusive",
      TRUE ~ hivresult_std
    ),
    
    visitquart = paste0(year(visitdate), "Q", quarter(visitdate)),
    linking = safe_as_numeric(htidhamisid)
  )

# =============================================================================
# 4) Lab Standardisation (2023Q1+)
# =============================================================================

lab_clean <- lab_raw %>%
  mutate(
    test_result = str_to_title(str_trim(as.character(test_result))),
    test_result_numeric = case_when(
      test_result == "Negative" ~ 0,
      test_result == "Positive" ~ 1,
      TRUE ~ NA_real_
    ),
    sex_std = case_when(
      str_to_lower(gender) == "male" ~ "Male",
      str_to_lower(gender) == "female" ~ "Female",
      TRUE ~ NA_character_
    ),
    age_group = make_age_group(age),
    age_group = factor(age_group, levels = age_levels, ordered = TRUE),
    
    visitquart = paste0(year(dateof_specimen_collection), "Q", quarter(dateof_specimen_collection)),
    linking = safe_as_numeric(hfacility_id)
  ) %>%
  filter(test_result != "Indeterminate")

lab_clean_2023 <- lab_clean %>%
  filter(as.character(visitquart) >= "2023Q1")

message("✅ Lab cleaned (2023Q1+). Rows: ", comma(nrow(lab_clean_2023)))

# =============================================================================
# 5) HTS Retesting cohort outcomes
# =============================================================================

hts_retest <- hts_clean %>%
  filter(lasthivtest == "Inc?", lasthivtesttimecat %in% valid_timecats) %>%
  mutate(
    current_outcome = case_when(
      hivresult_std == "neg" ~ "Resolved negative",
      hivresult_std %in% c("pos_new", "pos_retest", "pos_initial") ~ "Resolved positive",
      hivresult_std == "inconclusive" ~ "Persistent inconclusive",
      TRUE ~ "Other/unknown"
    )
  )

hts_resolution <- hts_retest %>%
  count(current_outcome) %>%
  mutate(denominator = sum(n), prop = n / denominator)

write_csv(hts_resolution, file.path(output_dir, "hts_resolution_outcomes.csv"))

lab_confirmation <- lab_clean_2023 %>%
  count(test_result) %>%
  mutate(denominator = sum(n), prop = n / denominator)

write_csv(lab_confirmation, file.path(output_dir, "lab_confirmation_outcomes.csv"))

# =============================================================================
# 6) Adjustment Factor derivation
# =============================================================================

hts_overall <- hts_retest %>%
  summarise(
    n_hts = n(),
    neg_n = sum(current_outcome == "Resolved negative"),
    pos_n = sum(current_outcome == "Resolved positive"),
    inc_n = sum(current_outcome == "Persistent inconclusive"),
    neg_prop = neg_n / n_hts,
    pos_prop = pos_n / n_hts,
    inc_prop = inc_n / n_hts
  )

lab_overall <- lab_clean_2023 %>%
  summarise(
    n_lab = n(),
    lab_neg_n = sum(test_result == "Negative"),
    lab_pos_n = sum(test_result == "Positive"),
    lab_neg_prop = lab_neg_n / n_lab,
    lab_pos_prop = lab_pos_n / n_lab
  )

adj_overall <- tibble(
  group = "Overall",
  sex_std = "All",
  age_group = "All",
  n_hts = hts_overall$n_hts,
  neg_n = hts_overall$neg_n,
  pos_n = hts_overall$pos_n,
  inc_n = hts_overall$inc_n,
  neg_prop = hts_overall$neg_prop,
  pos_prop = hts_overall$pos_prop,
  inc_prop = hts_overall$inc_prop,
  n_lab = lab_overall$n_lab,
  lab_neg_n = lab_overall$lab_neg_n,
  lab_pos_n = lab_overall$lab_pos_n,
  lab_neg_prop = lab_overall$lab_neg_prop,
  lab_pos_prop = lab_overall$lab_pos_prop,
  adjustment_factor = neg_prop + (inc_prop * lab_neg_prop),
  lab_component = inc_prop * lab_neg_prop
)

adj_by_sex <- hts_retest %>%
  filter(!is.na(sex_std)) %>%
  group_by(sex_std) %>%
  summarise(
    group = "By sex",
    age_group = "All",
    n_hts = n(),
    neg_n = sum(current_outcome == "Resolved negative"),
    pos_n = sum(current_outcome == "Resolved positive"),
    inc_n = sum(current_outcome == "Persistent inconclusive"),
    neg_prop = neg_n / n_hts,
    pos_prop = pos_n / n_hts,
    inc_prop = inc_n / n_hts,
    .groups = "drop"
  ) %>%
  left_join(
    lab_clean_2023 %>%
      filter(!is.na(sex_std)) %>%
      group_by(sex_std) %>%
      summarise(
        n_lab = n(),
        lab_neg_n = sum(test_result == "Negative"),
        lab_pos_n = sum(test_result == "Positive"),
        lab_neg_prop = lab_neg_n / n_lab,
        lab_pos_prop = lab_pos_n / n_lab,
        .groups = "drop"
      ),
    by = "sex_std"
  ) %>%
  mutate(
    lab_component = inc_prop * lab_neg_prop,
    adjustment_factor = neg_prop + lab_component
  )

adj_by_age <- hts_retest %>%
  filter(!is.na(age_group)) %>%
  group_by(age_group) %>%
  summarise(
    group = "By age group",
    sex_std = "All",
    n_hts = n(),
    neg_n = sum(current_outcome == "Resolved negative"),
    pos_n = sum(current_outcome == "Resolved positive"),
    inc_n = sum(current_outcome == "Persistent inconclusive"),
    neg_prop = neg_n / n_hts,
    pos_prop = pos_n / n_hts,
    inc_prop = inc_n / n_hts,
    .groups = "drop"
  ) %>%
  left_join(
    lab_clean_2023 %>%
      filter(!is.na(age_group)) %>%
      group_by(age_group) %>%
      summarise(
        n_lab = n(),
        lab_neg_n = sum(test_result == "Negative"),
        lab_pos_n = sum(test_result == "Positive"),
        lab_neg_prop = lab_neg_n / n_lab,
        lab_pos_prop = lab_pos_n / n_lab,
        .groups = "drop"
      ),
    by = "age_group"
  ) %>%
  mutate(
    lab_component = inc_prop * lab_neg_prop,
    adjustment_factor = neg_prop + lab_component
  )

adj_final <- bind_rows(adj_overall, adj_by_sex, adj_by_age)
write_csv(adj_final, file.path(output_dir, "adjustment_factor_results.csv"))

# =============================================================================
# 7) Adjustment explanation table
# =============================================================================

adj_explain <- tibble(
  step = c(
    "Resolved negative proportion (HTS retesting cohort)",
    "Persistent inconclusive proportion (HTS retesting cohort)",
    "Lab-confirmed negative proportion (lab cohort, 2023Q1+)",
    "Lab-adjudicated negative contribution",
    "Adjustment factor"
  ),
  formula = c(
    "neg_n / N_HTS",
    "inc_n / N_HTS",
    "lab_neg_n / N_lab",
    "inc_prop × lab_neg_prop",
    "neg_prop + (inc_prop × lab_neg_prop)"
  ),
  value = c(
    adj_overall$neg_prop,
    adj_overall$inc_prop,
    adj_overall$lab_neg_prop,
    adj_overall$lab_component,
    adj_overall$adjustment_factor
  )
)

adj_explain_fmt <- adj_explain %>%
  mutate(value = percent(value, accuracy = 0.1))

write_csv(adj_explain, file.path(output_dir, "adjustment_factor_explanation.csv"))

# =============================================================================
# 8) Plots
# =============================================================================

p_hts_sex <- adj_by_sex %>%
  mutate(label = percent(inc_prop, accuracy = 0.1)) %>%
  ggplot(aes(x = sex_std, y = inc_prop)) +
  geom_col(fill = "#4C78A8", width = 0.75) +
  geom_text(aes(label = label), vjust = -0.35, size = 5.2, fontface = "bold") +
  scale_y_continuous(
    limits = c(0, 1.02),
    breaks = c(0, 0.25, 0.50, 0.75, 1.00),
    labels = percent_format(accuracy = 1),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(
    title = str_wrap("Persistent inconclusive proportion in the HTS retesting cohort, by sex", 60),
    subtitle = window_label,
    x = "Sex",
    y = "Proportion"
  ) +
  coord_cartesian(clip = "off") +
  review_theme()

save_plot(p_hts_sex, "plot_hts_persistent_by_sex", 9, 6)

p_hts_age <- adj_by_age %>%
  mutate(label = percent(inc_prop, accuracy = 0.1)) %>%
  ggplot(aes(x = age_group, y = inc_prop)) +
  geom_col(fill = "#4C78A8", width = 0.85) +
  geom_text(aes(label = label), vjust = -0.35, size = 4.6, fontface = "bold") +
  scale_y_continuous(
    limits = c(0, 1.02),
    breaks = c(0, 0.25, 0.50, 0.75, 1.00),
    labels = percent_format(accuracy = 1),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(
    title = str_wrap("Persistent inconclusive proportion in the HTS retesting cohort, by age group", 62),
    subtitle = window_label,
    x = "Age group",
    y = "Proportion"
  ) +
  coord_cartesian(clip = "off") +
  review_theme() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

save_plot(p_hts_age, "plot_hts_persistent_by_age", 11, 6.5)

adj_by_sex_components <- adj_by_sex %>%
  transmute(
    sex_std,
    `Resolved negative on retest` = neg_prop,
    `Persistent inconclusive resolved negative by lab` = lab_component,
    total = adjustment_factor
  ) %>%
  pivot_longer(
    cols = c(`Resolved negative on retest`, `Persistent inconclusive resolved negative by lab`),
    names_to = "component",
    values_to = "value"
  ) %>%
  group_by(sex_std) %>%
  mutate(total = first(total)) %>%
  ungroup()

sex_totals <- adj_by_sex %>%
  transmute(
    sex_std,
    total = adjustment_factor,
    total_label = percent(adjustment_factor, accuracy = 0.1)
  )

p_adj_sex <- ggplot(adj_by_sex_components, aes(x = sex_std, y = value, fill = component)) +
  geom_col(width = 0.7) +
  geom_text(
    data = sex_totals,
    aes(x = sex_std, y = total, label = total_label),
    inherit.aes = FALSE,
    vjust = -0.35,
    size = 5.2,
    fontface = "bold"
  ) +
  scale_y_continuous(
    limits = c(0, 1.02),
    breaks = c(0, 0.25, 0.50, 0.75, 1.00),
    labels = percent_format(accuracy = 1),
    expand = expansion(mult = c(0, 0))
  ) +
  scale_fill_manual(
    values = c(
      "Persistent inconclusive resolved negative by lab" = "#5B9BD5",
      "Resolved negative on retest" = "#A8D08D"
    ),
    breaks = c(
      "Persistent inconclusive resolved negative by lab",
      "Resolved negative on retest"
    )
  ) +
  labs(
    title = str_wrap("Adjustment factor (probability of true negative resolution) by sex", 60),
    subtitle = "Components: retesting resolution + lab-adjudicated negative resolution",
    x = "Sex",
    y = "Probability",
    fill = NULL
  ) +
  coord_cartesian(clip = "off") +
  review_theme()

save_plot(p_adj_sex, "plot_adjustment_factor_by_sex", 10, 6.5)

adj_by_age_components <- adj_by_age %>%
  transmute(
    age_group,
    `Resolved negative on retest` = neg_prop,
    `Persistent inconclusive resolved negative by lab` = lab_component,
    total = adjustment_factor
  ) %>%
  pivot_longer(
    cols = c(`Resolved negative on retest`, `Persistent inconclusive resolved negative by lab`),
    names_to = "component",
    values_to = "value"
  ) %>%
  group_by(age_group) %>%
  mutate(total = first(total)) %>%
  ungroup()

age_totals <- adj_by_age %>%
  transmute(
    age_group,
    total = adjustment_factor,
    total_label = percent(adjustment_factor, accuracy = 0.1)
  )

p_adj_age <- ggplot(adj_by_age_components, aes(x = age_group, y = value, fill = component)) +
  geom_col(width = 0.75) +
  geom_text(
    data = age_totals,
    aes(x = age_group, y = total, label = total_label),
    inherit.aes = FALSE,
    vjust = -0.35,
    size = 4.2,
    fontface = "bold"
  ) +
  scale_y_continuous(
    limits = c(0, 1.02),
    breaks = c(0, 0.25, 0.50, 0.75, 1.00),
    labels = percent_format(accuracy = 1),
    expand = expansion(mult = c(0, 0))
  ) +
  scale_fill_manual(
    values = c(
      "Persistent inconclusive resolved negative by lab" = "#5B9BD5",
      "Resolved negative on retest" = "#A8D08D"
    ),
    breaks = c(
      "Persistent inconclusive resolved negative by lab",
      "Resolved negative on retest"
    )
  ) +
  labs(
    title = str_wrap("Adjustment factor (probability of true negative resolution) by age group", 62),
    subtitle = "Components: retesting resolution + lab-adjudicated negative resolution",
    x = "Age group",
    y = "Probability",
    fill = NULL
  ) +
  coord_cartesian(clip = "off") +
  review_theme() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

save_plot(p_adj_age, "plot_adjustment_factor_by_age", 12, 7)

# =============================================================================
# 9) Facility correlation
# =============================================================================

expected_fac_total <- hts_retest %>%
  filter(current_outcome == "Persistent inconclusive") %>%
  filter(as.character(visitquart) >= "2023Q1") %>%
  group_by(linking) %>%
  summarise(expected_total = n(), .groups = "drop")

processed_fac_total <- lab_clean_2023 %>%
  group_by(linking) %>%
  summarise(processed_total = n(), .groups = "drop")

facility_comp_total <- full_join(expected_fac_total, processed_fac_total, by = "linking") %>%
  replace_na(list(expected_total = 0, processed_total = 0)) %>%
  filter(expected_total > 0 | processed_total > 0)

if (
  nrow(facility_comp_total) > 1 &&
  sd(facility_comp_total$expected_total, na.rm = TRUE) > 0 &&
  sd(facility_comp_total$processed_total, na.rm = TRUE) > 0
) {
  cor_coef_total <- cor(
    facility_comp_total$expected_total,
    facility_comp_total$processed_total,
    use = "complete.obs"
  )
} else {
  cor_coef_total <- NA_real_
}

cor_text <- ifelse(
  is.na(cor_coef_total),
  "r not estimable",
  paste0("r = ", round(cor_coef_total, 2))
)

max_axis <- max(c(facility_comp_total$expected_total, facility_comp_total$processed_total), na.rm = TRUE)
if (!is.finite(max_axis) || max_axis == 0) max_axis <- 1

p_corr_total <- ggplot(facility_comp_total, aes(x = expected_total, y = processed_total)) +
  geom_point(alpha = 0.7, color = "#4C78A8", size = 2.5) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey40") +
  geom_smooth(method = "lm", se = FALSE, color = "#1F4E79", linewidth = 1) +
  coord_fixed() +
  scale_x_continuous(
    limits = c(0, max_axis),
    labels = comma_format(),
    expand = expansion(mult = c(0, 0.02))
  ) +
  scale_y_continuous(
    limits = c(0, max_axis),
    labels = comma_format(),
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(
    title = str_wrap(
      "Facility-level comparison of expected persistent inconclusive samples versus lab samples processed",
      width = 52
    ),
    subtitle = paste0("Each point represents one facility | Post-2023Q1 | ", cor_text),
    x = "Expected persistent inconclusive samples (HTS)",
    y = "Samples processed in lab"
  ) +
  review_theme() +
  theme(
    plot.title = element_text(face = "bold", size = 18, lineheight = 1.0),
    plot.subtitle = element_text(size = 14, lineheight = 1.0),
    legend.position = "none",
    plot.margin = margin(14, 30, 14, 14)
  )

save_plot(p_corr_total, "plot_expected_vs_processed_correlation_totals", 11, 7.5)

facility_ratio_total <- facility_comp_total %>%
  filter(expected_total > 0) %>%
  mutate(processing_ratio = processed_total / expected_total) %>%
  filter(is.finite(processing_ratio))

ratio_trim_cut <- quantile(facility_ratio_total$processing_ratio, 0.99, na.rm = TRUE)

facility_ratio_trim <- facility_ratio_total %>%
  filter(processing_ratio <= ratio_trim_cut)

p_ratio_hist <- ggplot(facility_ratio_trim, aes(x = processing_ratio)) +
  geom_histogram(binwidth = 0.1, color = "black", fill = "#4C78A8") +
  labs(
    title = str_wrap("Distribution of facility processing ratios", 60),
    subtitle = paste0("Trimmed at 99th percentile ≤ ", round(ratio_trim_cut, 2)),
    x = "Processing ratio (processed / expected)",
    y = "Frequency"
  ) +
  review_theme()

save_plot(p_ratio_hist, "plot_processing_ratio_histogram_totals", 9, 6)

p_ratio_box <- ggplot(facility_ratio_trim, aes(y = processing_ratio)) +
  geom_boxplot(fill = "#4C78A8") +
  labs(
    title = "Facility processing ratios",
    subtitle = "Processed / expected (trimmed)",
    y = "Processing ratio"
  ) +
  review_theme()

save_plot(p_ratio_box, "plot_processing_ratio_boxplot_totals", 6, 6)

# =============================================================================
# 10) Optional simple statistical tests
# =============================================================================

sex_resolution_table <- hts_retest %>%
  filter(!is.na(sex_std), current_outcome %in% c("Resolved negative", "Persistent inconclusive")) %>%
  count(sex_std, current_outcome) %>%
  pivot_wider(names_from = current_outcome, values_from = n, values_fill = 0)

sex_test_matrix <- sex_resolution_table %>%
  select(`Resolved negative`, `Persistent inconclusive`) %>%
  as.matrix()

sex_chisq <- chisq.test(sex_test_matrix)

age_resolution_table <- hts_retest %>%
  filter(!is.na(age_group), current_outcome %in% c("Resolved negative", "Persistent inconclusive")) %>%
  count(age_group, current_outcome) %>%
  pivot_wider(names_from = current_outcome, values_from = n, values_fill = 0)

age_test_matrix <- age_resolution_table %>%
  select(`Resolved negative`, `Persistent inconclusive`) %>%
  as.matrix()

age_chisq <- chisq.test(age_test_matrix)

stats_summary <- tibble(
  comparison = c("Sex", "Age group"),
  test = "Chi-square test of HTS retesting outcomes",
  p_value = c(sex_chisq$p.value, age_chisq$p.value)
)

write_csv(stats_summary, file.path(output_dir, "adjustment_factor_group_comparisons.csv"))

# =============================================================================
# 11) Export tables to Word document
# =============================================================================

adj_final_word <- adj_final %>%
  mutate(
    neg_prop = percent(neg_prop, accuracy = 0.1),
    pos_prop = percent(pos_prop, accuracy = 0.1),
    inc_prop = percent(inc_prop, accuracy = 0.1),
    lab_neg_prop = percent(lab_neg_prop, accuracy = 0.1),
    lab_pos_prop = percent(lab_pos_prop, accuracy = 0.1),
    lab_component = percent(lab_component, accuracy = 0.1),
    adjustment_factor = percent(adjustment_factor, accuracy = 0.1)
  )

stats_summary_word <- stats_summary %>%
  mutate(p_value = format.pval(p_value, digits = 3, eps = 0.001))

ft_hts <- flextable(hts_resolution %>% mutate(prop = percent(prop, accuracy = 0.1))) %>% autofit()
ft_lab <- flextable(lab_confirmation %>% mutate(prop = percent(prop, accuracy = 0.1))) %>% autofit()
ft_explain <- flextable(adj_explain_fmt) %>% autofit()
ft_adj <- flextable(adj_final_word) %>% autofit()
ft_stats <- flextable(stats_summary_word) %>% autofit()

doc <- read_docx() %>%
  body_add_par("Adjustment Factor Derivation", style = "heading 1") %>%
  body_add_par(
    paste0("HTS retest window: ", window_label, " | Lab restricted to 2023Q1+"),
    style = "Normal"
  ) %>%
  body_add_par("1) HTS Retesting Cohort Resolution Outcomes", style = "heading 2") %>%
  body_add_flextable(ft_hts) %>%
  body_add_par("2) Lab Confirmation Outcomes (2023Q1+)", style = "heading 2") %>%
  body_add_flextable(ft_lab) %>%
  body_add_par("3) Adjustment Factor Explanation", style = "heading 2") %>%
  body_add_flextable(ft_explain) %>%
  body_add_par("4) Adjustment Factor Estimates (Overall, by Sex, by Age Group)", style = "heading 2") %>%
  body_add_flextable(ft_adj) %>%
  body_add_par("5) Group Comparisons", style = "heading 2") %>%
  body_add_flextable(ft_stats) %>%
  body_add_par(
    paste0("Facility-level correlation (totals): ", cor_text),
    style = "Normal"
  )

print(doc, target = file.path(output_dir, "adjustment_factor_tables_v2_6.docx"))

message("✅ Word document saved: adjustment_factor_tables_v2_6.docx")
message("✅✅ Reviewer-fixed pipeline complete. Outputs saved to: ", output_dir)

# =============================================================================
# Appendix figure S5 (revised 25 Nov 2026): proportion of T1+/T2+/T3- results estimated to be HIV-negative
# (the adjustment factor), overall, by sex and by age group, split into its two components:
#   HIV-negative on retesting  +  still inconclusive x HIV-negative at the reference laboratory.
# Uses adjustment_factor_results.csv saved above.
# =============================================================================
r <- read.csv(file.path(output_dir, "adjustment_factor_results.csv"), stringsAsFactors = FALSE)
r$label <- ifelse(r$group == "Overall", "All", ifelse(r$group == "By sex", r$sex_std, gsub("-", "–", r$age_group)))
r$panel <- factor(ifelse(r$group == "By age group", "Age group (years)", ifelse(r$group == "By sex", "Sex", "Overall")),
                  c("Overall", "Sex", "Age group (years)"))
r$xlab <- sprintf("%s\n%s\n%s", r$label, prettyNum(r$n_hts, big.mark = ","), prettyNum(r$n_lab, big.mark = ","))
r$xlab <- factor(r$xlab, r$xlab)
long <- rbind(
  data.frame(xlab = r$xlab, panel = r$panel, part = "HIV-negative on retesting", v = r$neg_prop),
  data.frame(xlab = r$xlab, panel = r$panel, part = "Still inconclusive, then HIV-negative at the reference laboratory", v = r$lab_component))
long$part <- factor(long$part, rev(unique(long$part)))
stopifnot(all(abs(r$neg_prop + r$lab_component - r$adjustment_factor) < 1e-9))

# row labels for the two lines of numbers under each bar (drawn left of the first panel, outside the plot area)
rowlab <- data.frame(panel = factor("Overall", levels(r$panel)), x = 0.3, y = c(-0.075, -0.118),
                     lab = c("Clients retested, n", "Laboratory samples, n"))

p <- ggplot(long, aes(xlab, v, fill = part)) +
  geom_col(width = 0.72) +
  geom_text(data = rowlab, aes(x, y, label = lab), inherit.aes = FALSE, hjust = 1, size = 11.5 / .pt) +
  coord_cartesian(ylim = c(0, 1), clip = "off") +
  geom_text(data = r, aes(xlab, adjustment_factor, label = sprintf("%.1f%%", 100 * adjustment_factor)), inherit.aes = FALSE,
            vjust = -0.5, fontface = "bold", size = 4.6) +
  geom_text(data = long[long$part == "HIV-negative on retesting", ], aes(xlab, v / 2, label = sprintf("%.0f%%", 100 * v)),
            colour = "white", size = 3.8) +
  facet_grid(. ~ panel, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = c("HIV-negative on retesting" = "#2F5F8A", "Still inconclusive, then HIV-negative at the reference laboratory" = "#9DB9D5"),
                    breaks = c("HIV-negative on retesting", "Still inconclusive, then HIV-negative at the reference laboratory"), name = NULL) +
  scale_y_continuous(breaks = seq(0, 1, .25), labels = percent, expand = c(0, 0)) +
  # sample sizes are explained in the figure legend in the supplement
  labs(x = NULL, y = "Estimated proportion HIV-negative") +
  theme_classic(base_size = 15) +
  theme(legend.position = "top", legend.justification = "left", legend.text = element_text(size = 13),
        strip.background = element_blank(), strip.text = element_text(face = "bold", size = 14),
        axis.text.x = element_text(size = 11.5, colour = "black", lineheight = 1.05), axis.text.y = element_text(colour = "black"),
        plot.caption = element_text(hjust = 0, size = 11.5, colour = "grey30"), panel.spacing = unit(14, "pt"),
        plot.margin = margin(6, 6, 6, 70))
ggsave(file.path(OUT, "figure_S5_adjustment_by_group.png"), p, width = 2500 / 227, height = 1477 / 227, dpi = 227, bg = "white")
print(r[, c("label", "n_hts", "neg_prop", "inc_prop", "n_lab", "lab_neg_prop", "adjustment_factor")], digits = 3)
cat("lab n by age sums to", sum(r$n_lab[r$group == "By age group"]), "of", r$n_lab[r$group == "Overall"], "\n")
