# ==================================================================================================
# Comparative performance, implementation fidelity, and costs of the WHO three-test HIV testing
# strategy in Malawi: a national retrospective programme evaluation
#
# Script:   06_table2_regression.R
# Purpose:  Bayesian logistic regression (INLA) with a facility random intercept: factors
#           associated with a potential false-positive classification
# In paper: Table 2; appendix S1.1 and table S3; Discussion (retesting within 1-2 weeks)
# Input:    Data/processed/hts_final_analytic.rds (restricted; see README.md)
# Output:   output/06_table2_regression/ (table2_or.csv, table2_model_parameters.csv,
#           missing_in_model_population.csv, missing_by_covariate.csv,
#           previous_result_by_time_since_last_test.csv, complete_case_check.csv)
# Note:     The complete-case check is cited in the response to Reviewer 6, comment 4
# Author:   Tiwonge Chimpandule
# Updated:  7 December 2026 (revised manuscript)
# R:        4.6.1
# ==================================================================================================
here::i_am("scripts/06_table2_regression.R")
OUT <- here::here("output", "06_table2_regression"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# Revised Table 2 (co-author review, 25 Nov 2026): replaces the multiple imputation used before peer review.
#  Primary model: previously tested clients with time since last test not recorded form their own category
#  ("Previously tested, time not recorded"); never-tested clients are a separate category; encounters with
#  missing sex or age (0.05% each, no potential false-positive results) are excluded (complete case).
#  Crude and adjusted models are fitted to the same encounters.
#  ORs are posterior medians with 2.5% and 97.5% posterior quantiles.
suppressMessages({library(dplyr); library(INLA)})
proj <- here::here()
outdir <- OUT; dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
hts <- readRDS(file.path(proj, "Data", "processed", "hts_final_analytic.rds"))

over6 <- c("(6-12] months", "(1-2] years", "(2-3] years", "(3-4] years", "(4-5] years", "5+ years")
obs_levels <- c(">6 months", "same day", "(1-6] days", "(1-2] weeks", "(2-3] weeks", "(3-4] weeks",
                "(1-2] months", "(3-6] months")
d <- hts %>%
  filter(pathway %in% c("1", "4", "5", "6")) %>%
  transmute(
    facility = htidhamisid,
    event = as.integer(htitestone == "Pos" & htctesttwo == "Pos" & htctestthree == "Neg"),
    sex = ifelse(is.na(sex), NA, ifelse(sex == "F", "Female", "Male")),
    age = as.character(visitage_5),
    mode = as.character(accmode),
    arv = as.character(lastarv),
    never = lasthivtest %in% "Nev.",
    tc = as.character(lasthivtesttimecat),
    time_obs = case_when(tc %in% over6 ~ ">6 months", tc %in% obs_levels[-1] ~ tc,
                         tc == "(2-3] months" ~ "(2-3] months", TRUE ~ NA_character_)
  ) %>%
  mutate(time = case_when(never & is.na(time_obs) ~ "Never tested",
                          is.na(time_obs) ~ "Previously tested, time not recorded", TRUE ~ time_obs))
# ---- missing values by covariate (appendix S1.1 and table S3; Reviewer 6, comment 4) ---------------
miss_all <- tibble(
  variable = c("Sex", "Age", "Access mode", "ARV-use history", "Previous HIV test result (raw)",
               "Time since last test (days, raw)", "Time since last test (category)"),
  n_missing = c(sum(is.na(hts$sex)), sum(is.na(hts$visitage_5)), sum(is.na(hts$accmode)),
                sum(is.na(hts$lastarv)), sum(is.na(hts$lasthivtest)),
                sum(is.na(hts$lasthivtestdays)), sum(is.na(hts$lasthivtesttimecat)))
) %>% mutate(pct = round(100 * n_missing / nrow(hts), 3))
print(miss_all)
write.csv(miss_all, file.path(outdir, "missing_by_covariate.csv"), row.names = FALSE)
lasttest_by_time <- hts %>% count(lasthivtest, lasthivtesttimecat) %>% arrange(lasthivtest, lasthivtesttimecat)
write.csv(lasttest_by_time, file.path(outdir, "previous_test_by_time_category.csv"), row.names = FALSE)

# ---- previous result of recent retesters (Discussion; Reviewer 2) -------------------------------------
# Explains the association with retesting within 1-2 weeks: clients returning after an inconclusive result.
prev_by_time <- hts %>% filter(pathway %in% c("1", "4", "5", "6")) %>%
  mutate(fp = as.integer(htitestone == "Pos" & htctesttwo == "Pos" & htctestthree == "Neg"),
         timecat = as.character(lasthivtesttimecat)) %>%
  group_by(timecat, lasthivtest) %>%
  summarise(n = n(), fp = sum(fp), .groups = "drop") %>%
  group_by(timecat) %>% mutate(pct_of_cat = round(100 * n / sum(n), 1), fp_share = round(100 * fp / sum(fp), 1)) %>%
  ungroup()
print(prev_by_time %>% filter(timecat %in% c("same day", "(1-6] days", "(1-2] weeks", "(2-3] weeks", "(3-4] weeks")), n = 60)
write.csv(prev_by_time, file.path(outdir, "previous_result_by_time_since_last_test.csv"), row.names = FALSE)

rm(hts); invisible(gc())

# missing values in the model population (non-positive encounters)
miss <- d %>% summarise(n = n(), events = sum(event),
  sex_missing = sum(is.na(sex)), sex_missing_events = sum(event[is.na(sex)]),
  age_missing = sum(is.na(age)), age_missing_events = sum(event[is.na(age)]),
  either_missing = sum(is.na(sex) | is.na(age)), either_missing_events = sum(event[is.na(sex) | is.na(age)]),
  time_nr = sum(time == "Previously tested, time not recorded"), time_nr_events = sum(event[time == "Previously tested, time not recorded"]))
print(t(miss))
write.csv(miss, file.path(outdir, "missing_in_model_population.csv"), row.names = FALSE)

refs <- c(sex = "Male", age = "25-49", mode = "PITC", time = ">6 months", arv = "none")
fit_model <- function(dd, covs, label) {
  agg <- dd %>% group_by(across(all_of(c("facility", covs)))) %>%
    summarise(events = sum(event), n = n(), .groups = "drop") %>%
    mutate(facility_id = as.integer(factor(facility)))
  for (v in covs) agg[[v]] <- relevel(factor(agg[[v]]), ref = refs[[v]])
  f <- inla(as.formula(paste("events ~", paste(covs, collapse = " + "), "+ f(facility_id, model = 'iid')")),
            family = "binomial", Ntrials = n, data = agg)
  s <- f$summary.fixed[-1, ]
  out <- tibble(model = label, term = rownames(s), or = exp(s$`0.5quant`), lo = exp(s$`0.025quant`), hi = exp(s$`0.975quant`),
                n = sum(agg$n), events = sum(agg$events))
  attr(out, "fit") <- f          # kept for the model parameters of table 2
  out
}
all_covs <- c("sex", "age", "mode", "time", "arv")
fmt <- function(x) x %>% mutate(OR = sprintf("%.2f (%.2f-%.2f)", or, lo, hi))

# ---- primary (table 2) ---------------------------------------------------------------------
dp <- d %>% filter(!is.na(sex), !is.na(age))
adj <- fit_model(dp, all_covs, "adjusted")
crude <- bind_rows(lapply(all_covs, function(v) fit_model(dp, v, "crude")))
t2 <- bind_rows(adj, crude) %>% fmt() %>% dplyr::select(model, term, OR) %>%
  tidyr::pivot_wider(names_from = model, values_from = OR) %>% dplyr::select(term, crude, adjusted)
cat("\nTable 2 model: n =", adj$n[1], "events =", adj$events[1], "\n"); print(as.data.frame(t2), right = FALSE)
write.csv(t2, file.path(outdir, "table2_or.csv"), row.names = FALSE)

# ---- model parameters of the adjusted model (last rows of table 2) ---------------------------
# Intercept: log-odds of a potential false-positive classification in the reference categories at a facility
# with a random effect of zero. SD of the facility random intercept (log-odds scale) = 1/sqrt(precision); its
# quantiles are those of the precision, transformed (the order reverses).
fa <- attr(adj, "fit")
b0 <- unlist(fa$summary.fixed["(Intercept)", c("0.5quant", "0.025quant", "0.975quant")])
sd_re <- 1 / sqrt(unlist(fa$summary.hyperpar[1, c("0.5quant", "0.975quant", "0.025quant")]))
params <- data.frame(parameter = c("Intercept, log-odds", "SD of facility random intercept"),
                     adjusted = c(sprintf("%.2f (%.2f to %.2f)", b0[1], b0[2], b0[3]),
                                  sprintf("%.2f (%.2f-%.2f)", sd_re[1], sd_re[2], sd_re[3])))
print(params, right = FALSE)
write.csv(params, file.path(outdir, "table2_model_parameters.csv"), row.names = FALSE)

# ---- complete-case check (response to Reviewer 6, comment 4) ------------------------------------
# Adjusted model refitted without previously tested clients whose time since the last test was not recorded,
# to check that keeping them as a separate category does not bias the estimates (e.g. OR 39.30 vs 39.33
# for a last test 1-2 weeks earlier).
cc <- fit_model(dp %>% filter(time != "Previously tested, time not recorded"), all_covs, "complete case")
cc_check <- bind_rows(adj %>% mutate(model = "primary"), cc) %>% fmt() %>% dplyr::select(model, term, OR) %>%
  tidyr::pivot_wider(names_from = model, values_from = OR)
print(as.data.frame(cc_check), right = FALSE)
print(bind_rows(adj %>% mutate(model = "primary"), cc) %>% distinct(model, n, events))
write.csv(cc_check, file.path(outdir, "complete_case_check.csv"), row.names = FALSE)
