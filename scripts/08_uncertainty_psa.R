# ==================================================================================================
# Comparative performance, implementation fidelity, and costs of the WHO three-test HIV testing
# strategy in Malawi: a national retrospective programme evaluation
#
# Script:   08_uncertainty_psa.R
# Purpose:  Uncertainty in the adjustment factor; scenario analyses; probabilistic sensitivity
#           analysis; verification-before-ART and duration scenarios
# In paper: Appendix table S4 (scenarios), S5.8 and table S10 (probabilistic sensitivity
#           analysis), table S11 (verification and duration); uncertainty intervals in table 3
# Input:    Data/processed/hts_final_analytic.rds (restricted; see README.md)
# Output:   output/08_uncertainty_psa/
# Note:     Section B (double-counting scenarios) was removed on 7 Dec 2026; see CHANGES_TO_SCRIPTS.txt
# Author:   Tiwonge Chimpandule
# Updated:  7 December 2026 (revised manuscript)
# R:        4.6.1
# ==================================================================================================
here::i_am("scripts/08_uncertainty_psa.R")
OUT <- here::here("output", "08_uncertainty_psa"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# Reviewer-driven uncertainty analyses (R5.8, R6.3, R6.5, R6.7, R6.8, R5.7).
# Costing logic mirrors 07_costs.R (kit counts from data; commodity cost on all kits
# incl. wastage; non-kit cost per incremental client-use step; ART 78.02/yr in 2025 US$, 30 y, 3%).
suppressMessages({library(dplyr); library(arrow); library(tidyr)})
set.seed(20261030)
# Inflation of 2017 US$ non-commodity inputs (Vyas 2020) to 2025 US$ (Reviewer 7, comment 3)
# US GDP implicit price deflator, World Bank NY.GDP.DEFL.ZS (2020=100): 2017 94.8970, 2025 122.3616
infl_2017_2025 <- 122.361624831936 / 94.8969980783401
nonkit_2025 <- 2.85 * (1 - 0.314) * infl_2017_2025
art_2025 <- 40.33 + 14.76 + (10.79 + 4.06 + 1.77 + 1.16) * infl_2017_2025
proj <- here::here()
fin <- readRDS(file.path(proj, "Data", "processed", "hts_final_analytic.rds"))
blank <- function(x) is.na(x) | trimws(as.character(x)) == ""

# ---- Aggregate inputs from data --------------------------------------------------------
k <- fin %>% summarise(
  N = n(),
  t1_3 = sum(!blank(htitestone)) + sum(!blank(htctestonerepeat)),
  t2_3 = sum(!blank(htctesttwo)),
  t3_3 = sum(!blank(htctestthree)),
  t1pos = sum(htitestone == "Pos", na.rm = TRUE),
  disc = sum(htitestone == "Pos" & htctesttwo == "Neg", na.rm = TRUE),
  fp = sum(htitestone == "Pos" & htctesttwo == "Pos" & htctestthree == "Neg", na.rm = TRUE),
  pos2 = sum(htitestone == "Pos" & htctesttwo == "Pos", na.rm = TRUE)
)
print(k)
nonpos <- k$N - sum(fin$pathway == "2")

cost_model <- function(af = 0.825, fp = k$fp, w_mult = 1, still = 0.40,
                       c1 = 0.80, c2 = 1.60, c3 = 0.80, nonkit = nonkit_2025,
                       art = art_2025, horizon = 30, r = 0.03, art_frac = 1,
                       verif_cost_2test = 0) {
  w1 <- 0.04 * w_mult; w23 <- min(0.43 * w_mult, 0.95)
  t1_2 <- k$N + k$disc * (1 + still); t2_2 <- k$t1pos + k$disc * (1 + still)
  comm2 <- t1_2 * (1 + w1) * c1 + t2_2 * (1 + w23) * c2
  comm3 <- k$t1_3 * (1 + w1) * c1 + k$t2_3 * (1 + w23) * c2 + k$t3_3 * (1 + w23) * c3
  steps <- max((k$t1_3 + k$t2_3 + k$t3_3) - (t1_2 + t2_2), 0)
  inc <- comm3 - comm2 + steps * nonkit - verif_cost_2test
  averted <- fp * af
  annuity <- if (r > 0) (1 - (1 + r)^-horizon) / r else horizon
  annual_avoided <- averted * art * art_frac
  art_avoided <- annual_avoided * annuity
  t_disc <- if (inc <= 0) 0 else if (r > 0 && inc * r / annual_avoided < 1)
    log(1 / (1 - inc * r / annual_avoided)) / log(1 + r) else Inf
  tibble(incremental_cost = inc, averted = averted, cost_per_averted = inc / averted,
         art_avoided = art_avoided, net_saving = art_avoided - inc,
         years_undisc = inc / annual_avoided, years_disc = t_disc)
}
cat(sprintf("nonkit %.4f  art %.4f  factor %.5f\n", nonkit_2025, art_2025, infl_2017_2025))
cat("\n== Base case (should match Table 3: 469,915 / 997 / 471 / 1,424,606 / 7.30) ==\n")
base <- cost_model(); print(base)

# ---- A. Adjustment factor uncertainty (R5.8, R6.5, R6.7) --------------------------------
hts <- c(neg = 1055, pos = 365, inc = 1066, other = 1); lab <- c(neg = 1049, pos = 72)
rdir <- function(n, a) { g <- matrix(rgamma(n * length(a), a), ncol = length(a), byrow = TRUE); g / rowSums(g) }
B <- 10000
p <- rdir(B, hts + 0.5); q <- rbeta(B, lab["neg"] + 0.5, lab["pos"] + 0.5)
af_draw <- p[, 1] + p[, 3] * q
qs <- function(x) quantile(x, c(0.5, 0.025, 0.975))
af_ui <- qs(af_draw)
averted_draw <- k$fp * af_draw
cat("\n== A. Adjustment factor ==\n")
cat(sprintf("Point 0.825 (data 0.8253); 95%% UI %.3f-%.3f\n", af_ui[2], af_ui[3]))
cat(sprintf("FP averted %.0f (95%% UI %.0f-%.0f)\n", k$fp * 0.825, qs(averted_draw)[2], qs(averted_draw)[3]))
# combined interval: binomial variation in the T1+/T2+/T3- count as well as the factor, so the
# count and the rate per 100,000 carry the same uncertainty
fp_draw <- rbinom(B, nonpos, k$fp / nonpos)
averted_comb <- fp_draw * af_draw
cat(sprintf("FP averted, count and factor uncertainty: %.0f (95%% UI %.0f-%.0f)\n",
            k$fp * 0.825, qs(averted_comb)[2], qs(averted_comb)[3]))
per100k_draw <- 1e5 * averted_comb / nonpos
cat(sprintf("Per 100,000 non-positives %.1f (95%% UI %.1f-%.1f)  [reported 10.3 (9.7-10.9) ignores factor uncertainty]\n",
            1e5 * k$fp * 0.825 / nonpos, qs(per100k_draw)[2], qs(per100k_draw)[3]))

lab_lo <- binom.test(1049, 1121)$conf.int[1]
scen <- tribble(
  ~scenario, ~af,
  "Base case", 0.825,
  "All persistent inconclusives ultimately HIV-positive (lower bound)", 1055 / 2487,
  "All persistent inconclusives ultimately HIV-negative (upper bound)", (1055 + 1066) / 2487,
  "Lab HIV-negative proportion at lower 95% CI", 1055 / 2487 + 1066 / 2487 * lab_lo,
  "Non-returners have half the HIV-negative probability of returners", 0.825 / 2 + 0.825 / 2 * 0.5,
  "Factor at lower 95% UI", unname(af_ui[2]),
  "Factor at upper 95% UI", unname(af_ui[3])
)
scen_out <- bind_cols(scen, bind_rows(lapply(scen$af, function(a) cost_model(af = a))))
cat("\nScenario analyses on the adjustment factor:\n"); print(scen_out %>% mutate(across(where(is.numeric), ~ round(.x, 3))), width = 200)

# (Section B, encounter-level double-counting scenarios, was removed: repeat encounters are treated as
# a limitation in the Discussion only.)

# ---- C. Verification before ART and duration of unnecessary ART (R5.7, R6.8) -----------
grid <- expand_grid(detected = c(0, 0.25, 0.5, 0.75, 0.9), years = c(1, 5, 10, 30)) %>%
  rowwise() %>%
  mutate(res = list(cost_model(art_frac = 1 - detected, horizon = years))) %>%
  unnest(res) %>% ungroup()
cat("\n== C. Proportion of false positives corrected at verification before ART x years of unnecessary ART ==\n")
print(grid %>% select(detected, years, art_avoided, net_saving, years_disc) %>% mutate(across(where(is.numeric), ~ round(.x, 2))), n = 40)
# Two-test with verification retest of every new positive before ART (T1+T2 kits + non-kit step x2)
verif_cost <- k$pos2 * ((0.80 * 1.04 + 1.60 * 1.43) + 2 * nonkit_2025)
cat(sprintf("\nCost of verification retesting all %s two-test positives before ART: US$%s\n",
            format(k$pos2, big.mark = ","), format(round(verif_cost), big.mark = ",")))

# ---- D. Probabilistic sensitivity analysis (R6.3) --------------------------------------
gamma_mean <- function(n, m, cv) rgamma(n, shape = 1 / cv^2, scale = m * cv^2)
n_psa <- B   # same 10,000 factor and count draws as section A (was 5,000 in an earlier draft)
draws <- tibble(
  af = af_draw[seq_len(n_psa)],
  fp = fp_draw[seq_len(n_psa)],
  w_mult = runif(n_psa, 0.8, 1.2),
  still = rbeta(n_psa, 8, 12),                    # mean 0.40, ~0.20-0.62
  c1 = gamma_mean(n_psa, 0.80, 0.10), c2 = gamma_mean(n_psa, 1.60, 0.10), c3 = gamma_mean(n_psa, 0.80, 0.10),
  nonkit = gamma_mean(n_psa, nonkit_2025, 0.25),
  art = gamma_mean(n_psa, art_2025, 0.20),
  horizon = runif(n_psa, 20, 40),
  r = runif(n_psa, 0, 0.05)
)
psa <- bind_rows(lapply(seq_len(n_psa), function(i) do.call(cost_model, as.list(draws[i, ]))))
summ <- psa %>% summarise(across(c(incremental_cost, averted, cost_per_averted, art_avoided, net_saving, years_disc),
                                 list(median = median, lo = ~ quantile(.x, 0.025), hi = ~ quantile(.x, 0.975))))
cat("\n== D. PSA (", n_psa, "draws) ==\n")
print(t(round(summ, 2)))
cat(sprintf("Probability net saving > 0: %.3f\n", mean(psa$net_saving > 0)))
write.csv(bind_cols(draws, psa), file.path(OUT, "psa_draws.csv"), row.names = FALSE)
write.csv(scen_out, file.path(OUT, "adjustment_factor_scenarios.csv"), row.names = FALSE)
write.csv(grid, file.path(OUT, "verification_duration_grid.csv"), row.names = FALSE)
