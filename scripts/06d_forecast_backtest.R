###############################################################################
# 06d_forecast_backtest.R
# Tier 1.2: Out-of-sample backtest of the hierarchical Bayesian forecast.
#
# Design:
#   1) Leave-one-year-out (LOYO) cross-validation across years 2015-2024.
#      For each held-out year y, fit on all other years and posterior-predict y.
#      This is the cleanest validation: the model is required to predict an
#      unseen year given all neighbouring years, exactly the process used for
#      the 2025-2029 forecast (which extrapolates from 2024).
#
#   2) Pure-extrapolation backtest: train on 2010-2017 (entirely pre-2022),
#      predict 2018-2021 (still pre-2022) — validates the trend extrapolation
#      mechanism without confounding from the MIC redefinition.
#
# Note on why a 2010-2019 -> 2020-2024 backtest is INVALID for this model:
#   The training set has post2022 = 0 throughout, so the post2022 fixed
#   effect coefficient is unidentified and the MIC redefinition shift cannot
#   be predicted. An earlier version of this script attempted that backtest
#   and produced a +7 pp bias driven entirely by missing the redefinition.
#
# Metrics reported:
#   - Continuous Ranked Probability Score (CRPS) by jurisdiction-year
#   - Empirical coverage of nominal 50%, 80%, 95% credible intervals
#   - Bias and Mean Absolute Error
#   - Calibration plot: predicted P(>3%) vs empirical frequency
#
# Outputs:
#   outputs/tables/forecast_backtest_metrics.csv
#   outputs/tables/forecast_backtest_loyo_predictions.csv
#   outputs/tables/forecast_backtest_extrap_predictions.csv
#   outputs/tables/forecast_backtest_coverage_by_horizon.csv (extrapolation only)
#   outputs/figures/fig_supp_forecast_calibration.png
#   outputs/figures/fig_supp_forecast_coverage.png
###############################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(INLA)
  library(patchwork)
})

cat("=== 06d: Out-of-sample forecast backtest (revised) ===\n\n")

set.seed(42)
N_POST <- 1000
THRESHOLDS_PCT <- c(0.5, 1, 2, 3, 5)

panel <- read_csv("data/processed/panel_jurisdiction_year.csv",
                  show_col_types = FALSE) %>%
  arrange(jurisdiction, year) %>%
  mutate(
    post2022 = as.integer(year >= 2022),
    ceftriaxone_ds_n = round(ceftriaxone_ds_n),
    isolates_tested = round(isolates_tested)
  )

jurisdictions <- sort(unique(panel$jurisdiction))

prior_iid_int <- list(prec = list(prior = "pc.prec", param = c(2, 0.05)))
prior_rw1     <- list(prec = list(prior = "pc.prec", param = c(1, 0.05)))

fit_one <- function(train_panel, eval_panel) {
  yr_min <- min(c(train_panel$year, eval_panel$year))
  eval_scaffold <- eval_panel %>%
    mutate(
      y_observed = ceftriaxone_ds_n,
      n_observed = isolates_tested,
      ceftriaxone_ds_n = NA_integer_,
      isolates_tested = NA_integer_
    )
  data_inla <- bind_rows(
    train_panel %>% mutate(y_observed = NA_integer_,
                           n_observed = NA_integer_),
    eval_scaffold
  ) %>%
    mutate(
      jur_int = jurisdiction_id,
      yr_factor = year - yr_min + 1,
      isolates_for_inla = if_else(is.na(isolates_tested), 1L, isolates_tested)
    )

  fit <- inla(
    ceftriaxone_ds_n ~ 1 + post2022 +
      f(jur_int, model = "iid", hyper = prior_iid_int) +
      f(yr_factor, model = "rw1", hyper = prior_rw1,
        constr = TRUE, scale.model = TRUE),
    family = "binomial", Ntrials = isolates_for_inla, data = data_inla,
    control.predictor = list(link = 1, compute = TRUE),
    control.compute = list(config = TRUE),
    control.fixed = list(mean = 0, prec = 0.1,
                         mean.intercept = 0, prec.intercept = 0.1),
    verbose = FALSE
  )
  list(fit = fit, data_inla = data_inla)
}

draw_eval <- function(out, n_post = N_POST) {
  ps <- inla.posterior.sample(n_post, out$fit, seed = 42L)
  eval_idx <- which(is.na(out$data_inla$ceftriaxone_ds_n))
  pred_names <- paste0("Predictor:", eval_idx)
  post_logit <- vapply(ps, function(s) s$latent[pred_names, 1],
                       numeric(length(eval_idx)))
  post_pct <- plogis(post_logit) * 100

  res <- out$data_inla[eval_idx, c("jurisdiction", "year",
                                    "y_observed", "n_observed")] %>%
    mutate(
      observed_pct = y_observed / n_observed * 100,
      mean_pct     = rowMeans(post_pct),
      median_pct   = apply(post_pct, 1, median),
      lo50         = apply(post_pct, 1, quantile, 0.25),
      hi50         = apply(post_pct, 1, quantile, 0.75),
      lo80         = apply(post_pct, 1, quantile, 0.10),
      hi80         = apply(post_pct, 1, quantile, 0.90),
      lo95         = apply(post_pct, 1, quantile, 0.025),
      hi95         = apply(post_pct, 1, quantile, 0.975)
    )

  res$crps <- vapply(seq_len(nrow(res)), function(i) {
    samples <- post_pct[i, ]
    obs <- res$observed_pct[i]
    if (is.na(obs)) return(NA_real_)
    term1 <- mean(abs(samples - obs))
    term2 <- 0.5 * mean(abs(outer(samples, samples, "-")))
    term1 - term2
  }, numeric(1))

  res <- res %>%
    mutate(
      cover50 = observed_pct >= lo50 & observed_pct <= hi50,
      cover80 = observed_pct >= lo80 & observed_pct <= hi80,
      cover95 = observed_pct >= lo95 & observed_pct <= hi95
    )

  exceed <- map_dfr(THRESHOLDS_PCT, function(thr) {
    p_pred <- apply(post_pct, 1, function(x) mean(x > thr))
    obs_exceed <- as.integer(res$observed_pct > thr)
    tibble(
      threshold_pct = thr,
      jurisdiction = res$jurisdiction,
      year = res$year,
      p_pred = p_pred,
      observed_exceed = obs_exceed
    )
  })

  list(res = res, exceed = exceed)
}

# =============================================================================
# 1. LEAVE-ONE-YEAR-OUT (2015-2024)
# =============================================================================

cat("--- Backtest 1: leave-one-year-out (2015-2024) ---\n")

loyo_results <- list()
loyo_exceed <- list()

for (yr_out in 2015:2024) {
  cat(sprintf("  Leaving out %d ...\n", yr_out))
  train <- panel %>% filter(year != yr_out)
  eval <- panel %>% filter(year == yr_out)
  out <- fit_one(train, eval)
  draws <- draw_eval(out, n_post = N_POST)
  loyo_results[[as.character(yr_out)]] <- draws$res %>%
    mutate(year_held_out = yr_out)
  loyo_exceed[[as.character(yr_out)]] <- draws$exceed %>%
    mutate(year_held_out = yr_out)
}

loyo_preds <- bind_rows(loyo_results)
loyo_exceed_all <- bind_rows(loyo_exceed)

write_csv(loyo_preds, "outputs/tables/forecast_backtest_loyo_predictions.csv")

# =============================================================================
# 2. EXTRAPOLATION BACKTEST (2010-2017 -> 2018-2021, all pre-2022)
# =============================================================================

cat("\n--- Backtest 2: 2010-2017 -> 2018-2021 (pre-2022 extrapolation) ---\n")

train_extrap <- panel %>% filter(year >= 2010 & year <= 2017)
eval_extrap  <- panel %>% filter(year >= 2018 & year <= 2021)
out_extrap <- fit_one(train_extrap, eval_extrap)
draws_extrap <- draw_eval(out_extrap, n_post = N_POST)
extrap_preds <- draws_extrap$res %>%
  mutate(horizon = year - 2017)

write_csv(extrap_preds,
          "outputs/tables/forecast_backtest_extrap_predictions.csv")

# =============================================================================
# SUMMARY METRICS
# =============================================================================

summarise_set <- function(df, label) {
  df %>%
    summarise(
      backtest = label,
      n_eval = sum(!is.na(observed_pct)),
      mean_crps = mean(crps, na.rm = TRUE),
      mae = mean(abs(mean_pct - observed_pct), na.rm = TRUE),
      bias = mean(mean_pct - observed_pct, na.rm = TRUE),
      cov50 = mean(cover50, na.rm = TRUE),
      cov80 = mean(cover80, na.rm = TRUE),
      cov95 = mean(cover95, na.rm = TRUE)
    )
}

metrics <- bind_rows(
  summarise_set(loyo_preds, "LOYO 2015-2024"),
  summarise_set(loyo_preds %>% filter(year_held_out >= 2022),
                "LOYO post-2022 only (2022-2024)"),
  summarise_set(loyo_preds %>% filter(year_held_out < 2022),
                "LOYO pre-2022 only (2015-2021)"),
  summarise_set(extrap_preds, "Extrapolation 2018-2021 (pre-2022 only)")
)

cat("\n=== Backtest summary metrics ===\n")
print(metrics %>% mutate(across(where(is.numeric), ~round(., 3))))

# Coverage by extrapolation horizon
horizon_cov <- extrap_preds %>%
  group_by(horizon) %>%
  summarise(
    n = n(),
    cov50 = mean(cover50, na.rm = TRUE),
    cov80 = mean(cover80, na.rm = TRUE),
    cov95 = mean(cover95, na.rm = TRUE),
    mean_crps = mean(crps, na.rm = TRUE),
    .groups = "drop"
  )

cat("\n=== Coverage by extrapolation horizon (years ahead) — pre-2022 backtest ===\n")
print(horizon_cov %>% mutate(across(c(starts_with("cov"), mean_crps),
                                     ~round(., 3))))

write_csv(metrics, "outputs/tables/forecast_backtest_metrics.csv")
write_csv(horizon_cov,
          "outputs/tables/forecast_backtest_coverage_by_horizon.csv")
cat("\n  Saved: outputs/tables/forecast_backtest_metrics.csv\n")
cat("  Saved: outputs/tables/forecast_backtest_coverage_by_horizon.csv\n")
cat("  Saved: outputs/tables/forecast_backtest_loyo_predictions.csv\n")
cat("  Saved: outputs/tables/forecast_backtest_extrap_predictions.csv\n")

# =============================================================================
# FIGURES
# =============================================================================

cat("\nGenerating diagnostic figures...\n")

# Calibration: across LOYO results, bin predicted P(>thr) vs observed freq
cal_data <- loyo_exceed_all %>%
  mutate(prob_bin = cut(p_pred, breaks = seq(0, 1, by = 0.1),
                         include.lowest = TRUE)) %>%
  group_by(threshold_pct, prob_bin) %>%
  summarise(
    n = n(),
    mean_pred = mean(p_pred),
    empirical_freq = mean(observed_exceed),
    .groups = "drop"
  ) %>%
  filter(n >= 3)

p_calibration <- ggplot(cal_data,
                        aes(x = mean_pred, y = empirical_freq,
                            colour = factor(threshold_pct))) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              colour = "grey50") +
  geom_point(aes(size = n), alpha = 0.7) +
  scale_colour_brewer(palette = "Set1", name = "Threshold (%)") +
  scale_size_continuous(name = "n bins") +
  scale_x_continuous(limits = c(0, 1)) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(title = "LOYO calibration: predicted vs observed exceedance frequency",
       x = "Mean predicted P(DS > threshold)",
       y = "Empirical frequency of observed exceedance") +
  theme_minimal(base_size = 10) +
  theme(legend.position = "right")

# Coverage by horizon (extrapolation backtest)
horizon_cov_long <- horizon_cov %>%
  pivot_longer(cols = starts_with("cov"),
               names_to = "nominal", values_to = "empirical") %>%
  mutate(nominal_pct = case_when(
    nominal == "cov50" ~ 0.50,
    nominal == "cov80" ~ 0.80,
    nominal == "cov95" ~ 0.95
  ))

p_coverage <- ggplot(horizon_cov_long,
                     aes(x = horizon, y = empirical,
                         colour = factor(nominal_pct))) +
  geom_hline(aes(yintercept = nominal_pct, colour = factor(nominal_pct)),
             linetype = "dashed") +
  geom_point(size = 3) +
  geom_line(linewidth = 0.6) +
  scale_colour_brewer(palette = "Dark2", name = "Nominal coverage") +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  scale_x_continuous(breaks = 1:5) +
  labs(title = "Empirical coverage by extrapolation horizon",
       subtitle = "Pre-2022 backtest (2010-2017 -> 2018-2021)",
       x = "Years ahead of training",
       y = "Coverage probability") +
  theme_minimal(base_size = 10) +
  theme(legend.position = "right")

# Predicted vs observed (LOYO)
p_pred_obs <- ggplot(loyo_preds,
                     aes(x = observed_pct, y = mean_pct,
                         colour = jurisdiction)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              colour = "grey50") +
  geom_errorbar(aes(ymin = lo95, ymax = hi95), width = 0,
                alpha = 0.4, linewidth = 0.4) +
  geom_point(size = 2, alpha = 0.85) +
  scale_colour_brewer(palette = "Set1") +
  labs(title = "LOYO: predicted vs observed",
       subtitle = "Bars = 95% credible interval; one held-out year per fit",
       x = "Observed DS (%)",
       y = "Posterior mean DS (%)") +
  theme_minimal(base_size = 10) +
  theme(legend.position = "right")

p_combined <- (p_pred_obs | p_coverage) / p_calibration +
  plot_annotation(
    title = "Hierarchical Bayesian forecast — out-of-sample backtest (revised)",
    subtitle = "Validates the RW1 hierarchical model for the 2025-2029 forecast horizon"
  )

ggsave("outputs/figures/fig_supp_forecast_calibration.png",
       p_combined, width = 12, height = 9, dpi = 300, bg = "white")
ggsave("outputs/figures/fig_supp_forecast_coverage.png",
       p_coverage, width = 7, height = 5, dpi = 300, bg = "white")

cat("\n  Saved: outputs/figures/fig_supp_forecast_calibration.png\n")
cat("  Saved: outputs/figures/fig_supp_forecast_coverage.png\n")

cat("\n=== 06d: Backtest complete ===\n")
