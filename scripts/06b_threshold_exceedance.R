###############################################################################
# 06b_threshold_exceedance.R
# Baseline (bootstrap) exceedance probabilities for ceftriaxone DS forecasts
#
# Computes P(forecast_pct > threshold) for thresholds 3%, 5%, 10% by
# jurisdiction x year, using the same deterministic bootstrap procedure
# as 06_resistance_forecasting.R (set.seed(42), n_boot = 2000).
#
# This is the FALLBACK if Tier 1.1 hierarchical Bayesian forecast does not
# converge or is descoped. The hierarchical model in 06c_hierarchical_forecast.R
# is the primary analysis; this script provides:
#   1) A baseline against which to compare hierarchical results
#   2) An exceedance computation that re-uses the existing accepted methodology
#
# IMPORTANT methodological caveat:
#   The forecast trains on pre-2022 (MIC >= 0.06) data. The WHO 5% threshold
#   is operationalised under the current MIC >= 0.125 definition. The
#   exceedance probabilities below are therefore against the legacy >= 0.06
#   definition. Tier 3.1c (Session 4) addresses this via a structural-break
#   joint model. For now, exceedance under both definitions is reported with
#   a clear caveat.
#
# Output:
#   outputs/tables/threshold_exceedance_5pct.csv  (long format)
#   outputs/tables/threshold_exceedance_summary.csv  (wide; main-text-ready)
###############################################################################

library(tidyverse)

cat("=== 06b: Threshold exceedance probabilities (bootstrap) ===\n")
cat("Replicates deterministic bootstrap from 06_resistance_forecasting.R\n")
cat("seed=42, n_boot=2000\n\n")

# =============================================================================
# 0. LOAD DATA
# =============================================================================

panel <- read_csv("data/processed/panel_jurisdiction_year.csv",
                  show_col_types = FALSE)

pre2022 <- panel %>%
  filter(year <= 2021) %>%
  select(year, jurisdiction, jurisdiction_id,
         isolates_tested, ceftriaxone_ds_pct, ceftriaxone_ds_n)

jurisdictions <- sort(unique(panel$jurisdiction))
forecast_years <- 2025:2029
thresholds_pct <- c(3, 5, 10)
thresholds_prop <- thresholds_pct / 100

cat("Jurisdictions:", paste(jurisdictions, collapse = ", "), "\n")
cat("Forecast years:", paste(range(forecast_years), collapse = "-"), "\n")
cat("Thresholds (%):", paste(thresholds_pct, collapse = ", "), "\n\n")

# =============================================================================
# 1. LOGISTIC GROWTH HELPERS (replicate 06_resistance_forecasting.R)
# =============================================================================

logistic_growth <- function(t, K, p0, r) {
  K / (1 + ((K - p0) / p0) * exp(-r * t))
}

# =============================================================================
# 2. RE-FIT AND BOOTSTRAP, CAPTURING THE FULL PREDICTION MATRIX
# =============================================================================

set.seed(42)
n_boot <- 2000

exceedance_long <- list()
boot_predictions_all <- list()  # capture full prediction matrices for downstream

for (jur in jurisdictions) {
  cat("  Processing:", jur, "... ")

  jur_data <- pre2022 %>%
    filter(jurisdiction == jur) %>%
    mutate(
      prop = ceftriaxone_ds_pct / 100,
      t = year - min(year),
      weight = sqrt(isolates_tested)
    )

  pred_t <- forecast_years - min(pre2022$year)

  # Handle near-zero jurisdictions (replicate flat forecast)
  if (max(jur_data$prop) < 0.001) {
    cat("(all near-zero, exceedance = 0 across thresholds)\n")
    boot_preds <- matrix(0, nrow = n_boot, ncol = length(pred_t))
    method_used <- "flat"
  } else {
    K_start <- min(max(jur_data$prop) * 3, 0.30)
    p0_start <- max(jur_data$prop[1], 0.001)
    r_start <- 0.1

    fit <- tryCatch({
      nls(
        prop ~ logistic_growth(t, K, p0, r),
        data = jur_data,
        start = list(K = K_start, p0 = p0_start, r = r_start),
        weights = jur_data$weight,
        lower = c(K = 0.001, p0 = 0.0001, r = -1),
        upper = c(K = 0.50, p0 = 0.20, r = 2),
        algorithm = "port",
        control = list(maxiter = 500, warnOnly = TRUE)
      )
    }, error = function(e) NULL)

    if (is.null(fit)) {
      # Fallback: linear logit trend
      cat("(NLS failed -> linear logit fallback) ")
      jur_data_nz <- jur_data %>%
        filter(prop > 0) %>%
        mutate(logit_prop = log(prop / (1 - prop)))

      if (nrow(jur_data_nz) >= 3) {
        lm_fit <- lm(logit_prop ~ t, data = jur_data_nz)
        # Bootstrap from lm vcov
        lm_coef <- coef(lm_fit)
        lm_vcov <- vcov(lm_fit)
        boot_lm <- MASS::mvrnorm(n_boot, mu = lm_coef, Sigma = lm_vcov)
        boot_preds <- matrix(NA, nrow = n_boot, ncol = length(pred_t))
        for (b in 1:n_boot) {
          logit_pred <- boot_lm[b, "(Intercept)"] + boot_lm[b, "t"] * pred_t
          boot_preds[b, ] <- plogis(logit_pred)
        }
        method_used <- "linear_logit"
      } else {
        boot_preds <- matrix(mean(jur_data$prop), nrow = n_boot, ncol = length(pred_t))
        method_used <- "mean"
      }
    } else {
      params <- coef(fit)
      vcov_mat <- tryCatch(vcov(fit), error = function(e) NULL)

      if (!is.null(vcov_mat) && all(is.finite(vcov_mat))) {
        boot_params <- MASS::mvrnorm(n_boot, mu = params, Sigma = vcov_mat)
        boot_params[, "K"] <- pmax(pmin(boot_params[, "K"], 0.50), 0.001)
        boot_params[, "p0"] <- pmax(boot_params[, "p0"], 0.0001)
        boot_params[, "r"] <- pmax(boot_params[, "r"], -1)

        boot_preds <- matrix(NA, nrow = n_boot, ncol = length(pred_t))
        for (b in 1:n_boot) {
          boot_preds[b, ] <- logistic_growth(pred_t,
                                             boot_params[b, "K"],
                                             boot_params[b, "p0"],
                                             boot_params[b, "r"])
        }
        method_used <- "logistic_growth"
      } else {
        # Point only
        boot_preds <- matrix(
          logistic_growth(pred_t, params["K"], params["p0"], params["r"]),
          nrow = n_boot, ncol = length(pred_t), byrow = TRUE
        )
        method_used <- "logistic_point"
      }
    }
    cat("(", method_used, ")\n", sep = "")
  }

  boot_preds[boot_preds < 0] <- 0
  boot_preds[boot_preds > 1] <- 1
  boot_predictions_all[[jur]] <- boot_preds

  # Compute exceedance probabilities at each threshold
  for (i in seq_along(forecast_years)) {
    yr <- forecast_years[i]
    preds_yr <- boot_preds[, i]
    median_pct <- median(preds_yr) * 100
    upper95 <- quantile(preds_yr, 0.975) * 100
    upper80 <- quantile(preds_yr, 0.90) * 100

    for (j in seq_along(thresholds_pct)) {
      thr_pct <- thresholds_pct[j]
      thr_prop <- thresholds_prop[j]
      p_exceed <- mean(preds_yr > thr_prop)

      exceedance_long[[length(exceedance_long) + 1]] <- tibble(
        jurisdiction = jur,
        year = yr,
        threshold_pct = thr_pct,
        median_forecast_pct = median_pct,
        upper95_forecast_pct = upper95,
        upper80_forecast_pct = upper80,
        p_exceed = p_exceed,
        n_boot = nrow(boot_preds),
        method = method_used
      )
    }
  }
}

exceedance <- bind_rows(exceedance_long)

# =============================================================================
# 3. SAVE LONG-FORMAT TABLE
# =============================================================================

write_csv(exceedance, "outputs/tables/threshold_exceedance_5pct.csv")
cat("\n  Saved: outputs/tables/threshold_exceedance_5pct.csv (",
    nrow(exceedance), "rows )\n", sep = "")

# Save bootstrap matrices for downstream Tier 1.3, 1.4 if needed
saveRDS(boot_predictions_all,
        "outputs/tables/bootstrap_forecast_samples.rds")
cat("  Saved: outputs/tables/bootstrap_forecast_samples.rds (",
    length(boot_predictions_all), "jurisdictions x ",
    nrow(boot_predictions_all[[1]]), "samples x ",
    ncol(boot_predictions_all[[1]]), "years )\n", sep = "")

# =============================================================================
# 4. WIDE SUMMARY (MAIN-TEXT-READY)
# =============================================================================

summary_5pct <- exceedance %>%
  filter(threshold_pct == 5) %>%
  select(jurisdiction, year, median_forecast_pct, upper95_forecast_pct, p_exceed) %>%
  arrange(jurisdiction, year)

write_csv(summary_5pct, "outputs/tables/threshold_exceedance_summary.csv")
cat("  Saved: outputs/tables/threshold_exceedance_summary.csv\n")

# =============================================================================
# 5. CONSOLE SUMMARY
# =============================================================================

cat("\n=== 5% threshold exceedance probabilities by jurisdiction-year ===\n")
exceedance %>%
  filter(threshold_pct == 5) %>%
  select(jurisdiction, year, median_forecast_pct, upper95_forecast_pct, p_exceed) %>%
  mutate(
    median_forecast_pct = round(median_forecast_pct, 3),
    upper95_forecast_pct = round(upper95_forecast_pct, 2),
    p_exceed = round(p_exceed, 4)
  ) %>%
  print(n = Inf)

cat("\n=== Maximum 5% exceedance probability over 2025-2029 by jurisdiction ===\n")
exceedance %>%
  filter(threshold_pct == 5) %>%
  group_by(jurisdiction) %>%
  summarise(
    max_p_exceed_5 = max(p_exceed),
    year_max = year[which.max(p_exceed)],
    method = first(method)
  ) %>%
  arrange(desc(max_p_exceed_5)) %>%
  mutate(max_p_exceed_5 = round(max_p_exceed_5, 4)) %>%
  print()

cat("\n=== Methodological caveat ===\n")
cat("Forecast trained on pre-2022 data using MIC >= 0.06 mg/L (legacy WHO).\n")
cat("WHO 5% threshold is operationalised under MIC >= 0.125 mg/L (current).\n")
cat("Exceedance probabilities are against the LEGACY definition.\n")
cat("Tier 1.1 hierarchical model (06c) and Tier 3.1c (05c MIC sensitivity)\n")
cat("address this redefinition via a structural-break term.\n\n")

cat("=== 06b: Threshold exceedance complete ===\n")
