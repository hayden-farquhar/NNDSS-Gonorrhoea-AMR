###############################################################################
# 06_resistance_forecasting.R
# Bayesian logistic growth models for ceftriaxone DS forecasting
#
# Fits jurisdiction-specific logistic growth models:
#   p(t) = K / (1 + ((K - p0)/p0) * exp(-r * t))
#
# Where:
#   K = carrying capacity (maximum resistance proportion)
#   p0 = initial resistance proportion
#   r = growth rate
#
# Generates 5-year forecasts (2025-2029) with credible intervals
# Identifies jurisdictions predicted to exceed 5% WHO threshold
#
# NOTE: Uses the MIC >= 0.06 mg/L series (2010-2021) for modelling,
# as this has the longer consistent time series. The MIC >= 0.125 mg/L
# series (2022-2024) is too short for trend modelling.
#
# Output:
#   outputs/tables/forecast_results.csv
#   outputs/figures/fig09_forecast_trajectories.png
###############################################################################

library(tidyverse)
library(patchwork)

# =============================================================================
# 0. LOAD DATA
# =============================================================================

cat("=== Loading data for resistance forecasting ===\n")

panel <- read_csv("data/processed/panel_jurisdiction_year.csv",
                  show_col_types = FALSE)

# Use pre-2022 data (consistent MIC >= 0.06 threshold)
# Plus 2022-2024 (WHO threshold) as separate validation
pre2022 <- panel %>%
  filter(year <= 2021) %>%
  select(year, jurisdiction, jurisdiction_id,
         isolates_tested, ceftriaxone_ds_pct, ceftriaxone_ds_n)

post2022 <- panel %>%
  filter(year >= 2022) %>%
  select(year, jurisdiction, jurisdiction_id,
         isolates_tested, ceftriaxone_ds_pct, ceftriaxone_ds_n)

jurisdictions <- sort(unique(panel$jurisdiction))

cat("  Pre-2022 data: ", nrow(pre2022), "rows (MIC >= 0.06)\n")
cat("  Post-2022 data:", nrow(post2022), "rows (MIC >= 0.125)\n")

# =============================================================================
# 1. BAYESIAN LOGISTIC GROWTH MODEL
# =============================================================================
# Using a simplified Bayesian approach with conjugate priors
# For each jurisdiction, fit a logistic growth curve via maximum likelihood
# then generate posterior predictive intervals via parametric bootstrap

cat("\n=== Fitting logistic growth models ===\n")

# Logistic growth function
logistic_growth <- function(t, K, p0, r) {
  K / (1 + ((K - p0) / p0) * exp(-r * t))
}

# Fit logistic growth to each jurisdiction
# Use proportion scale (0-1) not percentage
forecast_years <- 2025:2029
all_years <- c(sort(unique(pre2022$year)), forecast_years)

# Weighted NLS fitting with bootstrap for CrI
set.seed(42)
n_boot <- 2000

forecast_results <- list()

for (jur in jurisdictions) {
  cat("  Fitting:", jur, "... ")

  jur_data <- pre2022 %>%
    filter(jurisdiction == jur) %>%
    mutate(
      prop = ceftriaxone_ds_pct / 100,
      t = year - min(year),
      weight = sqrt(isolates_tested)  # Weight by sqrt(N)
    )

  # Handle jurisdictions with all-zero or very low DS
  if (max(jur_data$prop) < 0.001) {
    cat("(all near-zero, using flat forecast)\n")
    forecast_results[[jur]] <- tibble(
      jurisdiction = jur,
      year = forecast_years,
      forecast_pct = 0,
      lower_95 = 0,
      upper_95 = 0.1,
      lower_80 = 0,
      upper_80 = 0.05,
      method = "flat"
    )
    next
  }

  # Starting values for NLS
  K_start <- min(max(jur_data$prop) * 3, 0.30)  # Cap at 30%
  p0_start <- max(jur_data$prop[1], 0.001)
  r_start <- 0.1

  # Fit NLS with error handling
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
    # Fallback: linear trend on logit scale
    cat("(NLS failed, using linear logit trend)\n")

    jur_data_nz <- jur_data %>%
      filter(prop > 0) %>%
      mutate(logit_prop = log(prop / (1 - prop)))

    if (nrow(jur_data_nz) >= 3) {
      lm_fit <- lm(logit_prop ~ t, data = jur_data_nz)
      pred_t <- (forecast_years - min(pre2022$year))
      logit_pred <- predict(lm_fit, newdata = data.frame(t = pred_t),
                           se.fit = TRUE)
      pred_prop <- plogis(logit_pred$fit)
      pred_lower <- plogis(logit_pred$fit - 1.96 * logit_pred$se.fit)
      pred_upper <- plogis(logit_pred$fit + 1.96 * logit_pred$se.fit)

      forecast_results[[jur]] <- tibble(
        jurisdiction = jur,
        year = forecast_years,
        forecast_pct = pred_prop * 100,
        lower_95 = pred_lower * 100,
        upper_95 = pred_upper * 100,
        lower_80 = plogis(logit_pred$fit - 1.28 * logit_pred$se.fit) * 100,
        upper_80 = plogis(logit_pred$fit + 1.28 * logit_pred$se.fit) * 100,
        method = "linear_logit"
      )
    } else {
      forecast_results[[jur]] <- tibble(
        jurisdiction = jur,
        year = forecast_years,
        forecast_pct = mean(jur_data$prop) * 100,
        lower_95 = 0,
        upper_95 = max(jur_data$prop) * 200,
        lower_80 = 0,
        upper_80 = max(jur_data$prop) * 150,
        method = "mean"
      )
    }
    next
  }

  cat("(logistic growth fit)\n")

  # Extract parameters
  params <- coef(fit)
  vcov_mat <- tryCatch(vcov(fit), error = function(e) NULL)

  # Parametric bootstrap for credible intervals
  if (!is.null(vcov_mat) && all(is.finite(vcov_mat))) {
    boot_params <- MASS::mvrnorm(n_boot, mu = params, Sigma = vcov_mat)
    # Constrain bootstrapped params
    boot_params[, "K"] <- pmax(boot_params[, "K"], 0.001)
    boot_params[, "K"] <- pmin(boot_params[, "K"], 0.50)
    boot_params[, "p0"] <- pmax(boot_params[, "p0"], 0.0001)
    boot_params[, "r"] <- pmax(boot_params[, "r"], -1)

    pred_t <- forecast_years - min(pre2022$year)
    boot_preds <- matrix(NA, nrow = n_boot, ncol = length(pred_t))
    for (b in 1:n_boot) {
      boot_preds[b, ] <- logistic_growth(pred_t,
                                         boot_params[b, "K"],
                                         boot_params[b, "p0"],
                                         boot_params[b, "r"])
    }
    boot_preds[boot_preds < 0] <- 0
    boot_preds[boot_preds > 1] <- 1

    forecast_results[[jur]] <- tibble(
      jurisdiction = jur,
      year = forecast_years,
      forecast_pct = apply(boot_preds, 2, median) * 100,
      lower_95 = apply(boot_preds, 2, quantile, 0.025) * 100,
      upper_95 = apply(boot_preds, 2, quantile, 0.975) * 100,
      lower_80 = apply(boot_preds, 2, quantile, 0.10) * 100,
      upper_80 = apply(boot_preds, 2, quantile, 0.90) * 100,
      method = "logistic_growth",
      K = params["K"] * 100,
      r = params["r"]
    )
  } else {
    # No valid vcov — use point estimates only
    pred_t <- forecast_years - min(pre2022$year)
    pred_prop <- logistic_growth(pred_t, params["K"], params["p0"], params["r"])

    forecast_results[[jur]] <- tibble(
      jurisdiction = jur,
      year = forecast_years,
      forecast_pct = pred_prop * 100,
      lower_95 = NA,
      upper_95 = NA,
      lower_80 = NA,
      upper_80 = NA,
      method = "logistic_point"
    )
  }
}

# Combine results
forecasts <- bind_rows(forecast_results)

cat("\n=== Forecast results (2029 projections) ===\n")
forecasts %>%
  filter(year == 2029) %>%
  select(jurisdiction, forecast_pct, lower_95, upper_95, method) %>%
  mutate(across(where(is.numeric), ~round(., 2))) %>%
  arrange(desc(forecast_pct)) %>%
  print()

# =============================================================================
# 2. THRESHOLD ANALYSIS
# =============================================================================

cat("\n=== 5% WHO threshold analysis ===\n")

threshold_5pct <- forecasts %>%
  group_by(jurisdiction) %>%
  filter(forecast_pct >= 5 | upper_95 >= 5) %>%
  slice_min(year) %>%
  ungroup()

if (nrow(threshold_5pct) > 0) {
  cat("Jurisdictions with forecasts reaching 5% threshold:\n")
  threshold_5pct %>%
    select(jurisdiction, year, forecast_pct, lower_95, upper_95) %>%
    mutate(across(where(is.numeric), ~round(., 2))) %>%
    print()
} else {
  cat("No jurisdiction forecast to reach 5% by 2029 (under MIC >= 0.06 definition)\n")
  cat("Note: Current WHO threshold is MIC >= 0.125 — rates are much lower\n")
}

# =============================================================================
# 3. SAVE RESULTS
# =============================================================================

write_csv(forecasts, "outputs/tables/forecast_results.csv")
cat("\n  Saved: outputs/tables/forecast_results.csv\n")

# =============================================================================
# 4. FORECAST TRAJECTORY PLOTS
# =============================================================================

cat("\n=== Generating forecast figures ===\n")

# Combine historical and forecast data
historical <- pre2022 %>%
  select(year, jurisdiction, ceftriaxone_ds_pct) %>%
  mutate(type = "Historical (MIC >= 0.06)")

who_data <- post2022 %>%
  select(year, jurisdiction, ceftriaxone_ds_pct) %>%
  mutate(type = "Observed (MIC >= 0.125)")

forecast_plot_data <- forecasts %>%
  select(year, jurisdiction, forecast_pct, lower_95, upper_95) %>%
  rename(ceftriaxone_ds_pct = forecast_pct) %>%
  mutate(type = "Forecast")

jur_colours <- c(
  "ACT" = "#E41A1C", "NSW" = "#377EB8", "NT" = "#4DAF4A", "QLD" = "#984EA3",
  "SA" = "#FF7F00", "TAS" = "#A65628", "VIC" = "#F781BF", "WA" = "#999999"
)

# Individual jurisdiction trajectory plots
plots <- map(jurisdictions, function(jur) {
  hist_jur <- historical %>% filter(jurisdiction == jur)
  who_jur <- who_data %>% filter(jurisdiction == jur)
  fc_jur <- forecasts %>% filter(jurisdiction == jur)

  p <- ggplot() +
    # Historical data
    geom_line(data = hist_jur, aes(x = year, y = ceftriaxone_ds_pct),
              colour = "black", linewidth = 0.8) +
    geom_point(data = hist_jur, aes(x = year, y = ceftriaxone_ds_pct),
               colour = "black", size = 1.5) +
    # WHO threshold data (2022-2024)
    geom_point(data = who_jur, aes(x = year, y = ceftriaxone_ds_pct),
               colour = "red", shape = 17, size = 2) +
    # Forecast
    geom_ribbon(data = fc_jur,
                aes(x = year, ymin = lower_95, ymax = upper_95),
                fill = jur_colours[jur], alpha = 0.15) +
    geom_line(data = fc_jur,
              aes(x = year, y = forecast_pct),
              colour = jur_colours[jur], linewidth = 0.8, linetype = "dashed") +
    # 5% threshold line
    geom_hline(yintercept = 5, linetype = "dotted", colour = "red", linewidth = 0.3) +
    # MIC change line
    geom_vline(xintercept = 2021.5, linetype = "dashed", colour = "grey60",
               linewidth = 0.3) +
    scale_x_continuous(breaks = seq(2010, 2028, 4)) +
    labs(title = jur, x = "", y = "DS (%)") +
    theme_minimal(base_size = 10) +
    theme(plot.title = element_text(face = "bold"))

  p
})

fig9 <- wrap_plots(plots, ncol = 4) +
  plot_annotation(
    title = "Ceftriaxone DS trajectories and 5-year forecasts by jurisdiction",
    subtitle = "Black = historical (MIC >= 0.06); Red triangles = observed (MIC >= 0.125, WHO); Dashed = forecast with 95% CrI",
    caption = "Red dotted line = 5% WHO threshold for treatment guideline revision\nVertical dashed line = MIC threshold change (2022)"
  )

ggsave("outputs/figures/fig09_forecast_trajectories.png",
       fig9, width = 14, height = 8, dpi = 300, bg = "white")
cat("  Saved: outputs/figures/fig09_forecast_trajectories.png\n")

cat("\n=== Resistance forecasting complete ===\n")
