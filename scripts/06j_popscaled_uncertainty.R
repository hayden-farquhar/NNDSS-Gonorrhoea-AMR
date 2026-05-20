###############################################################################
# 06j_popscaled_uncertainty.R
#
# Propagate uncertainty in jurisdiction-level notification growth into the
# population-scaled forecast (currently deterministic in the denominator).
#
# Model: log(annual nndss_notifications_jt) ~ NegBin(mu_jt, theta_j)
#   where mu_jt is the 2020-2024 jurisdiction-specific mean notification count
#   times the ABS Series B population growth factor.
#
# For each posterior draw of DS proportion, sample a notification count;
# compute DS case count = round(p_DS * notif_count). Report per-jurisdiction
# and aggregate VIC+NSW cumulative 2025-2029 with full uncertainty propagation.
#
# Output: outputs/tables/popscaled_forecast_with_uncertainty.csv
###############################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(MASS)
})

set.seed(42)
N_DRAWS_PER_CELL <- 1  # 1 notification draw per posterior DS draw

cat("=== 06j: Population-scaled forecast with denominator uncertainty ===\n\n")

panel <- read_csv("data/processed/panel_jurisdiction_year.csv",
                  show_col_types = FALSE)

# Load 06c hierarchical forecast posterior
fc <- readRDS("outputs/tables/hierarchical_forecast_posterior.rds")
forecast_meta <- fc$forecast_meta
post_pct <- fc$post_pct  # [40 rows (jur*year, year-major) x N_POST]
N_POST <- ncol(post_pct)

cat(sprintf("Loaded 06c posterior: %d rows x %d draws\n",
            nrow(post_pct), N_POST))

# Fit jurisdiction-specific Negative-Binomial to 2020-2024 notification counts
recent <- panel %>% filter(year >= 2020 & year <= 2024)
fit_negbin <- recent %>%
  group_by(jurisdiction) %>%
  summarise(
    mean_n = mean(nndss_notifications),
    var_n = var(nndss_notifications),
    theta_est = ifelse(var(nndss_notifications) > mean(nndss_notifications),
                       mean(nndss_notifications)^2 /
                         (var(nndss_notifications) - mean(nndss_notifications)),
                       Inf),
    .groups = "drop"
  )

cat("\nJurisdiction-specific NegBin overdispersion theta:\n")
print(fit_negbin %>% mutate(across(where(is.numeric), ~round(., 2))))

# ABS Series B annual population growth rates (~1.4-1.6% national; jurisdiction-varying)
growth_rates <- c(ACT = 0.015, NSW = 0.012, NT = 0.010, QLD = 0.017,
                  SA = 0.008, TAS = 0.006, VIC = 0.015, WA = 0.018)

# Forecast posterior rows: 40 = 5 years (2025-2029) x 8 jurisdictions in
# year-major order. forecast_meta has the canonical mapping.
# Per CLAUDE.md: re-key explicit join via forecast_meta.

# Per posterior cell, draw a notification count and compute DS case count
# Returns a list of [N_POST] case counts per row of forecast_meta

per_cell <- function(row_idx) {
  meta_row <- forecast_meta[row_idx, ]
  jur <- as.character(meta_row$jurisdiction)
  yr <- meta_row$year

  # Mean notification count at this jurisdiction-year
  mean_n_2020_2024 <- fit_negbin$mean_n[fit_negbin$jurisdiction == jur]
  theta <- fit_negbin$theta_est[fit_negbin$jurisdiction == jur]
  growth_factor <- (1 + growth_rates[jur])^(yr - 2024)
  expected_notif <- mean_n_2020_2024 * growth_factor

  # Sample N_POST notification counts (one per posterior DS proportion draw)
  if (is.finite(theta) && theta > 0) {
    notif_draws <- rnbinom(N_POST, mu = expected_notif, size = theta)
  } else {
    notif_draws <- rpois(N_POST, expected_notif)
  }

  # Posterior DS proportion draws for this cell (as percentage)
  p_ds_pct <- post_pct[row_idx, ]
  p_ds <- p_ds_pct / 100

  # DS case counts (round to integer)
  ds_count <- round(p_ds * notif_draws)

  tibble(
    jurisdiction = jur,
    year = yr,
    expected_notif = expected_notif,
    theta = theta,
    notif_median = median(notif_draws),
    notif_lo95 = quantile(notif_draws, 0.025),
    notif_hi95 = quantile(notif_draws, 0.975),
    ds_pct_median = median(p_ds_pct),
    ds_count_median = median(ds_count),
    ds_count_lo95 = quantile(ds_count, 0.025),
    ds_count_hi95 = quantile(ds_count, 0.975),
    # Store the full posterior of DS case counts for later aggregation
    ds_count_full = list(ds_count)
  )
}

cat("\nComputing per-cell DS case counts with uncertainty...\n")
result <- map_df(seq_len(nrow(forecast_meta)), per_cell)

# Per-jurisdiction cumulative 2025-2029
cat("\nComputing per-jurisdiction cumulative 2025-2029...\n")
cumulative_per_jur <- result %>%
  group_by(jurisdiction) %>%
  summarise(
    # Sum the per-year posterior draws element-wise
    cum_full = list(reduce(ds_count_full, `+`)),
    .groups = "drop"
  ) %>%
  mutate(
    cum_median = map_dbl(cum_full, median),
    cum_lo95 = map_dbl(cum_full, ~quantile(.x, 0.025)),
    cum_hi95 = map_dbl(cum_full, ~quantile(.x, 0.975))
  )

cat("\nPer-jurisdiction cumulative 2025-2029 DS case counts (with denominator uncertainty):\n")
print(cumulative_per_jur %>% dplyr::select(-cum_full))

# VIC+NSW joint cumulative
vic_nsw_cum <- cumulative_per_jur %>%
  filter(jurisdiction %in% c("VIC", "NSW"))
vic_full <- vic_nsw_cum$cum_full[vic_nsw_cum$jurisdiction == "VIC"][[1]]
nsw_full <- vic_nsw_cum$cum_full[vic_nsw_cum$jurisdiction == "NSW"][[1]]
joint_cum <- vic_full + nsw_full

cat("\nVIC + NSW joint cumulative 2025-2029 (with denominator + DS uncertainty):\n")
cat(sprintf("  Median = %.0f\n", median(joint_cum)))
cat(sprintf("  95%% CrI: %.0f to %.0f\n",
            quantile(joint_cum, 0.025), quantile(joint_cum, 0.975)))
cat(sprintf("  (Original deterministic-denominator estimate: 880 (166-2878))\n"))

# Save
result_save <- result %>% dplyr::select(-ds_count_full)
write_csv(result_save, "outputs/tables/popscaled_forecast_with_uncertainty.csv")
write_csv(cumulative_per_jur %>% dplyr::select(-cum_full),
          "outputs/tables/popscaled_cumulative_per_jurisdiction.csv")

# Summary metrics for manuscript
summary_out <- tibble(
  metric = c("VIC+NSW cum median (full uncertainty)",
             "VIC+NSW cum lo95 (full uncertainty)",
             "VIC+NSW cum hi95 (full uncertainty)",
             "Original deterministic-denominator median"),
  value = c(median(joint_cum), quantile(joint_cum, 0.025),
            quantile(joint_cum, 0.975), 880)
)
write_csv(summary_out, "outputs/tables/popscaled_summary.csv")

cat("\n  Saved: outputs/tables/popscaled_forecast_with_uncertainty.csv\n")
cat("  Saved: outputs/tables/popscaled_cumulative_per_jurisdiction.csv\n")
cat("  Saved: outputs/tables/popscaled_summary.csv\n\n")
cat("=== 06j complete ===\n")
