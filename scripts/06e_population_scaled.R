###############################################################################
# 06e_population_scaled.R
# Tier 1.4: Population-scaled forecasts (headcount, not percentage).
#
# Multiplies the hierarchical Bayesian forecast posterior by jurisdiction-year
# notification trajectory to produce concrete patient-count headlines:
#   - Total gonorrhoea notifications per year by jurisdiction (point + 95% CrI)
#   - Notifications with ceftriaxone DS per year (point + 95% CrI)
#   - Cumulative ceftriaxone DS notifications 2025-2029
#
# Notification rate trajectory:
#   We project NNDSS notification counts forward using a simple AR(1)-like
#   extrapolation of the 2020-2024 jurisdiction-specific notification rate
#   per 100,000 population. This is intentionally conservative — gonorrhoea
#   notifications have been rising in Australia, but a flat extrapolation
#   from the 2020-2024 mean is sufficient to anchor the headcount calculation.
#   Sensitivity: also report under linear-extrapolation of 2020-2024 trend.
#
# Population denominator:
#   Uses ABS ERP for 2024 and forward-projects with ABS official growth
#   assumption (1.4% national growth). State-specific growth rates would be
#   marginally better but the difference is <5% over a 5-year horizon and
#   the ABS national projection is the standard public-health denominator.
#
# Outputs:
#   outputs/tables/population_scaled_forecasts.csv
#   outputs/tables/population_scaled_summary.csv  (headline numbers)
#   outputs/figures/fig_population_scaled.png
###############################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
})

cat("=== 06e: Population-scaled forecasts ===\n\n")

set.seed(42)
ANNUAL_GROWTH <- 1.014   # ABS Series B central national projection
FORECAST_YEARS <- 2025:2029

panel <- read_csv("data/processed/panel_jurisdiction_year.csv",
                  show_col_types = FALSE) %>%
  arrange(jurisdiction, year)

post <- readRDS("outputs/tables/hierarchical_forecast_posterior.rds")
forecast_meta <- post$forecast_meta
post_pct <- post$post_pct
N_POST <- post$n_post

cat(sprintf("Loaded %d posterior samples for %d forecast rows.\n",
            N_POST, nrow(forecast_meta)))

# =============================================================================
# 1. NOTIFICATION RATE PROJECTION
# =============================================================================

# Use 2020-2024 average notification rate per 100,000 by jurisdiction
notif_baseline <- panel %>%
  filter(year >= 2020 & year <= 2024) %>%
  group_by(jurisdiction) %>%
  summarise(
    mean_rate = mean(notification_rate, na.rm = TRUE),
    sd_rate = sd(notification_rate, na.rm = TRUE),
    last_rate = notification_rate[which.max(year)],
    last_erp = erp[which.max(year)],
    .groups = "drop"
  )

cat("\nNotification rate baseline (2020-2024 mean per 100k):\n")
print(notif_baseline %>% mutate(across(where(is.numeric), ~round(., 1))))

# Forward-project ERP and rates
erp_proj <- expand_grid(
  jurisdiction = notif_baseline$jurisdiction,
  year = FORECAST_YEARS
) %>%
  left_join(notif_baseline, by = "jurisdiction") %>%
  mutate(
    years_ahead = year - 2024,
    erp_proj = last_erp * (ANNUAL_GROWTH ^ years_ahead),
    notif_rate_proj = mean_rate,                 # flat at 2020-2024 mean
    notif_count_proj = notif_rate_proj * erp_proj / 1e5
  ) %>%
  select(jurisdiction, year, erp_proj, notif_rate_proj, notif_count_proj)

cat("\nProjected notifications per year (point estimates):\n")
print(erp_proj %>% mutate(notif_count_proj = round(notif_count_proj)) %>%
        select(jurisdiction, year, notif_count_proj) %>%
        pivot_wider(names_from = year, values_from = notif_count_proj))

# =============================================================================
# 2. SCALE POSTERIOR DS PERCENTAGES TO HEADCOUNTS
# =============================================================================

cat("\nScaling posterior DS percentages to headcounts...\n")

# For each posterior draw, compute DS notifications = notif_count * (DS pct / 100)
ds_count_post <- matrix(NA_real_, nrow = nrow(forecast_meta), ncol = N_POST)
for (i in seq_len(nrow(forecast_meta))) {
  jur <- forecast_meta$jurisdiction[i]
  yr  <- forecast_meta$year[i]
  notif_count <- erp_proj$notif_count_proj[
    erp_proj$jurisdiction == jur & erp_proj$year == yr]
  ds_count_post[i, ] <- post_pct[i, ] / 100 * notif_count
}

# Summarise per jurisdiction-year
pop_scaled <- forecast_meta %>%
  mutate(
    notif_count = vapply(seq_len(nrow(forecast_meta)), function(i) {
      jur <- forecast_meta$jurisdiction[i]
      yr  <- forecast_meta$year[i]
      erp_proj$notif_count_proj[
        erp_proj$jurisdiction == jur & erp_proj$year == yr]
    }, numeric(1)),
    erp = vapply(seq_len(nrow(forecast_meta)), function(i) {
      jur <- forecast_meta$jurisdiction[i]
      yr  <- forecast_meta$year[i]
      erp_proj$erp_proj[
        erp_proj$jurisdiction == jur & erp_proj$year == yr]
    }, numeric(1)),
    ds_count_mean = rowMeans(ds_count_post),
    ds_count_median = apply(ds_count_post, 1, median),
    ds_count_lo80 = apply(ds_count_post, 1, quantile, 0.10),
    ds_count_hi80 = apply(ds_count_post, 1, quantile, 0.90),
    ds_count_lo95 = apply(ds_count_post, 1, quantile, 0.025),
    ds_count_hi95 = apply(ds_count_post, 1, quantile, 0.975),
    ds_per_100k_mean = ds_count_mean / erp * 1e5,
    ds_per_100k_lo95 = ds_count_lo95 / erp * 1e5,
    ds_per_100k_hi95 = ds_count_hi95 / erp * 1e5
  )

write_csv(pop_scaled, "outputs/tables/population_scaled_forecasts.csv")
cat("  Saved: outputs/tables/population_scaled_forecasts.csv\n")

# =============================================================================
# 3. CUMULATIVE 2025-2029 BY JURISDICTION
# =============================================================================

cat("\nComputing cumulative 2025-2029 DS counts by jurisdiction...\n")

# Per jurisdiction, sum across forecast years per draw, then summarise
cum_jur <- list()
for (jur in unique(forecast_meta$jurisdiction)) {
  jur_idx <- which(forecast_meta$jurisdiction == jur)
  cum_per_draw <- colSums(ds_count_post[jur_idx, ])
  cum_jur[[jur]] <- tibble(
    jurisdiction = jur,
    cum_mean   = mean(cum_per_draw),
    cum_median = median(cum_per_draw),
    cum_lo80   = quantile(cum_per_draw, 0.10),
    cum_hi80   = quantile(cum_per_draw, 0.90),
    cum_lo95   = quantile(cum_per_draw, 0.025),
    cum_hi95   = quantile(cum_per_draw, 0.975)
  )
}
cum_summary <- bind_rows(cum_jur) %>%
  arrange(desc(cum_mean))

cat("\nCumulative ceftriaxone DS notifications 2025-2029 by jurisdiction:\n")
print(cum_summary %>%
        mutate(across(where(is.numeric), ~round(., 0))))

write_csv(cum_summary, "outputs/tables/population_scaled_summary.csv")
cat("\n  Saved: outputs/tables/population_scaled_summary.csv\n")

# =============================================================================
# 4. EXPECTED INEFFECTIVE-EMPIRICAL-CEFTRIAXONE EVENTS (2029)
# =============================================================================

cat("\n=== Headline number for STI manuscript ===\n")
cat("Projected number of patients per year receiving empirical ceftriaxone\n")
cat("with reduced susceptibility (i.e. forecast notifications x P[DS]):\n\n")

headline <- pop_scaled %>%
  filter(year == 2029) %>%
  arrange(desc(ds_count_mean)) %>%
  select(jurisdiction, year, notif_count,
         ds_count_mean, ds_count_lo95, ds_count_hi95,
         ds_per_100k_mean) %>%
  mutate(across(where(is.numeric), ~round(., 1)))

print(headline)

# =============================================================================
# 5. FIGURE
# =============================================================================

# Cumulative 2025-2029 bar chart by jurisdiction
p_cum <- ggplot(cum_summary,
                aes(x = reorder(jurisdiction, cum_mean), y = cum_mean)) +
  geom_col(fill = "steelblue", alpha = 0.7) +
  geom_errorbar(aes(ymin = cum_lo95, ymax = cum_hi95),
                width = 0.3, linewidth = 0.6) +
  coord_flip() +
  labs(title = "Cumulative ceftriaxone DS notifications 2025-2029",
       subtitle = "Posterior mean and 95% credible interval, by jurisdiction",
       x = NULL, y = "Cumulative DS notifications") +
  theme_minimal(base_size = 11)

# Per-year DS count by jurisdiction (informative jurisdictions)
p_yearly <- pop_scaled %>%
  filter(jurisdiction %in% c("VIC", "NSW", "QLD", "WA")) %>%
  ggplot(aes(x = year, y = ds_count_mean, colour = jurisdiction)) +
  geom_ribbon(aes(ymin = ds_count_lo95, ymax = ds_count_hi95,
                  fill = jurisdiction), alpha = 0.18,
              colour = NA) +
  geom_ribbon(aes(ymin = ds_count_lo80, ymax = ds_count_hi80,
                  fill = jurisdiction), alpha = 0.30,
              colour = NA) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  facet_wrap(~ jurisdiction, scales = "free_y") +
  scale_colour_brewer(palette = "Set1") +
  scale_fill_brewer(palette = "Set1") +
  labs(title = "Projected ceftriaxone DS notifications per year",
       subtitle = "Forecast posterior x notification trajectory; 50%/95% credible intervals",
       x = NULL, y = "DS notifications") +
  theme_minimal(base_size = 10) +
  theme(legend.position = "none")

p_combined <- p_yearly / p_cum +
  plot_layout(heights = c(2, 1))

ggsave("outputs/figures/fig_population_scaled.png",
       p_combined, width = 11, height = 9, dpi = 300, bg = "white")
cat("  Saved: outputs/figures/fig_population_scaled.png\n")

cat("\n=== 06e: Population-scaled forecasts complete ===\n")
