###############################################################################
# 07b_counterfactual_prescribing.R
# Tier 2.4: Counterfactual prescribing forecasts.
#
# Uses the existing distributed-lag-model (DLM) coefficient for lag-2
# standardised J01 antibacterial prescribing on logit(ceftriaxone DS),
# applied as an additive logit-scale shift to the hierarchical Bayesian
# forecast posterior (06c).
#
# DLM coefficient (from outputs/tables/prescribing_pressure_models.csv,
# row "M6 + J01 (lag 2 years)"):
#   beta_lag2 = 0.176, 95% CrI -0.034 to 0.366
# Per 1 z-unit of lag-2 J01 prescribing on logit(DS).
#
# Counterfactual scenarios:
#   A. "No COVID-related reduction": hold national z_j01 at 2019 level
#      throughout 2020-2024 and forward to 2027 (lag-2 horizon).
#      Reflects what resistance might look like absent COVID-era
#      prescribing dip.
#   B. "25% prescribing reduction from 2023": reduce z_j01 by 25% from
#      2023 onward (so it propagates via lag-2 into 2025+ forecasts).
#      Reflects a hypothetical antimicrobial stewardship intervention.
#   C. "Held at 2024 actual": flat extrapolation of 2024 observed level
#      (effectively the implicit assumption in 06c production forecast).
#
# Uncertainty: 1000 draws of beta_lag2 from N(0.176, ((0.366+0.034)/2/1.96)^2)
# are propagated. The 06c posterior provides the baseline.
#
# Outputs:
#   outputs/tables/counterfactual_prescribing_forecasts.csv
#   outputs/tables/counterfactual_exceedance_5pct.csv
#   outputs/figures/fig_counterfactual_prescribing.png
###############################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
})

cat("=== 07b: Counterfactual prescribing forecasts ===\n\n")

set.seed(42)
N_BETA <- 1000   # DLM coefficient draws

# DLM coefficient (lag-2)
BETA_MEAN <- 0.176
BETA_LO95 <- -0.034
BETA_HI95 <-  0.366
BETA_SD <- (BETA_HI95 - BETA_LO95) / (2 * 1.96)
cat(sprintf("Lag-2 DLM beta: %.3f (95%% CrI %.3f to %.3f); SD = %.3f\n",
            BETA_MEAN, BETA_LO95, BETA_HI95, BETA_SD))

# Sample beta from posterior approximation
beta_samples <- rnorm(N_BETA, BETA_MEAN, BETA_SD)

# =============================================================================
# 0. LOAD INPUTS
# =============================================================================

post <- readRDS("outputs/tables/hierarchical_forecast_posterior.rds")
forecast_meta <- post$forecast_meta
post_logit <- post$post_logit          # 40 x 2000 (logit scale)
post_pct <- post$post_pct
N_POST_FC <- post$n_post

j01 <- read_csv("data/processed/pbs_j01_by_jurisdiction_year.csv",
                show_col_types = FALSE) %>%
  select(jurisdiction, year, j01_scripts_per_erp)

# Re-create the standardisation used in 07_prescribing_pressure.R
j01_z <- j01 %>%
  filter(!is.na(j01_scripts_per_erp)) %>%
  mutate(z_j01 = scale(j01_scripts_per_erp)[, 1])

cat("\nJ01 prescribing (z-score) summary by year (national):\n")
j01_z %>%
  group_by(year) %>%
  summarise(
    mean_z = mean(z_j01),
    sd_z = sd(z_j01),
    n = n(),
    .groups = "drop"
  ) %>%
  mutate(across(c(mean_z, sd_z), ~round(., 3))) %>%
  print()

# =============================================================================
# 1. DEFINE COUNTERFACTUAL Z VALUES
# =============================================================================

# Forecast year y uses lag-2 prescribing from year (y - 2):
#   2025 forecast -> 2023 prescribing
#   2026 forecast -> 2024 prescribing
#   2027 forecast -> 2025 (would-be observed; counterfactual applies)
#   2028 forecast -> 2026 (counterfactual)
#   2029 forecast -> 2027 (counterfactual)

# Need to project z_j01 forward for years beyond observed (2025-2027) to
# generate lag-2 inputs for 2027-2029 forecasts.
# Default extrapolation: hold 2024 z value flat.

extrap_year_max <- 2027
panel_z <- j01_z %>%
  select(jurisdiction, year, z_j01)

# Extend each jurisdiction's z forward to 2027 (constant 2024 value)
extension <- panel_z %>%
  filter(year == 2024) %>%
  expand_grid(extra_year = 2025:extrap_year_max) %>%
  transmute(jurisdiction, year = extra_year, z_j01)

z_with_proj <- bind_rows(panel_z, extension) %>%
  arrange(jurisdiction, year)

# Counterfactual A: hold at 2019 level throughout (replace 2020-2027 z with 2019 z)
z_cf_A <- z_with_proj %>%
  group_by(jurisdiction) %>%
  mutate(
    z_2019 = z_j01[year == 2019],
    z_j01_cf = if_else(year >= 2020, z_2019, z_j01)
  ) %>%
  ungroup() %>%
  select(jurisdiction, year, z_j01_cf) %>%
  mutate(scenario = "A: Hold at 2019 levels")

# Counterfactual B: 25% reduction from 2023 onward (in z space, multiply by 0.75)
z_cf_B <- z_with_proj %>%
  mutate(
    z_j01_cf = if_else(year >= 2023, z_j01 * 0.75, z_j01)
  ) %>%
  select(jurisdiction, year, z_j01_cf) %>%
  mutate(scenario = "B: 25% prescribing reduction from 2023")

# Counterfactual C: actual observed (baseline; no shift)
z_cf_C <- z_with_proj %>%
  mutate(z_j01_cf = z_j01) %>%
  select(jurisdiction, year, z_j01_cf) %>%
  mutate(scenario = "C: Baseline (observed prescribing)")

z_cf_all <- bind_rows(z_cf_A, z_cf_B, z_cf_C)

# =============================================================================
# 2. COMPUTE LOGIT SHIFT PER FORECAST ROW PER COUNTERFACTUAL
# =============================================================================

# For each forecast jurisdiction-year, the lag-2 prescribing year is (year - 2).
# Shift = beta * (z_counterfactual_at_lag2 - z_baseline_at_lag2)

forecast_lag2 <- forecast_meta %>%
  mutate(lag2_year = year - 2)

# Join baseline z and counterfactual z by jurisdiction × lag2_year
build_shift <- function(scenario_label) {
  cf <- z_cf_all %>% filter(scenario == scenario_label)
  forecast_lag2 %>%
    left_join(cf %>% rename(year = year, z_cf = z_j01_cf) %>%
                select(jurisdiction, year, z_cf),
              by = c("jurisdiction", "lag2_year" = "year")) %>%
    left_join(z_with_proj %>% rename(z_obs = z_j01),
              by = c("jurisdiction", "lag2_year" = "year")) %>%
    mutate(
      delta_z = z_cf - z_obs,
      scenario = scenario_label
    )
}

shifts_A <- build_shift("A: Hold at 2019 levels")
shifts_B <- build_shift("B: 25% prescribing reduction from 2023")
shifts_C <- build_shift("C: Baseline (observed prescribing)")
shifts <- bind_rows(shifts_A, shifts_B, shifts_C)

cat("\nDelta-z (counterfactual - baseline) summary by scenario, year:\n")
print(shifts %>%
        group_by(scenario, year) %>%
        summarise(mean_delta_z = mean(delta_z), .groups = "drop") %>%
        pivot_wider(names_from = year, values_from = mean_delta_z) %>%
        mutate(across(where(is.numeric), ~round(., 3))))

# =============================================================================
# 3. APPLY SHIFTS TO POSTERIOR FORECAST AND RECOMPUTE EXCEEDANCE
# =============================================================================

# For each scenario, compute counterfactual logit forecast = baseline_logit + beta * delta_z
# Propagate uncertainty in beta by drawing N_BETA samples and combining with
# the 06c posterior (sampled with replacement).

compute_cf_forecast <- function(scenario_label) {
  # Re-key shifts to forecast_meta row order via explicit join
  scen <- shifts %>% filter(scenario == scenario_label) %>%
    select(jurisdiction, year, delta_z)
  shift_df <- forecast_meta %>%
    left_join(scen, by = c("jurisdiction", "year"))

  if (any(is.na(shift_df$delta_z))) {
    stop("delta_z has NA values for scenario: ", scenario_label)
  }

  # Now shift_df rows are in the same order as forecast_meta and post_pct
  delta_z <- shift_df$delta_z

  # Sample N_POST_FC pairs of (forecast_logit_draw, beta_draw)
  fc_draw_idx <- sample(seq_len(N_POST_FC), N_POST_FC, replace = FALSE)
  beta_idx <- sample(seq_len(N_BETA), N_POST_FC, replace = TRUE)

  # cf_logit[i, k] = post_logit[i, fc_draw_idx[k]] + beta[beta_idx[k]] * delta_z[i]
  cf_logit <- matrix(NA_real_, nrow = nrow(shift_df), ncol = N_POST_FC)
  for (i in seq_len(nrow(shift_df))) {
    cf_logit[i, ] <- post_logit[i, fc_draw_idx] +
      beta_samples[beta_idx] * delta_z[i]
  }
  cf_pct <- plogis(cf_logit) * 100

  shift_df %>%
    mutate(
      scenario   = scenario_label,
      mean_pct   = rowMeans(cf_pct),
      median_pct = apply(cf_pct, 1, median),
      lo95       = apply(cf_pct, 1, quantile, 0.025),
      hi95       = apply(cf_pct, 1, quantile, 0.975),
      lo80       = apply(cf_pct, 1, quantile, 0.10),
      hi80       = apply(cf_pct, 1, quantile, 0.90),
      p_exceed5  = apply(cf_pct, 1, function(x) mean(x > 5))
    )
}

cat("\nComputing counterfactual forecasts...\n")
cf_A <- compute_cf_forecast("A: Hold at 2019 levels")
cf_B <- compute_cf_forecast("B: 25% prescribing reduction from 2023")
cf_C <- compute_cf_forecast("C: Baseline (observed prescribing)")

cf_all <- bind_rows(cf_A, cf_B, cf_C)
write_csv(cf_all, "outputs/tables/counterfactual_prescribing_forecasts.csv")
cat("  Saved: outputs/tables/counterfactual_prescribing_forecasts.csv\n")

# =============================================================================
# 4. EXCEEDANCE COMPARISON
# =============================================================================

cat("\n=== Counterfactual P(DS > 5%) at 2029 by scenario, jurisdiction ===\n")
exceed_2029 <- cf_all %>%
  filter(year == 2029) %>%
  select(scenario, jurisdiction, p_exceed5, mean_pct) %>%
  mutate(p_exceed5 = round(p_exceed5, 4),
         mean_pct = round(mean_pct, 3)) %>%
  pivot_wider(names_from = scenario, values_from = c(p_exceed5, mean_pct))
print(exceed_2029)

write_csv(cf_all %>% filter(year == 2029),
          "outputs/tables/counterfactual_exceedance_5pct.csv")
cat("\n  Saved: outputs/tables/counterfactual_exceedance_5pct.csv\n")

# =============================================================================
# 5. FIGURE
# =============================================================================

# Panel A: VIC and NSW counterfactual trajectories
informative <- c("VIC", "NSW")
p_traj <- cf_all %>%
  filter(jurisdiction %in% informative) %>%
  ggplot(aes(x = year, y = mean_pct, colour = scenario, fill = scenario)) +
  geom_ribbon(aes(ymin = lo95, ymax = hi95), alpha = 0.12, colour = NA) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  geom_hline(yintercept = 5, linetype = "dotted",
             colour = "red", linewidth = 0.5) +
  facet_wrap(~ jurisdiction, ncol = 2) +
  scale_colour_brewer(palette = "Set2") +
  scale_fill_brewer(palette = "Set2") +
  labs(title = "Counterfactual prescribing scenarios — forecast trajectories",
       subtitle = "Ribbons = 95% credible interval; red dotted = WHO 5% threshold",
       x = NULL, y = "Ceftriaxone DS (%)",
       colour = NULL, fill = NULL) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom",
        legend.text = element_text(size = 8))

# Panel B: 2029 exceedance by scenario
p_exceed <- cf_all %>%
  filter(year == 2029) %>%
  ggplot(aes(x = jurisdiction, y = p_exceed5, fill = scenario)) +
  geom_col(position = position_dodge(width = 0.85), width = 0.75) +
  scale_fill_brewer(palette = "Set2") +
  scale_y_continuous(labels = scales::percent_format(1)) +
  labs(title = "P(DS > 5%) at 2029 by counterfactual scenario",
       x = NULL, y = "Posterior P(DS > 5%)",
       fill = NULL) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom",
        legend.text = element_text(size = 8))

p_combined <- p_traj / p_exceed +
  plot_layout(heights = c(1.5, 1)) +
  plot_annotation(
    title = "Counterfactual prescribing forecasts",
    subtitle = "Lag-2 J01 standardised prescribing applied as additive logit shift to 06c posterior",
    theme = theme(plot.title = element_text(face = "bold"))
  )

ggsave("outputs/figures/fig_counterfactual_prescribing.png",
       p_combined, width = 11, height = 9, dpi = 300, bg = "white")
cat("  Saved: outputs/figures/fig_counterfactual_prescribing.png\n")

cat("\n=== 07b: Counterfactual prescribing complete ===\n")
