###############################################################################
# 09_decision_analytic.R
# Tier 1.3: Decision-analytic anchor for the scenario-anchored clinical
# implications. Replaces the previous "prioritise culture over NAT" framing
# (which the Sexual Health AE flagged as too broad) with quantified,
# threshold-based recommendations.
#
# Quantities computed (per posterior sample, jurisdiction, forecast year):
#
#   1. NUMBER NEEDED TO SCREEN (NNS) to detect one resistant case
#      NNS = 1 / P(DS)
#
#   2. EXPECTED INEFFECTIVE-EMPIRICAL-CEFTRIAXONE EVENTS per 100k
#      = notification_rate * P(DS)
#
#   3. EXPECTED-VALUE-OF-INFORMATION (EVoI) for adding routine culture
#      to NAAT in MSM screening:
#      Cost of adding culture to NAAT for each test = c_culture (~ AUD 35)
#      Expected benefit per test = P(DS) * (cost of treatment failure
#                                  + QALY decrement * willingness-to-pay)
#      Threshold P(DS) above which EVoI > 0:
#         P*(DS) = c_culture / (c_failure + WTP * QALY_decrement)
#
# Cost inputs (AUD; sources noted):
#   c_culture          35     # AGSP / MBS schedule, ballpark
#   c_failure         500     # Cost of treatment failure cycle:
#                              # second consultation + repeat antibiotic
#                              # course + ToC NAAT (MBS schedule estimates)
#   QALY_decrement     0.005  # Disutility of treatment failure event
#                              # (1-2 weeks of symptoms; published)
#   WTP            50000      # ICER threshold (PBAC standard)
#
# Threshold P*(DS) = 35 / (500 + 50000 * 0.005) = 35 / 750 = 0.0467 (~4.7%)
# i.e. once jurisdiction-level P(DS) exceeds ~4.7%, adding routine culture
# in MSM screening becomes cost-effective at the standard PBAC threshold.
#
# These cost inputs are conservative ballparks; sensitivity analysis varies
# c_failure (250, 500, 1000) and QALY_decrement (0.001, 0.005, 0.02).
#
# Outputs:
#   outputs/tables/decision_analytic_thresholds.csv
#   outputs/tables/decision_analytic_summary.csv
#   outputs/figures/fig_decision_threshold.png
###############################################################################

suppressPackageStartupMessages({
  library(tidyverse)
})

cat("=== 09: Decision-analytic anchor ===\n\n")

set.seed(42)

# Cost inputs (AUD; document in Methods)
COST_CULTURE     <- 35
COST_FAILURE     <- 500
QALY_DECREMENT   <- 0.005
WTP_PER_QALY     <- 50000   # PBAC standard

# Cost-effectiveness threshold for adding culture to NAAT
P_THRESHOLD <- COST_CULTURE / (COST_FAILURE + WTP_PER_QALY * QALY_DECREMENT)
cat(sprintf("Cost-effectiveness threshold P*(DS) = %.4f (%.2f%%)\n",
            P_THRESHOLD, P_THRESHOLD * 100))

# Sensitivity thresholds
sens_grid <- expand_grid(
  c_failure = c(250, 500, 1000),
  qaly_dec  = c(0.001, 0.005, 0.02)
) %>%
  mutate(
    p_threshold = COST_CULTURE / (c_failure + WTP_PER_QALY * qaly_dec)
  )
cat("\nSensitivity P* under varying assumptions:\n")
print(sens_grid %>% mutate(p_threshold = round(p_threshold * 100, 2)))

# =============================================================================
# 1. LOAD POSTERIOR & POPULATION SCALING
# =============================================================================

post <- readRDS("outputs/tables/hierarchical_forecast_posterior.rds")
forecast_meta <- post$forecast_meta
post_pct <- post$post_pct
N_POST <- post$n_post

panel <- read_csv("data/processed/panel_jurisdiction_year.csv",
                  show_col_types = FALSE)

notif_baseline <- panel %>%
  filter(year >= 2020 & year <= 2024) %>%
  group_by(jurisdiction) %>%
  summarise(
    mean_rate = mean(notification_rate, na.rm = TRUE),
    last_erp  = erp[which.max(year)],
    .groups = "drop"
  )

# =============================================================================
# 2. COMPUTE NNS, EXPECTED EVENTS, ABOVE-THRESHOLD INDICATOR PER DRAW
# =============================================================================

# Per posterior draw: P(DS) is post_pct / 100
p_ds_post <- post_pct / 100         # [n_forecast x N_POST]

# NNS per draw (with cap at 1e6 for numerical stability)
nns_post <- 1 / pmax(p_ds_post, 1e-6)

# Expected ineffective-empirical-ceftriaxone events per 100k per year
# per draw: notif_rate * p_ds * 1 (since rate is per 100k already)
notif_rate_lookup <- forecast_meta %>%
  left_join(notif_baseline %>% select(jurisdiction, mean_rate),
            by = "jurisdiction") %>%
  pull(mean_rate)

expected_events_post <- p_ds_post * notif_rate_lookup
# expected_events_post is [n_forecast x N_POST] with units = events per 100k pop

# Above cost-effectiveness threshold per draw
above_thr_post <- p_ds_post > P_THRESHOLD

# =============================================================================
# 3. SUMMARISE PER JURISDICTION-YEAR
# =============================================================================

summary_long <- forecast_meta %>%
  mutate(
    p_ds_mean       = rowMeans(p_ds_post),
    p_ds_lo95       = apply(p_ds_post, 1, quantile, 0.025),
    p_ds_hi95       = apply(p_ds_post, 1, quantile, 0.975),
    nns_mean        = rowMeans(nns_post),
    nns_lo95        = apply(nns_post, 1, quantile, 0.025),
    nns_hi95        = apply(nns_post, 1, quantile, 0.975),
    events_per_100k_mean = rowMeans(expected_events_post),
    events_per_100k_lo95 = apply(expected_events_post, 1, quantile, 0.025),
    events_per_100k_hi95 = apply(expected_events_post, 1, quantile, 0.975),
    p_above_thr     = rowMeans(above_thr_post)
  )

write_csv(summary_long, "outputs/tables/decision_analytic_thresholds.csv")
cat("\n  Saved: outputs/tables/decision_analytic_thresholds.csv\n")

# =============================================================================
# 4. HEADLINE TABLE FOR DISCUSSION SECTION 5
# =============================================================================

cat("\n=== Decision-analytic headlines (2029) ===\n")
cat(sprintf("\nCost-effectiveness threshold P*(DS) = %.2f%% — above this,\n",
            P_THRESHOLD * 100))
cat("adding routine culture to NAAT in MSM screening becomes\n")
cat("cost-effective at the PBAC AUD 50,000/QALY threshold.\n\n")

cat("Posterior probability that jurisdiction-level P(DS) exceeds the\n")
cat("cost-effectiveness threshold by year:\n\n")

headlines <- summary_long %>%
  select(jurisdiction, year, p_ds_mean, p_above_thr,
         nns_mean, events_per_100k_mean) %>%
  mutate(
    p_ds_pct = round(p_ds_mean * 100, 2),
    p_above_thr = round(p_above_thr, 3),
    nns_mean = round(nns_mean, 0),
    events_per_100k = round(events_per_100k_mean, 1)
  ) %>%
  select(jurisdiction, year, p_ds_pct, p_above_thr,
         nns_mean, events_per_100k) %>%
  arrange(jurisdiction, year)

print(headlines, n = 40)

# Year-by-year summary for VIC/NSW
cat("\n--- VIC and NSW: P(culture-cost-effective) by year ---\n")
summary_long %>%
  filter(jurisdiction %in% c("VIC", "NSW")) %>%
  select(jurisdiction, year, p_ds_mean, p_above_thr) %>%
  mutate(
    p_ds_pct = round(p_ds_mean * 100, 3),
    p_above_thr = round(p_above_thr, 3)
  ) %>%
  select(jurisdiction, year, p_ds_pct, p_above_thr) %>%
  pivot_wider(names_from = jurisdiction,
              values_from = c(p_ds_pct, p_above_thr),
              names_glue = "{jurisdiction}_{.value}") %>%
  print()

write_csv(headlines, "outputs/tables/decision_analytic_summary.csv")
cat("\n  Saved: outputs/tables/decision_analytic_summary.csv\n")

# =============================================================================
# 5. FIGURE: P(culture cost-effective) by jurisdiction-year
# =============================================================================

p_ce <- summary_long %>%
  ggplot(aes(x = year, y = p_above_thr, colour = jurisdiction)) +
  geom_hline(yintercept = c(0.05, 0.10, 0.20),
             linetype = "dotted", colour = "grey60", linewidth = 0.4) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  scale_y_continuous(limits = c(0, NA), labels = scales::percent_format(1)) +
  scale_colour_brewer(palette = "Set1") +
  labs(title = "Probability that adding culture to NAAT in MSM screening is cost-effective",
       subtitle = sprintf("Threshold P*(DS) = %.2f%% at AUD 50,000/QALY", P_THRESHOLD * 100),
       x = NULL, y = "Posterior P( P[DS] > P* )",
       colour = NULL) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom")

# Sensitivity to cost inputs
sens_data <- expand_grid(
  c_failure = c(250, 500, 1000),
  qaly_dec  = c(0.001, 0.005, 0.02),
  jurisdiction = unique(forecast_meta$jurisdiction),
  year = unique(forecast_meta$year)
) %>%
  mutate(
    p_threshold = COST_CULTURE / (c_failure + WTP_PER_QALY * qaly_dec)
  )

# For each cost combo, compute P( P[DS] > p_threshold )
sens_results <- sens_data %>%
  rowwise() %>%
  mutate(
    p_above = {
      idx <- which(forecast_meta$jurisdiction == jurisdiction &
                     forecast_meta$year == year)
      mean(p_ds_post[idx, ] > p_threshold)
    }
  ) %>%
  ungroup() %>%
  mutate(
    cost_label = sprintf("c_fail=%d, QALY_dec=%.3f", c_failure, qaly_dec)
  )

p_sens <- sens_results %>%
  filter(jurisdiction %in% c("VIC", "NSW")) %>%
  filter(year == 2029) %>%
  ggplot(aes(x = cost_label, y = p_above, fill = jurisdiction)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  scale_fill_manual(values = c(VIC = "#377EB8", NSW = "#E41A1C")) +
  scale_y_continuous(labels = scales::percent_format(1)) +
  coord_flip() +
  labs(title = "Sensitivity to cost-effectiveness inputs (2029)",
       x = NULL, y = "P( P[DS] > P* | costs ) — VIC and NSW",
       fill = NULL) +
  theme_minimal(base_size = 10) +
  theme(legend.position = "bottom")

library(patchwork)
p_combined <- p_ce / p_sens + plot_layout(heights = c(2, 1))

ggsave("outputs/figures/fig_decision_threshold.png",
       p_combined, width = 11, height = 9, dpi = 300, bg = "white")
cat("  Saved: outputs/figures/fig_decision_threshold.png\n")

cat("\n=== 09: Decision-analytic anchor complete ===\n")
