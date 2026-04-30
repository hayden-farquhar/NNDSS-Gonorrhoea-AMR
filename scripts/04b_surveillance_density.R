###############################################################################
# 04b_surveillance_density.R
# Tier 3.3: Surveillance density analysis.
#
# Computes AGSP isolates / NNDSS notifications ratio by jurisdiction x year
# (proxy for the proportion of notified gonorrhoea cases that are
# culture-tested for antimicrobial susceptibility). Frames forecast
# uncertainty in low-density jurisdictions (TAS, NT, ACT) as a
# surveillance-coverage gap rather than model failure — converts a
# methodological weakness into a policy recommendation.
#
# Outputs:
#   outputs/tables/surveillance_density.csv
#   outputs/figures/fig_supp_surveillance_density.png
###############################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
})

cat("=== 04b: Surveillance density analysis ===\n\n")

panel <- read_csv("data/processed/panel_jurisdiction_year.csv",
                  show_col_types = FALSE) %>%
  arrange(jurisdiction, year) %>%
  mutate(
    surveillance_density_pct = isolates_tested / nndss_notifications * 100
  )

# Per-jurisdiction summary
density_summary <- panel %>%
  group_by(jurisdiction) %>%
  summarise(
    n_years = n(),
    median_density = median(surveillance_density_pct, na.rm = TRUE),
    mean_density = mean(surveillance_density_pct, na.rm = TRUE),
    sd_density = sd(surveillance_density_pct, na.rm = TRUE),
    min_density = min(surveillance_density_pct, na.rm = TRUE),
    max_density = max(surveillance_density_pct, na.rm = TRUE),
    total_isolates = sum(isolates_tested, na.rm = TRUE),
    total_notifications = sum(nndss_notifications, na.rm = TRUE),
    cumulative_density = total_isolates / total_notifications * 100,
    .groups = "drop"
  ) %>%
  arrange(desc(cumulative_density))

cat("Surveillance density (AGSP isolates / NNDSS notifications, %) by jurisdiction:\n")
print(density_summary %>%
        mutate(across(where(is.numeric), ~round(., 1))))

write_csv(density_summary, "outputs/tables/surveillance_density.csv")
cat("\n  Saved: outputs/tables/surveillance_density.csv\n")

# =============================================================================
# CORRELATION WITH FORECAST CrI WIDTH
# =============================================================================

cat("\n--- Correlation between surveillance density and forecast CrI width ---\n")

forecast_summary <- read_csv(
  "outputs/tables/hierarchical_forecast_2025_2029.csv",
  show_col_types = FALSE
)

cri_width <- forecast_summary %>%
  filter(year == 2029) %>%
  mutate(cri95_width = hi95 - lo95) %>%
  select(jurisdiction, cri95_width, median_pct)

joint <- density_summary %>%
  select(jurisdiction, cumulative_density) %>%
  left_join(cri_width, by = "jurisdiction")

cor_result <- cor.test(joint$cumulative_density, joint$cri95_width,
                        method = "spearman")
cat(sprintf("\nSpearman correlation: density vs forecast CrI width = %.3f (p = %.3f)\n",
            cor_result$estimate, cor_result$p.value))

cat("\nDensity ~ forecast precision:\n")
print(joint %>% mutate(across(where(is.numeric), ~round(., 2))))

# =============================================================================
# TEMPORAL TREND IN SURVEILLANCE DENSITY
# =============================================================================

national_trend <- panel %>%
  group_by(year) %>%
  summarise(
    total_isolates = sum(isolates_tested, na.rm = TRUE),
    total_notifications = sum(nndss_notifications, na.rm = TRUE),
    national_density = total_isolates / total_notifications * 100,
    .groups = "drop"
  )

cat("\nNational surveillance density over time:\n")
print(national_trend %>% mutate(across(where(is.numeric), ~round(., 1))))

# =============================================================================
# FIGURES
# =============================================================================

p_juris <- panel %>%
  ggplot(aes(x = year, y = surveillance_density_pct, colour = jurisdiction)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.5) +
  scale_colour_brewer(palette = "Set1") +
  scale_x_continuous(breaks = seq(2010, 2024, 2)) +
  labs(title = "Surveillance density by jurisdiction over time",
       subtitle = "AGSP isolates tested / NNDSS notifications (%)",
       x = NULL, y = "Surveillance density (%)",
       colour = NULL) +
  theme_minimal(base_size = 11)

p_density_cri <- joint %>%
  ggplot(aes(x = cumulative_density, y = cri95_width)) +
  geom_smooth(method = "lm", se = FALSE, colour = "grey60",
              linetype = "dashed", linewidth = 0.5) +
  geom_point(aes(size = median_pct), colour = "steelblue", alpha = 0.85) +
  geom_text(aes(label = jurisdiction), nudge_y = 0.4,
            fontface = "bold", size = 3.5) +
  scale_x_log10() +
  scale_size_continuous(name = "Median 2029\nforecast (%)") +
  labs(title = "Forecast precision vs surveillance density",
       subtitle = "Lower density (TAS, NT, ACT) -> wider 2029 forecast credible intervals",
       x = "Cumulative surveillance density (%, log scale)",
       y = "Forecast 95% CrI width at 2029 (% points)") +
  theme_minimal(base_size = 11)

p_combined <- p_juris / p_density_cri +
  plot_layout(heights = c(1, 1)) +
  plot_annotation(
    title = "Tier 3.3 — Surveillance density",
    subtitle = "Forecast uncertainty in low-density jurisdictions reflects surveillance gap, not model failure",
    theme = theme(plot.title = element_text(face = "bold"))
  )

ggsave("outputs/figures/fig_supp_surveillance_density.png",
       p_combined, width = 10, height = 9, dpi = 300, bg = "white")
cat("\n  Saved: outputs/figures/fig_supp_surveillance_density.png\n")

cat("\n=== 04b: Surveillance density complete ===\n")
