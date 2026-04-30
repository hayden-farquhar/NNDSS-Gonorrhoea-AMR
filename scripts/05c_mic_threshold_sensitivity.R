###############################################################################
# 05c_mic_threshold_sensitivity.R
# Tier 3.1: MIC threshold redefinition sensitivity analyses.
#
# The 2022 WHO redefinition of ceftriaxone decreased susceptibility from
# MIC >= 0.06 to MIC >= 0.125 mg/L creates a known structural break in
# the surveillance series. The primary 06c hierarchical Bayesian forecast
# already absorbs this via a fixed-effect post2022 indicator. This script
# tests robustness via three sensitivities:
#
#   3.1a — Pre-redefinition only (truncate to 2010-2021, all under
#          MIC >= 0.06 definition). Refit hierarchical RW1 model. Test
#          whether VIC/NSW elevation persists.
#
#   3.1b — Retroactive redefinition: NOT FEASIBLE in current data.
#          Would require raw AGSP MIC histograms (proportion of isolates
#          at each MIC strata) to recompute pre-2022 DS using >=0.125
#          definition. Project data has only DS proportions, not full
#          MIC distributions. Documented as a limitation.
#
#   3.1c — No structural-break term: refit primary spec without the
#          post2022 fixed effect, project forward. This isolates the
#          contribution of the redefinition adjustment. Compare exceedance
#          probabilities to primary.
#
# Outputs:
#   outputs/tables/mic_redefinition_sensitivity.csv
#   outputs/figures/fig_supp_mic_sensitivity.png
###############################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(INLA)
  library(patchwork)
})

cat("=== 05c: MIC threshold redefinition sensitivity ===\n\n")

set.seed(42)
N_POST <- 1000
FORECAST_YEARS <- 2025:2029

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

build_data <- function(panel_subset, with_post2022 = TRUE) {
  fc <- expand_grid(year = FORECAST_YEARS, jurisdiction = jurisdictions) %>%
    mutate(
      post2022 = if (with_post2022) 1L else 0L,
      ceftriaxone_ds_n = NA_integer_,
      isolates_tested = NA_integer_,
      jurisdiction_id = match(jurisdiction, jurisdictions)
    )
  yr_min <- min(c(panel_subset$year, fc$year))
  bind_rows(
    panel_subset %>% select(year, jurisdiction, jurisdiction_id, post2022,
                            ceftriaxone_ds_n, isolates_tested),
    fc
  ) %>%
    mutate(
      jur_int = jurisdiction_id,
      yr_factor = year - yr_min + 1,
      isolates_for_inla = if_else(is.na(isolates_tested), 1L, isolates_tested)
    )
}

fit_one <- function(data_inla, with_post2022 = TRUE) {
  formula <- if (with_post2022) {
    ceftriaxone_ds_n ~ 1 + post2022 +
      f(jur_int, model = "iid", hyper = prior_iid_int) +
      f(yr_factor, model = "rw1", hyper = prior_rw1,
        constr = TRUE, scale.model = TRUE)
  } else {
    ceftriaxone_ds_n ~ 1 +
      f(jur_int, model = "iid", hyper = prior_iid_int) +
      f(yr_factor, model = "rw1", hyper = prior_rw1,
        constr = TRUE, scale.model = TRUE)
  }
  inla(
    formula,
    family = "binomial", Ntrials = isolates_for_inla, data = data_inla,
    control.predictor = list(link = 1, compute = TRUE),
    control.compute = list(config = TRUE, dic = TRUE, waic = TRUE),
    control.fixed = list(mean = 0, prec = 0.1,
                         mean.intercept = 0, prec.intercept = 0.1),
    verbose = FALSE
  )
}

extract_predictions <- function(fit, data_inla, n_post = N_POST) {
  ps <- inla.posterior.sample(n_post, fit, seed = 42L)
  forecast_idx <- which(is.na(data_inla$ceftriaxone_ds_n))
  forecast_meta <- data_inla[forecast_idx,
                              c("jurisdiction", "year", "post2022")]
  pred_names <- paste0("Predictor:", forecast_idx)
  post_logit <- vapply(ps, function(s) s$latent[pred_names, 1],
                       numeric(length(forecast_idx)))
  post_pct <- plogis(post_logit) * 100

  forecast_meta %>%
    mutate(
      median_pct = apply(post_pct, 1, median),
      lo95       = apply(post_pct, 1, quantile, 0.025),
      hi95       = apply(post_pct, 1, quantile, 0.975),
      p_exceed5  = apply(post_pct, 1, function(x) mean(x > 5))
    )
}

# =============================================================================
# 3.1a — PRE-REDEFINITION ONLY
# =============================================================================

cat("--- 3.1a: Pre-redefinition (2010-2021) only ---\n")
panel_pre <- panel %>% filter(year <= 2021)
data_a <- build_data(panel_pre, with_post2022 = FALSE)  # no post-2022 in data
fit_a <- fit_one(data_a, with_post2022 = FALSE)
cat(sprintf("  WAIC = %.2f\n", fit_a$waic$waic))
cat(sprintf("  Intercept: %.3f\n",
            fit_a$summary.fixed["(Intercept)", "mean"]))
preds_a <- extract_predictions(fit_a, data_a) %>%
  mutate(spec = "3.1a: pre-redefinition only (MIC >= 0.06)")

# Jurisdiction baseline elevation
jur_eff_a <- tibble(
  jurisdiction = jurisdictions,
  effect_a = fit_a$summary.random$jur_int$mean[seq_along(jurisdictions)],
  lo_a = fit_a$summary.random$jur_int$`0.025quant`[seq_along(jurisdictions)],
  hi_a = fit_a$summary.random$jur_int$`0.975quant`[seq_along(jurisdictions)]
)
cat("\nJurisdiction baseline effects (3.1a, MIC >= 0.06):\n")
print(jur_eff_a %>% mutate(across(where(is.numeric), ~round(., 3))) %>%
        arrange(desc(effect_a)))

# =============================================================================
# 3.1b — RETROACTIVE REDEFINITION (NOT FEASIBLE)
# =============================================================================

cat("\n--- 3.1b: Retroactive redefinition ---\n")
cat("  NOT FEASIBLE: project data lacks raw AGSP MIC histograms.\n")
cat("  Documented as limitation. Skipping.\n")

# =============================================================================
# 3.1c — NO POST-2022 STRUCTURAL BREAK TERM
# =============================================================================

cat("\n--- 3.1c: Refit without post2022 fixed effect (full data) ---\n")
data_c <- build_data(panel, with_post2022 = FALSE)
# When with_post2022 = FALSE, forecast rows have post2022 = 0L by build_data;
# but the formula doesn't use it, so it's fine — model treats observed +
# forecast rows identically except for missingness on outcome.
fit_c <- fit_one(data_c, with_post2022 = FALSE)
cat(sprintf("  WAIC = %.2f\n", fit_c$waic$waic))
preds_c <- extract_predictions(fit_c, data_c) %>%
  mutate(spec = "3.1c: no post2022 fixed effect (MIC change ignored)")

# =============================================================================
# PRIMARY (06c reference, with post2022)
# =============================================================================

cat("\n--- Primary: 06c reference (with post2022) ---\n")
data_p <- build_data(panel, with_post2022 = TRUE)
fit_p <- fit_one(data_p, with_post2022 = TRUE)
cat(sprintf("  WAIC = %.2f\n", fit_p$waic$waic))
cat(sprintf("  post2022 effect: %.3f (%.3f to %.3f)\n",
            fit_p$summary.fixed["post2022", "mean"],
            fit_p$summary.fixed["post2022", "0.025quant"],
            fit_p$summary.fixed["post2022", "0.975quant"]))
preds_p <- extract_predictions(fit_p, data_p) %>%
  mutate(spec = "Primary (06c): with post2022 fixed effect")

# =============================================================================
# COMBINE AND COMPARE
# =============================================================================

all_preds <- bind_rows(preds_a, preds_c, preds_p)
write_csv(all_preds, "outputs/tables/mic_redefinition_sensitivity.csv")
cat("\n  Saved: outputs/tables/mic_redefinition_sensitivity.csv\n")

cat("\n=== P(DS > 5%) at 2029 by spec, jurisdiction (VIC, NSW) ===\n")
all_preds %>%
  filter(jurisdiction %in% c("VIC", "NSW"), year == 2029) %>%
  select(spec, jurisdiction, median_pct, hi95, p_exceed5) %>%
  mutate(across(where(is.numeric), ~round(., 4))) %>%
  arrange(jurisdiction, spec) %>%
  print()

cat("\n=== Maximum P(DS > 5%) over all jurisdictions and years by spec ===\n")
all_preds %>%
  group_by(spec) %>%
  summarise(
    max_p_exceed = max(p_exceed5),
    where = paste(jurisdiction[which.max(p_exceed5)],
                  year[which.max(p_exceed5)], sep = "_"),
    .groups = "drop"
  ) %>%
  mutate(max_p_exceed = round(max_p_exceed, 4)) %>%
  print()

# =============================================================================
# FIGURE
# =============================================================================

p_compare <- all_preds %>%
  filter(jurisdiction %in% c("VIC", "NSW")) %>%
  ggplot(aes(x = year, y = median_pct, colour = spec, fill = spec)) +
  geom_ribbon(aes(ymin = lo95, ymax = hi95), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  geom_hline(yintercept = 5, linetype = "dotted",
             colour = "red", linewidth = 0.5) +
  facet_wrap(~ jurisdiction, ncol = 2) +
  scale_colour_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  labs(title = "MIC redefinition sensitivity — forecast trajectories",
       subtitle = "Primary spec absorbs MIC redefinition via post2022 fixed effect; sensitivities refit under alternate assumptions",
       x = NULL, y = "Ceftriaxone DS (%)",
       colour = NULL, fill = NULL) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom",
        legend.text = element_text(size = 8))

p_exceed <- all_preds %>%
  filter(year == 2029) %>%
  ggplot(aes(x = jurisdiction, y = p_exceed5, fill = spec)) +
  geom_col(position = position_dodge(0.85), width = 0.75) +
  scale_fill_brewer(palette = "Dark2") +
  scale_y_continuous(labels = scales::percent_format(1)) +
  labs(title = "P(DS > 5%) at 2029 by sensitivity spec",
       x = NULL, y = "P(DS > 5%)", fill = NULL) +
  theme_minimal(base_size = 10) +
  theme(legend.position = "bottom",
        legend.text = element_text(size = 8))

p_combined <- p_compare / p_exceed +
  plot_layout(heights = c(1.5, 1)) +
  plot_annotation(
    title = "Tier 3.1 — MIC redefinition sensitivity",
    theme = theme(plot.title = element_text(face = "bold"))
  )

ggsave("outputs/figures/fig_supp_mic_sensitivity.png",
       p_combined, width = 11, height = 9, dpi = 300, bg = "white")
cat("\n  Saved: outputs/figures/fig_supp_mic_sensitivity.png\n")

cat("\n=== 05c: MIC threshold sensitivity complete ===\n")
