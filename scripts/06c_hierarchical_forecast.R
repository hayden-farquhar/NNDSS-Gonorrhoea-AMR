###############################################################################
# 06c_hierarchical_forecast.R
# Tier 1.1 (and 2.5): Hierarchical Bayesian forecast for ceftriaxone DS
#
# Replaces the per-jurisdiction bootstrap logistic-growth forecast in
# 06_resistance_forecasting.R with a single hierarchical Bayesian model
# implemented in R-INLA. Random intercepts and slopes by jurisdiction;
# fixed effect for MIC redefinition (2022 WHO change from >=0.06 to >=0.125).
#
# Model specification (logit binomial with RW1 temporal trend):
#   y_it ~ Binomial(n_it, p_it)
#   logit(p_it) = alpha + alpha_i + gamma_t + delta * post2022_t
#   alpha_i ~ N(0, sigma_alpha^2)            # jurisdiction baseline
#   gamma_t ~ RW1                            # flexible national trend
#
# Where:
#   y_it          = ceftriaxone_ds_n  (DS isolate count, jurisdiction i, year t)
#   n_it          = isolates_tested
#   post2022_t    = 1 if year >= 2022 else 0  (MIC redefinition indicator)
#   alpha         = global intercept
#   delta         = MIC redefinition level shift (post-2022 - pre-2022)
#   alpha_i       = jurisdiction-specific baseline deviation
#   gamma_t       = national year-specific deviation (random walk first order)
#
# Specification chosen after sensitivity comparison (06c_sensitivity_specs.R):
#   Linear-trend specification: WAIC = 2649.6
#   RW1 specification:           WAIC =  714.9    <-- DECISIVE improvement
# The data have clear non-linear temporal structure (peak 2013, decline
# 2014-2021, plateau post-2022 with 2024 uptick) that linear trends cannot
# capture. RW1 is also internally consistent with the BYM2 spatial model
# already used in the manuscript.
#
# Forecasts (2025-2029) project with post2022 = 1 (current MIC definition),
# so the predicted proportions are on the WHO 5% threshold scale directly.
# Forecast years are added to the RW1 sequence; INLA propagates RW1 random
# innovations forward, producing widening forecast credible intervals that
# reflect both posterior uncertainty in past gamma_t and the random-walk
# variance going forward.
#
# Outputs:
#   outputs/tables/hierarchical_forecast_2025_2029.csv      - posterior summaries
#   outputs/tables/hierarchical_forecast_posterior.rds      - 2000 posterior samples
#   outputs/tables/hierarchical_threshold_exceedance.csv    - P(>3%), P(>5%), P(>10%)
#   outputs/tables/probabilistic_ranking.csv                - Tier 2.5 rankings
#   outputs/tables/hierarchical_model_diagnostics.csv       - hyperparameters, fit
#   outputs/figures/fig_hierarchical_forecast.png           - main-text Figure 1
#   outputs/figures/fig_supp_hierarchical_diagnostics.png   - PIT, residuals, etc.
###############################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(INLA)
  library(patchwork)
})

cat("=== 06c: Hierarchical Bayesian forecast ===\n\n")

set.seed(42)
N_POST <- 2000          # number of posterior samples for downstream
FORECAST_YEARS <- 2025:2029
THRESHOLDS_PCT <- c(3, 5, 10)

# =============================================================================
# 0. LOAD DATA
# =============================================================================

panel <- read_csv("data/processed/panel_jurisdiction_year.csv",
                  show_col_types = FALSE) %>%
  arrange(jurisdiction, year)

panel <- panel %>%
  mutate(
    post2022 = as.integer(year >= 2022),
    ceftriaxone_ds_n = round(ceftriaxone_ds_n),
    isolates_tested = round(isolates_tested)
  )

jurisdictions <- sort(unique(panel$jurisdiction))
n_jur <- length(jurisdictions)

cat("Panel:", nrow(panel), "rows;", n_jur, "jurisdictions x",
    length(unique(panel$year)), "years\n")

# Build forecast scaffold
forecast_scaffold <- expand_grid(
  year = FORECAST_YEARS,
  jurisdiction = jurisdictions
) %>%
  mutate(
    post2022 = 1L,
    ceftriaxone_ds_n = NA_integer_,
    isolates_tested = NA_integer_,
    jurisdiction_id = match(jurisdiction, jurisdictions)
  )

# Stack observed + forecast rows for INLA prediction
data_inla <- bind_rows(
  panel %>% select(year, jurisdiction, jurisdiction_id, post2022,
                   ceftriaxone_ds_n, isolates_tested),
  forecast_scaffold
) %>%
  mutate(
    jur_int = jurisdiction_id,
    yr_factor = year - min(year) + 1   # RW1 index
  )

# For forecast rows, INLA needs a non-NA Ntrials; the value doesn't affect
# posterior of the linear predictor (which is what we care about).
data_inla <- data_inla %>%
  mutate(
    isolates_for_inla = if_else(is.na(isolates_tested), 1L, isolates_tested)
  )

cat("Data for INLA: ", nrow(data_inla), "rows (", nrow(panel), "observed +",
    nrow(forecast_scaffold), "forecast)\n\n", sep = "")

# =============================================================================
# 1. FIT HIERARCHICAL MODEL
# =============================================================================

cat("Fitting hierarchical binomial logit model in INLA...\n")

# Weakly-informative PC priors:
#   intercept SD ~ 2 on logit scale (allows jurisdiction baselines plausibly +-2 logit units)
#   RW1 SD ~ 1 on logit scale per year (allows large year-to-year shifts)
prior_iid_int <- list(prec = list(prior = "pc.prec",
                                  param = c(2, 0.05)))    # P(SD > 2) = 0.05
prior_rw1     <- list(prec = list(prior = "pc.prec",
                                  param = c(1, 0.05)))    # P(SD > 1) = 0.05

formula <- ceftriaxone_ds_n ~ 1 + post2022 +
  f(jur_int, model = "iid", hyper = prior_iid_int) +
  f(yr_factor, model = "rw1", hyper = prior_rw1,
    constr = TRUE, scale.model = TRUE)

t0 <- Sys.time()
fit <- inla(
  formula,
  family = "binomial",
  Ntrials = isolates_for_inla,
  data = data_inla,
  control.predictor = list(link = 1, compute = TRUE),
  control.compute = list(config = TRUE, dic = TRUE, waic = TRUE, cpo = TRUE),
  control.fixed = list(mean = 0, prec = 0.1,
                       mean.intercept = 0, prec.intercept = 0.1),
  verbose = FALSE
)
fit_time <- difftime(Sys.time(), t0, units = "secs")
cat(sprintf("  INLA fit completed in %.1f sec\n", as.numeric(fit_time)))

cat("\nFixed effects (posterior):\n")
print(round(fit$summary.fixed, 4))

cat("\nHyperparameters (precision and SD):\n")
hyperpars <- fit$summary.hyperpar
hyperpars$sd_estimate <- 1 / sqrt(hyperpars$mean)
print(round(hyperpars, 4))

cat(sprintf("\nDIC = %.2f, WAIC = %.2f, log marginal likelihood = %.2f\n",
            fit$dic$dic, fit$waic$waic, fit$mlik[1, 1]))

# =============================================================================
# 2. POSTERIOR SAMPLING FOR FORECASTS
# =============================================================================

cat("\nDrawing", N_POST, "posterior samples...\n")
t0 <- Sys.time()
post_samples <- inla.posterior.sample(N_POST, fit, seed = 42L)
sample_time <- difftime(Sys.time(), t0, units = "secs")
cat(sprintf("  Posterior sampling completed in %.1f sec\n",
            as.numeric(sample_time)))

# Identify forecast row indices in INLA's prediction structure
forecast_idx <- which(is.na(data_inla$ceftriaxone_ds_n))
forecast_meta <- data_inla[forecast_idx,
                            c("jurisdiction", "year", "post2022")]

# Extract linear predictor draws from each posterior sample for forecast rows
# inla.posterior.sample returns latent.field including Predictor.{idx} entries
extract_predictor <- function(s, idx) {
  pred_names <- paste0("Predictor:", idx)
  s$latent[pred_names, 1]
}

post_logit <- vapply(post_samples,
                     extract_predictor,
                     numeric(length(forecast_idx)),
                     idx = forecast_idx)
# post_logit is [n_forecast_rows x N_POST]

post_pct <- plogis(post_logit) * 100  # convert to percentage

# Label rows by jurisdiction_year for downstream lookup
dimnames(post_pct) <- list(
  paste(forecast_meta$jurisdiction, forecast_meta$year, sep = "_"),
  paste0("draw_", 1:N_POST)
)

# =============================================================================
# 3. POSTERIOR SUMMARIES (mean, median, CrIs)
# =============================================================================

cat("\nComputing posterior summaries...\n")

forecast_summary <- forecast_meta %>%
  mutate(
    mean_pct   = rowMeans(post_pct),
    median_pct = apply(post_pct, 1, median),
    sd_pct     = apply(post_pct, 1, sd),
    lo50       = apply(post_pct, 1, quantile, 0.25),
    hi50       = apply(post_pct, 1, quantile, 0.75),
    lo80       = apply(post_pct, 1, quantile, 0.10),
    hi80       = apply(post_pct, 1, quantile, 0.90),
    lo95       = apply(post_pct, 1, quantile, 0.025),
    hi95       = apply(post_pct, 1, quantile, 0.975)
  ) %>%
  arrange(jurisdiction, year)

write_csv(forecast_summary,
          "outputs/tables/hierarchical_forecast_2025_2029.csv")
cat("  Saved: outputs/tables/hierarchical_forecast_2025_2029.csv\n")

# =============================================================================
# 4. THRESHOLD EXCEEDANCE PROBABILITIES
# =============================================================================

cat("\nComputing threshold exceedance probabilities...\n")

exceedance <- forecast_meta %>%
  expand_grid(threshold_pct = THRESHOLDS_PCT) %>%
  arrange(jurisdiction, year, threshold_pct) %>%
  mutate(
    p_exceed = pmap_dbl(list(jurisdiction, year, threshold_pct),
                        function(jur, yr, thr) {
                          row_idx <- which(forecast_meta$jurisdiction == jur &
                                             forecast_meta$year == yr)
                          mean(post_pct[row_idx, ] > thr)
                        })
  )

write_csv(exceedance, "outputs/tables/hierarchical_threshold_exceedance.csv")
cat("  Saved: outputs/tables/hierarchical_threshold_exceedance.csv\n")

# Console summary at 5% threshold
cat("\nP(DS > 5%) by jurisdiction-year:\n")
exceedance %>%
  filter(threshold_pct == 5) %>%
  select(jurisdiction, year, p_exceed) %>%
  pivot_wider(names_from = year, values_from = p_exceed,
              names_prefix = "yr_") %>%
  mutate(across(starts_with("yr_"), ~round(., 3))) %>%
  print()

# =============================================================================
# 5. PROBABILISTIC RANKING (TIER 2.5)
# =============================================================================

cat("\nComputing probabilistic jurisdiction rankings...\n")

# For each year and each posterior draw, rank jurisdictions by predicted DS.
# Then compute P(jurisdiction is rank k in year y).

ranking_results <- list()

for (yr in FORECAST_YEARS) {
  yr_idx <- which(forecast_meta$year == yr)
  yr_jurs <- forecast_meta$jurisdiction[yr_idx]
  yr_pct <- post_pct[yr_idx, ]  # [n_jur x N_POST]

  # Rank jurisdictions per draw (rank 1 = highest DS)
  ranks_per_draw <- apply(yr_pct, 2, function(col) rank(-col, ties.method = "average"))
  rownames(ranks_per_draw) <- yr_jurs

  # P(rank == k)
  for (k in 1:n_jur) {
    p_rank_k <- rowMeans(ranks_per_draw == k)
    ranking_results[[length(ranking_results) + 1]] <- tibble(
      jurisdiction = yr_jurs,
      year = yr,
      rank_position = k,
      p_at_rank = p_rank_k
    )
  }
}

ranking <- bind_rows(ranking_results)

# Joint probabilities of interest
p_vic_top <- mean(post_pct["VIC_2029", ] >= apply(post_pct[grep("_2029$", rownames(post_pct)), ], 2, max))
p_nsw_top <- mean(post_pct["NSW_2029", ] >= apply(post_pct[grep("_2029$", rownames(post_pct)), ], 2, max))

# Top-2 = both VIC and NSW are in the top two
year_2029_idx <- grep("_2029$", rownames(post_pct))
ranks_2029 <- apply(post_pct[year_2029_idx, ], 2, function(col) rank(-col, ties.method = "average"))
rownames(ranks_2029) <- forecast_meta$jurisdiction[forecast_meta$year == 2029]
p_vic_nsw_top2 <- mean(ranks_2029["VIC", ] <= 2 & ranks_2029["NSW", ] <= 2)

joint_ranking <- tibble(
  statistic = c("P(VIC = highest in 2029)",
                "P(NSW = highest in 2029)",
                "P(VIC and NSW = top 2 in 2029)"),
  probability = c(p_vic_top, p_nsw_top, p_vic_nsw_top2)
)

cat("\nKey ranking probabilities (2029):\n")
print(joint_ranking %>% mutate(probability = round(probability, 3)))

write_csv(ranking, "outputs/tables/probabilistic_ranking.csv")
write_csv(joint_ranking, "outputs/tables/probabilistic_ranking_joint.csv")
cat("\n  Saved: outputs/tables/probabilistic_ranking.csv\n")
cat("  Saved: outputs/tables/probabilistic_ranking_joint.csv\n")

# =============================================================================
# 6. SAVE POSTERIOR SAMPLES (for downstream Tier 1.3, 1.4)
# =============================================================================

saveRDS(
  list(
    forecast_meta = forecast_meta,
    post_pct = post_pct,                  # [n_forecast_rows x N_POST]
    post_logit = post_logit,
    fixed_effects = fit$summary.fixed,
    hyperparameters = hyperpars,
    formula = deparse(formula),
    n_post = N_POST,
    seed = 42L,
    fit_time_sec = as.numeric(fit_time),
    sample_time_sec = as.numeric(sample_time)
  ),
  "outputs/tables/hierarchical_forecast_posterior.rds"
)
cat("\n  Saved: outputs/tables/hierarchical_forecast_posterior.rds (",
    nrow(forecast_meta), "rows x ", N_POST, "samples )\n", sep = "")

# =============================================================================
# 7. MODEL DIAGNOSTICS TABLE
# =============================================================================

diagnostics <- bind_rows(
  fit$summary.fixed %>%
    rownames_to_column("parameter") %>%
    mutate(type = "fixed_effect"),
  hyperpars %>%
    rownames_to_column("parameter") %>%
    mutate(type = "hyperparameter")
) %>%
  select(type, parameter, mean, sd, `0.025quant`, `0.5quant`, `0.975quant`, sd_estimate)

write_csv(diagnostics, "outputs/tables/hierarchical_model_diagnostics.csv")
cat("  Saved: outputs/tables/hierarchical_model_diagnostics.csv\n")

# =============================================================================
# 8. FIGURE 1: FORECAST TRAJECTORIES (MAIN TEXT)
# =============================================================================

cat("\nGenerating Figure 1 (jurisdiction forecasts)...\n")

# Historical observed (already at the *measured* level; no rescaling)
hist_obs <- panel %>%
  mutate(observed_pct = ceftriaxone_ds_pct,
         period = if_else(post2022 == 1, "Post-2022 (MIC >= 0.125)",
                          "Pre-2022 (MIC >= 0.06)")) %>%
  select(jurisdiction, year, observed_pct, period)

# Forecasts (post-2022 definition)
fc_main <- forecast_summary %>%
  mutate(period = "Forecast (MIC >= 0.125)")

# VIC + NSW main text
informative_jur <- c("VIC", "NSW")

p_main <- ggplot() +
  # historical observed
  geom_point(data = hist_obs %>% filter(jurisdiction %in% informative_jur),
             aes(x = year, y = observed_pct, shape = period),
             size = 2.2, colour = "black") +
  # forecast ribbon (95%)
  geom_ribbon(data = fc_main %>% filter(jurisdiction %in% informative_jur),
              aes(x = year, ymin = lo95, ymax = hi95, fill = jurisdiction),
              alpha = 0.18) +
  # forecast ribbon (80%)
  geom_ribbon(data = fc_main %>% filter(jurisdiction %in% informative_jur),
              aes(x = year, ymin = lo80, ymax = hi80, fill = jurisdiction),
              alpha = 0.30) +
  # forecast median line
  geom_line(data = fc_main %>% filter(jurisdiction %in% informative_jur),
            aes(x = year, y = median_pct, colour = jurisdiction),
            linewidth = 0.9) +
  # 5% WHO threshold
  geom_hline(yintercept = 5, linetype = "dotted",
             colour = "red", linewidth = 0.6) +
  geom_hline(yintercept = 3, linetype = "dotted",
             colour = "grey50", linewidth = 0.4) +
  annotate("text", x = 2027.5, y = 5.2, label = "WHO 5% threshold",
           colour = "red", size = 3, hjust = 0.5) +
  # MIC redefinition divider
  geom_vline(xintercept = 2021.5, linetype = "dashed",
             colour = "grey50", linewidth = 0.3) +
  scale_x_continuous(breaks = seq(2010, 2029, 4), limits = c(2010, 2029)) +
  scale_colour_manual(values = c(VIC = "#377EB8", NSW = "#E41A1C")) +
  scale_fill_manual(values = c(VIC = "#377EB8", NSW = "#E41A1C")) +
  scale_shape_manual(values = c("Pre-2022 (MIC >= 0.06)" = 16,
                                "Post-2022 (MIC >= 0.125)" = 17)) +
  labs(
    title = "Hierarchical Bayesian forecast: VIC and NSW",
    subtitle = "Forecast posterior on current MIC >= 0.125 mg/L definition; WHO 5% treatment-revision threshold shown",
    x = NULL, y = "Ceftriaxone DS (%)",
    colour = NULL, fill = NULL, shape = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom",
        plot.title = element_text(face = "bold"))

# Boundary jurisdictions (supplementary figure)
boundary_jur <- setdiff(jurisdictions, informative_jur)

p_boundary <- ggplot() +
  geom_point(data = hist_obs %>% filter(jurisdiction %in% boundary_jur),
             aes(x = year, y = observed_pct, shape = period),
             size = 1.4, colour = "black") +
  geom_ribbon(data = fc_main %>% filter(jurisdiction %in% boundary_jur),
              aes(x = year, ymin = lo95, ymax = hi95),
              fill = "grey50", alpha = 0.18) +
  geom_line(data = fc_main %>% filter(jurisdiction %in% boundary_jur),
            aes(x = year, y = median_pct),
            colour = "grey20", linewidth = 0.7) +
  geom_hline(yintercept = 5, linetype = "dotted",
             colour = "red", linewidth = 0.4) +
  geom_vline(xintercept = 2021.5, linetype = "dashed",
             colour = "grey50", linewidth = 0.3) +
  facet_wrap(~ jurisdiction, ncol = 3, scales = "free_y") +
  scale_x_continuous(breaks = seq(2010, 2029, 4)) +
  scale_shape_manual(values = c("Pre-2022 (MIC >= 0.06)" = 16,
                                "Post-2022 (MIC >= 0.125)" = 17)) +
  labs(
    title = "Boundary jurisdictions (supplementary)",
    subtitle = "Forecasts under hierarchical Bayesian model; WHO 5% threshold shown for reference",
    x = NULL, y = "Ceftriaxone DS (%)", shape = NULL
  ) +
  theme_minimal(base_size = 9) +
  theme(legend.position = "bottom",
        plot.title = element_text(face = "bold"))

ggsave("outputs/figures/fig_hierarchical_forecast.png",
       p_main, width = 10, height = 6, dpi = 300, bg = "white")
ggsave("outputs/figures/fig_supp_hierarchical_boundary.png",
       p_boundary, width = 10, height = 8, dpi = 300, bg = "white")
cat("  Saved: outputs/figures/fig_hierarchical_forecast.png (main text Fig 1)\n")
cat("  Saved: outputs/figures/fig_supp_hierarchical_boundary.png (supplementary)\n")

# =============================================================================
# 9. POSTERIOR PREDICTIVE CHECK / DIAGNOSTIC FIGURE
# =============================================================================

cat("\nGenerating diagnostic figure...\n")

# In-sample residuals (first nrow(panel) rows correspond to observed data)
n_obs <- nrow(panel)
diag_data <- panel %>%
  mutate(
    fitted_p = fit$summary.fitted.values$mean[1:n_obs],
    observed_p = ceftriaxone_ds_pct / 100,
    pit = fit$cpo$pit[1:n_obs],
    cpo = fit$cpo$cpo[1:n_obs]
  )

p_diag1 <- ggplot(diag_data, aes(x = fitted_p * 100, y = observed_p * 100,
                                  colour = jurisdiction)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
  geom_point(size = 2, alpha = 0.7) +
  scale_colour_brewer(palette = "Set1") +
  labs(title = "Fitted vs observed",
       x = "Fitted (%)", y = "Observed (%)") +
  theme_minimal(base_size = 9) +
  theme(legend.position = "right")

p_diag2 <- ggplot(diag_data, aes(x = pit)) +
  geom_histogram(bins = 20, fill = "steelblue", colour = "white") +
  geom_hline(yintercept = nrow(diag_data) / 20, linetype = "dashed",
             colour = "red") +
  labs(title = "PIT histogram (calibration)",
       x = "PIT", y = "Count") +
  theme_minimal(base_size = 9)

p_diag3 <- ggplot(diag_data, aes(x = -log(cpo))) +
  geom_histogram(bins = 20, fill = "darkorange", colour = "white") +
  labs(title = "log-CPO (predictive density)",
       x = "-log(CPO)", y = "Count") +
  theme_minimal(base_size = 9)

p_diag <- p_diag1 + p_diag2 + p_diag3 +
  plot_layout(ncol = 3) +
  plot_annotation(title = "Hierarchical model diagnostics",
                  subtitle = "Random intercept + slope by jurisdiction; MIC redefinition fixed effect")

ggsave("outputs/figures/fig_supp_hierarchical_diagnostics.png",
       p_diag, width = 13, height = 4, dpi = 300, bg = "white")
cat("  Saved: outputs/figures/fig_supp_hierarchical_diagnostics.png\n")

# =============================================================================
# 10. CONSOLE COMPARISON TO BOOTSTRAP BASELINE
# =============================================================================

cat("\n=== Comparison to bootstrap baseline (06b) ===\n")

baseline <- read_csv("outputs/tables/threshold_exceedance_summary.csv",
                     show_col_types = FALSE) %>%
  filter(year %in% c(2025, 2029))

hier_5pct <- exceedance %>%
  filter(threshold_pct == 5, year %in% c(2025, 2029)) %>%
  select(jurisdiction, year, p_exceed_hier = p_exceed)

cmp <- baseline %>%
  rename(p_exceed_boot = p_exceed) %>%
  left_join(hier_5pct, by = c("jurisdiction", "year")) %>%
  mutate(across(c(p_exceed_boot, p_exceed_hier), ~round(., 3)))

print(cmp)

cat("\n=== 06c: Hierarchical Bayesian forecast complete ===\n")
