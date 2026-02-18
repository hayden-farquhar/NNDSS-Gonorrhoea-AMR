###############################################################################
# 10_additional_validation.R
# Additional validation analyses for manuscript supplementary materials
#
# Analyses:
#   1. Temporal cross-validation (fit 2010-2019, predict 2020-2024)
#   2. Posterior predictive checks (simulate from posterior, compare to observed)
#   3. Moran's I on model residuals (check residual spatial autocorrelation)
#   4. Ceftriaxone DS – azithromycin R spatial correlation
#   5. Observed vs fitted supplementary table (120 rows)
#
# Output:
#   outputs/tables/temporal_crossvalidation.csv
#   outputs/tables/posterior_predictive_checks.csv
#   outputs/tables/residual_morans_i.csv
#   outputs/tables/resistance_correlation.csv
#   outputs/tables/observed_vs_fitted.csv
#   outputs/figures/fig_supp_temporal_cv.png
#   outputs/figures/fig_supp_ppc.png
###############################################################################

library(tidyverse)
library(INLA)
library(spdep)
library(patchwork)

# =============================================================================
# 0. LOAD DATA AND SETUP
# =============================================================================

cat("=== Loading data ===\n")

panel <- read_csv("data/processed/panel_jurisdiction_year.csv",
                  show_col_types = FALSE)

graph_file <- "data/spatial/aus_states.graph"
jurisdictions <- c("ACT", "NSW", "NT", "QLD", "SA", "TAS", "VIC", "WA")
n_jur <- length(jurisdictions)
years <- sort(unique(panel$year))
n_years <- length(years)

model_data <- panel %>%
  arrange(jurisdiction_id, year) %>%
  mutate(
    y = ceftriaxone_ds_n,
    E = pmax(expected_ceftriaxone_ds, 0.01),
    id_space = jurisdiction_id,
    id_time = time_index,
    id_spacetime = (jurisdiction_id - 1) * n_years + time_index,
    mic_who = as.integer(year >= 2022),
    log_notif_rate = log(notification_rate + 1)
  )

dir.create("outputs/tables", showWarnings = FALSE, recursive = TRUE)
dir.create("outputs/figures", showWarnings = FALSE, recursive = TRUE)


# =============================================================================
# 1. TEMPORAL CROSS-VALIDATION (fit 2010-2019, predict 2020-2024)
# =============================================================================

cat("\n=== 1. Temporal cross-validation ===\n")

# Create training data: set y = NA for 2020-2024 (INLA predicts these)
# Note: drop IID space-time interaction for CV since those terms cannot
# extrapolate to held-out time periods. The CV tests the spatial + temporal
# main effects (the components that generate forecasts).
cv_data <- model_data %>%
  mutate(
    y_train = if_else(year <= 2019, y, NA_real_)
  )

m_cv <- inla(
  y_train ~ 1 + mic_who + log_notif_rate +
    f(id_space, model = "bym2", graph = graph_file,
      hyper = list(
        prec = list(prior = "pc.prec", param = c(1, 0.01)),
        phi = list(prior = "pc", param = c(0.5, 0.5))
      )) +
    f(id_time, model = "rw1",
      hyper = list(prec = list(prior = "pc.prec", param = c(0.5, 0.01)))),
  family = "poisson",
  data = cv_data,
  E = E,
  control.compute = list(dic = TRUE, waic = TRUE, config = TRUE),
  control.predictor = list(compute = TRUE, link = 1)
)

# Extract predictions for holdout period
# Use median (0.5quant) rather than mean — the posterior mean on the response
# scale is inflated by heavy right tails when extrapolating the RW1
cv_results <- cv_data %>%
  mutate(
    fitted_rate = m_cv$summary.fitted.values$`0.5quant`,
    fitted_count = fitted_rate * E,
    fitted_lower = m_cv$summary.fitted.values$`0.025quant` * E,
    fitted_upper = m_cv$summary.fitted.values$`0.975quant` * E,
    period = if_else(year <= 2019, "Training", "Holdout")
  )

holdout <- cv_results %>% filter(period == "Holdout")

# Prediction metrics for holdout
mae_holdout <- mean(abs(holdout$y - holdout$fitted_count))
rmse_holdout <- sqrt(mean((holdout$y - holdout$fitted_count)^2))
coverage_holdout <- mean(holdout$y >= holdout$fitted_lower &
                           holdout$y <= holdout$fitted_upper)
# Correlation for holdout
cor_holdout <- cor(holdout$y, holdout$fitted_count)

cat(sprintf("  Holdout MAE: %.2f DS counts\n", mae_holdout))
cat(sprintf("  Holdout RMSE: %.2f\n", rmse_holdout))
cat(sprintf("  Holdout 95%% coverage: %.1f%%\n", coverage_holdout * 100))
cat(sprintf("  Holdout correlation: %.3f\n", cor_holdout))

# Metrics for training period
training <- cv_results %>% filter(period == "Training")
mae_train <- mean(abs(training$y - training$fitted_count))
cor_train <- cor(training$y, training$fitted_count)
coverage_train <- mean(training$y >= training$fitted_lower &
                         training$y <= training$fitted_upper)

cat(sprintf("  Training MAE: %.2f DS counts\n", mae_train))
cat(sprintf("  Training correlation: %.3f\n", cor_train))

# Save
cv_summary <- tibble(
  period = c("Training (2010-2019)", "Holdout (2020-2024)"),
  n = c(nrow(training), nrow(holdout)),
  mae = c(mae_train, mae_holdout),
  rmse = c(sqrt(mean((training$y - training$fitted_count)^2)), rmse_holdout),
  correlation = c(cor_train, cor_holdout),
  coverage_95 = c(coverage_train, coverage_holdout)
)

write_csv(cv_summary, "outputs/tables/temporal_crossvalidation.csv")
cat("  Saved: outputs/tables/temporal_crossvalidation.csv\n")

# Plot: observed vs predicted for holdout, by jurisdiction
p_cv <- cv_results %>%
  filter(year >= 2018) %>%  # Show context from 2018
  ggplot(aes(x = year)) +
  geom_ribbon(aes(ymin = fitted_lower, ymax = fitted_upper),
              fill = "steelblue", alpha = 0.2) +
  geom_line(aes(y = fitted_count), colour = "steelblue", linewidth = 0.6) +
  geom_point(aes(y = y, shape = period), size = 1.8, colour = "grey20") +
  geom_vline(xintercept = 2019.5, linetype = "dashed", colour = "grey50",
             linewidth = 0.4) +
  scale_shape_manual(values = c("Training" = 16, "Holdout" = 17)) +
  facet_wrap(~jurisdiction, scales = "free_y", ncol = 4) +
  labs(x = "Year", y = "DS count",
       shape = "Period") +
  theme_minimal(base_size = 9) +
  theme(
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold")
  )

ggsave("outputs/figures/fig_supp_temporal_cv.png",
       p_cv, width = 7.13, height = 4, dpi = 600, bg = "white")
cat("  Saved: fig_supp_temporal_cv.png\n")


# =============================================================================
# 2. POSTERIOR PREDICTIVE CHECKS
# =============================================================================

cat("\n=== 2. Posterior predictive checks ===\n")

# Fit full model with config = TRUE for sampling
m_full <- inla(
  y ~ 1 + mic_who + log_notif_rate +
    f(id_space, model = "bym2", graph = graph_file,
      hyper = list(
        prec = list(prior = "pc.prec", param = c(1, 0.01)),
        phi = list(prior = "pc", param = c(0.5, 0.5))
      )) +
    f(id_time, model = "rw1",
      hyper = list(prec = list(prior = "pc.prec", param = c(0.5, 0.01)))) +
    f(id_spacetime, model = "iid",
      hyper = list(prec = list(prior = "pc.prec", param = c(0.5, 0.01)))),
  family = "poisson",
  data = model_data,
  E = E,
  control.compute = list(dic = TRUE, waic = TRUE, config = TRUE),
  control.predictor = list(compute = TRUE, link = 1)
)

# Sample from posterior
n_sims <- 500
set.seed(42)
post_samples <- inla.posterior.sample(n_sims, m_full)

# For each sample, compute fitted rates and simulate Poisson counts
E_vec <- model_data$E
n_obs <- nrow(model_data)
y_obs <- model_data$y

sim_counts <- matrix(NA, nrow = n_obs, ncol = n_sims)
sim_rates <- matrix(NA, nrow = n_obs, ncol = n_sims)

for (s in 1:n_sims) {
  # Extract fitted values (on rate scale, already exponentiated by INLA)
  predictor_idx <- grep("^Predictor:", rownames(post_samples[[s]]$latent))
  lambda_s <- exp(post_samples[[s]]$latent[predictor_idx, 1]) * E_vec
  sim_rates[, s] <- lambda_s / E_vec
  sim_counts[, s] <- rpois(n_obs, lambda = lambda_s)
}

# PPC statistics: compare observed vs simulated summary statistics
ppc_stats <- tibble(
  statistic = c("Mean count", "Variance", "Max count",
                "Proportion zeros", "Overdispersion ratio"),
  observed = c(
    mean(y_obs),
    var(y_obs),
    max(y_obs),
    mean(y_obs == 0),
    var(y_obs) / mean(y_obs)
  ),
  sim_mean = c(
    mean(colMeans(sim_counts)),
    mean(apply(sim_counts, 2, var)),
    mean(apply(sim_counts, 2, max)),
    mean(apply(sim_counts, 2, function(x) mean(x == 0))),
    mean(apply(sim_counts, 2, function(x) var(x) / mean(x)))
  ),
  sim_q025 = c(
    quantile(colMeans(sim_counts), 0.025),
    quantile(apply(sim_counts, 2, var), 0.025),
    quantile(apply(sim_counts, 2, max), 0.025),
    quantile(apply(sim_counts, 2, function(x) mean(x == 0)), 0.025),
    quantile(apply(sim_counts, 2, function(x) var(x) / mean(x)), 0.025)
  ),
  sim_q975 = c(
    quantile(colMeans(sim_counts), 0.975),
    quantile(apply(sim_counts, 2, var), 0.975),
    quantile(apply(sim_counts, 2, max), 0.975),
    quantile(apply(sim_counts, 2, function(x) mean(x == 0)), 0.975),
    quantile(apply(sim_counts, 2, function(x) var(x) / mean(x)), 0.975)
  ),
  p_value = c(
    mean(colMeans(sim_counts) >= mean(y_obs)),
    mean(apply(sim_counts, 2, var) >= var(y_obs)),
    mean(apply(sim_counts, 2, max) >= max(y_obs)),
    mean(apply(sim_counts, 2, function(x) mean(x == 0)) >= mean(y_obs == 0)),
    mean(apply(sim_counts, 2, function(x) var(x) / mean(x)) >= var(y_obs) / mean(y_obs))
  )
)

cat("\n  Posterior predictive check results:\n")
print(ppc_stats, n = 10)

write_csv(ppc_stats, "outputs/tables/posterior_predictive_checks.csv")
cat("  Saved: outputs/tables/posterior_predictive_checks.csv\n")

# PPC plot: observed count distribution vs replicated
p_ppc <- ggplot() +
  # Histogram of simulated means (per replication)
  geom_histogram(
    data = tibble(sim_mean = colMeans(sim_counts)),
    aes(x = sim_mean, y = after_stat(density)),
    bins = 30, fill = "steelblue", alpha = 0.4
  ) +
  geom_vline(xintercept = mean(y_obs), colour = "red", linewidth = 0.8,
             linetype = "solid") +
  annotate("text", x = mean(y_obs) + 0.3, y = Inf, vjust = 2,
           label = "Observed", colour = "red", size = 3) +
  labs(x = "Mean DS count per replication", y = "Density",
       title = "Posterior predictive check: mean count") +
  theme_minimal(base_size = 9) +
  theme(plot.title = element_text(size = 10, face = "bold"))

# Also: rootogram-style (observed vs expected count frequencies)
obs_freq <- tibble(count = 0:max(y_obs)) %>%
  mutate(obs_n = sapply(count, function(k) sum(y_obs == k)))

sim_freq <- tibble(count = 0:max(y_obs)) %>%
  mutate(exp_n = sapply(count, function(k) mean(colSums(sim_counts == k))))

freq_data <- left_join(obs_freq, sim_freq, by = "count")

p_rootogram <- ggplot(freq_data %>% filter(count <= 40),
                      aes(x = count)) +
  geom_col(aes(y = obs_n), fill = "grey70", width = 0.8) +
  geom_point(aes(y = exp_n), colour = "red", size = 1.5) +
  geom_line(aes(y = exp_n), colour = "red", linewidth = 0.5) +
  labs(x = "DS count", y = "Frequency",
       title = "Observed (bars) vs expected (red) count frequencies") +
  theme_minimal(base_size = 9) +
  theme(plot.title = element_text(size = 10, face = "bold"))

p_ppc_combined <- p_ppc / p_rootogram

ggsave("outputs/figures/fig_supp_ppc.png",
       p_ppc_combined, width = 5, height = 5.5, dpi = 600, bg = "white")
cat("  Saved: fig_supp_ppc.png\n")


# =============================================================================
# 3. MORAN'S I ON MODEL RESIDUALS
# =============================================================================

cat("\n=== 3. Moran's I on model residuals ===\n")

# Load adjacency matrix for spdep
adj_matrix <- read_csv("data/spatial/adjacency_matrix.csv",
                       show_col_types = FALSE)
adj_mat <- as.matrix(adj_matrix[, -1])
rownames(adj_mat) <- adj_matrix[[1]]
colnames(adj_mat) <- adj_matrix[[1]]

# Ensure ordering matches jurisdictions
adj_mat <- adj_mat[jurisdictions, jurisdictions]
nb <- mat2listw(adj_mat, style = "W")

# Compute Pearson residuals from full model
fitted_vals <- m_full$summary.fitted.values$mean * model_data$E
residuals_pearson <- (model_data$y - fitted_vals) / sqrt(fitted_vals)

# Add to data
model_data$residuals <- residuals_pearson
model_data$fitted_count <- fitted_vals

# Moran's I on residuals for each year
morans_results <- model_data %>%
  group_by(year) %>%
  group_map(function(df, key) {
    # Order by jurisdiction_id
    df <- df %>% arrange(jurisdiction_id)
    res <- df$residuals
    # Handle any NaN/Inf from zero fitted values
    res[!is.finite(res)] <- 0
    mi <- moran.test(res, nb, alternative = "two.sided")
    tibble(
      year = key$year,
      morans_i = mi$estimate["Moran I statistic"],
      expected_i = mi$estimate["Expectation"],
      variance = mi$estimate["Variance"],
      z_score = mi$statistic,
      p_value = mi$p.value
    )
  }, .keep = TRUE) %>%
  bind_rows()

cat("\n  Moran's I on model residuals by year:\n")
morans_results %>%
  mutate(across(where(is.numeric), ~round(., 4))) %>%
  print(n = 20)

# Summary
n_sig <- sum(morans_results$p_value < 0.05)
cat(sprintf("\n  Years with significant residual spatial autocorrelation: %d of %d\n",
            n_sig, n_years))

write_csv(morans_results, "outputs/tables/residual_morans_i.csv")
cat("  Saved: outputs/tables/residual_morans_i.csv\n")


# =============================================================================
# 4. CEFTRIAXONE DS – AZITHROMYCIN R SPATIAL CORRELATION
# =============================================================================

cat("\n=== 4. Resistance correlation analysis ===\n")

# Mean resistance by jurisdiction (across all years)
jur_means <- panel %>%
  group_by(jurisdiction) %>%
  summarise(
    mean_ceftriaxone_ds = mean(ceftriaxone_ds_pct, na.rm = TRUE),
    mean_azithromycin_r = mean(azithromycin_r_pct, na.rm = TRUE),
    mean_ciprofloxacin_r = mean(ciprofloxacin_r_pct, na.rm = TRUE),
    mean_notif_rate = mean(notification_rate, na.rm = TRUE),
    .groups = "drop"
  )

cat("\n  Mean resistance proportions by jurisdiction:\n")
print(jur_means, n = 10)

# Spearman correlations (n=8, so limited power)
cor_ceft_azith <- cor.test(jur_means$mean_ceftriaxone_ds,
                           jur_means$mean_azithromycin_r,
                           method = "spearman")
cor_ceft_cipro <- cor.test(jur_means$mean_ceftriaxone_ds,
                           jur_means$mean_ciprofloxacin_r,
                           method = "spearman")
cor_azith_cipro <- cor.test(jur_means$mean_azithromycin_r,
                            jur_means$mean_ciprofloxacin_r,
                            method = "spearman")

# Year-level correlations (within jurisdictions)
year_cors <- panel %>%
  group_by(year) %>%
  summarise(
    cor_ceft_azith = cor(ceftriaxone_ds_pct, azithromycin_r_pct,
                         use = "complete.obs", method = "spearman"),
    cor_ceft_cipro = cor(ceftriaxone_ds_pct, ciprofloxacin_r_pct,
                         use = "complete.obs", method = "spearman"),
    .groups = "drop"
  )

cor_results <- tibble(
  comparison = c("Ceftriaxone DS vs Azithromycin R",
                 "Ceftriaxone DS vs Ciprofloxacin R",
                 "Azithromycin R vs Ciprofloxacin R"),
  level = rep("Jurisdiction means", 3),
  rho = c(cor_ceft_azith$estimate,
          cor_ceft_cipro$estimate,
          cor_azith_cipro$estimate),
  p_value = c(cor_ceft_azith$p.value,
              cor_ceft_cipro$p.value,
              cor_azith_cipro$p.value),
  n = rep(8, 3)
)

cat("\n  Spatial correlations between resistance types (Spearman):\n")
print(cor_results)

cat("\n  Year-level correlations (ceftriaxone DS vs azithromycin R):\n")
print(year_cors, n = 20)

# Overall panel correlation (all 120 obs)
panel_cor <- cor.test(panel$ceftriaxone_ds_pct, panel$azithromycin_r_pct,
                      method = "spearman")
cat(sprintf("\n  Panel-level correlation (n=120): rho=%.3f, p=%.4f\n",
            panel_cor$estimate, panel_cor$p.value))

cor_results <- bind_rows(
  cor_results,
  tibble(
    comparison = c("Ceftriaxone DS vs Azithromycin R (panel)"),
    level = "All observations",
    rho = panel_cor$estimate,
    p_value = panel_cor$p.value,
    n = 120
  )
)

write_csv(cor_results, "outputs/tables/resistance_correlation.csv")
cat("  Saved: outputs/tables/resistance_correlation.csv\n")


# =============================================================================
# 5. OBSERVED VS FITTED TABLE
# =============================================================================

cat("\n=== 5. Observed vs fitted supplementary table ===\n")

obs_fitted <- model_data %>%
  mutate(
    fitted_rate = m_full$summary.fitted.values$mean,
    fitted_count = fitted_rate * E,
    fitted_lower = m_full$summary.fitted.values$`0.025quant` * E,
    fitted_upper = m_full$summary.fitted.values$`0.975quant` * E,
    pearson_residual = (y - fitted_count) / sqrt(pmax(fitted_count, 0.01)),
    standardised_residual = pearson_residual / sd(pearson_residual)
  ) %>%
  select(year, jurisdiction, observed = y, expected = E,
         fitted = fitted_count, fitted_lower, fitted_upper,
         pearson_residual, standardised_residual,
         ceftriaxone_ds_pct, isolates_tested)

write_csv(obs_fitted, "outputs/tables/observed_vs_fitted.csv")
cat("  Saved: outputs/tables/observed_vs_fitted.csv\n")

# Summary stats
cat(sprintf("  Mean absolute Pearson residual: %.3f\n",
            mean(abs(obs_fitted$pearson_residual))))
cat(sprintf("  Observations with |std residual| > 2: %d of %d\n",
            sum(abs(obs_fitted$standardised_residual) > 2), nrow(obs_fitted)))

# Flag largest residuals
cat("\n  Largest standardised residuals:\n")
obs_fitted %>%
  arrange(desc(abs(standardised_residual))) %>%
  head(10) %>%
  select(year, jurisdiction, observed, fitted, standardised_residual) %>%
  print()


# =============================================================================
# SUMMARY
# =============================================================================

cat("\n======================================================================\n")
cat("=== Additional validation analyses complete ===\n")
cat("======================================================================\n")
cat("\nOutput files:\n")
cat("  Tables:\n")
cat("    outputs/tables/temporal_crossvalidation.csv\n")
cat("    outputs/tables/posterior_predictive_checks.csv\n")
cat("    outputs/tables/residual_morans_i.csv\n")
cat("    outputs/tables/resistance_correlation.csv\n")
cat("    outputs/tables/observed_vs_fitted.csv\n")
cat("  Figures:\n")
cat("    outputs/figures/fig_supp_temporal_cv.png\n")
cat("    outputs/figures/fig_supp_ppc.png\n")
