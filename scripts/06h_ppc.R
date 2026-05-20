###############################################################################
# 06h_ppc.R
#
# Posterior predictive checks (Bayesian p-values) for the primary hierarchical
# forecast (06c). Computes:
#   - Proportion of observations within nominal 95% PPI
#   - Standardised deviance
#   - Mean and maximum absolute residuals
#   - Bayesian Tukey discrepancy (25th and 75th percentile)
#
# Each test statistic is computed on observed data and on N_REP replicated
# datasets drawn from the posterior predictive distribution; Bayesian p-value
# is P(T(replicated) >= T(observed)).
#
# Output: outputs/tables/ppc_bayesian_pvalues.csv (Table S6)
###############################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(INLA)
})

set.seed(42)
N_REP <- 2000

cat("=== 06h: Posterior predictive checks (Bayesian p-values) ===\n\n")

# Re-fit the primary hierarchical forecast (lightweight; or load saved fit)
panel <- read_csv("data/processed/panel_jurisdiction_year.csv",
                  show_col_types = FALSE) %>%
  arrange(jurisdiction_id, year)

jurisdictions <- c("ACT", "NSW", "NT", "QLD", "SA", "TAS", "VIC", "WA")
years <- sort(unique(panel$year))

data_obs <- panel %>%
  mutate(
    post2022 = as.integer(year >= 2022),
    jur_int = jurisdiction_id,
    yr_factor = match(year, years),
    isolates_for_inla = isolates_tested
  ) %>%
  select(jur_int, yr_factor, year, jurisdiction,
         ceftriaxone_ds_n, isolates_for_inla, post2022)

prior_iid <- list(prec = list(prior = "pc.prec", param = c(2, 0.05)))
prior_rw1 <- list(prec = list(prior = "pc.prec", param = c(1, 0.05)))

cat("Fitting primary hierarchical forecast (RW1)...\n")
fit <- inla(
  ceftriaxone_ds_n ~ 1 + post2022 +
    f(jur_int, model = "iid", hyper = prior_iid) +
    f(yr_factor, model = "rw1", hyper = prior_rw1,
      constr = TRUE, scale.model = TRUE),
  family = "binomial",
  Ntrials = data_obs$isolates_for_inla,
  data = data_obs,
  control.predictor = list(link = 1, compute = TRUE),
  control.compute = list(config = TRUE),
  verbose = FALSE
)

# Posterior samples
cat(sprintf("Drawing %d posterior samples...\n", N_REP))
ps <- inla.posterior.sample(N_REP, fit, seed = 42L)
n_obs <- nrow(data_obs)

# Predictor latent indices for the observed rows
pred_idx <- 1:n_obs  # Predictor latent rows correspond to observation rows

# Posterior linear predictors -> success probabilities
linear_preds <- vapply(ps, function(s) s$latent[pred_idx, 1], numeric(n_obs))
probs <- plogis(linear_preds)  # [n_obs x N_REP]

# Replicate datasets from posterior predictive distribution
n_trials <- data_obs$isolates_for_inla
y_rep <- vapply(1:N_REP, function(b) {
  rbinom(n_obs, size = n_trials, prob = probs[, b])
}, numeric(n_obs))

y_obs <- data_obs$ceftriaxone_ds_n

# Observed proportions
p_obs <- y_obs / pmax(n_trials, 1)
p_rep <- y_rep / pmax(n_trials, 1)

# =============================================================================
# 1. Proportion within nominal 95% PPI
# =============================================================================

ppi_lo <- apply(y_rep, 1, quantile, 0.025)
ppi_hi <- apply(y_rep, 1, quantile, 0.975)
prop_within_obs <- mean(y_obs >= ppi_lo & y_obs <= ppi_hi)

# Replicated: for each replicate, compute prop within its own PPI (will be ~0.95)
prop_within_rep <- vapply(1:N_REP, function(b) {
  mean(y_rep[, b] >= ppi_lo & y_rep[, b] <= ppi_hi)
}, numeric(1))

pval_ppi <- mean(prop_within_rep >= prop_within_obs)

# =============================================================================
# 2. Standardised deviance
# =============================================================================

dev_obs <- sum(((y_obs - n_trials * rowMeans(probs))^2) /
                pmax(n_trials * rowMeans(probs) * (1 - rowMeans(probs)), 1e-6))
dev_rep <- vapply(1:N_REP, function(b) {
  sum(((y_rep[, b] - n_trials * probs[, b])^2) /
        pmax(n_trials * probs[, b] * (1 - probs[, b]), 1e-6))
}, numeric(1))
pval_dev <- mean(dev_rep >= dev_obs)

# =============================================================================
# 3. Mean absolute residual on proportion scale
# =============================================================================

mar_obs <- mean(abs(p_obs - rowMeans(probs)))
mar_rep <- vapply(1:N_REP, function(b) {
  mean(abs(p_rep[, b] - probs[, b]))
}, numeric(1))
pval_mar <- mean(mar_rep >= mar_obs)

# =============================================================================
# 4. Maximum absolute residual
# =============================================================================

maxar_obs <- max(abs(p_obs - rowMeans(probs)))
maxar_rep <- vapply(1:N_REP, function(b) {
  max(abs(p_rep[, b] - probs[, b]))
}, numeric(1))
pval_maxar <- mean(maxar_rep >= maxar_obs)

# =============================================================================
# 5. Bayesian Tukey discrepancy (75th and 25th percentile residuals)
# =============================================================================

tukey75_obs <- quantile(p_obs - rowMeans(probs), 0.75)
tukey25_obs <- quantile(p_obs - rowMeans(probs), 0.25)
tukey75_rep <- vapply(1:N_REP, function(b) {
  quantile(p_rep[, b] - probs[, b], 0.75)
}, numeric(1))
tukey25_rep <- vapply(1:N_REP, function(b) {
  quantile(p_rep[, b] - probs[, b], 0.25)
}, numeric(1))

pval_tukey75 <- mean(tukey75_rep >= tukey75_obs)
pval_tukey25 <- mean(tukey25_rep >= tukey25_obs)

# =============================================================================
# Compile Table S6
# =============================================================================

ppc_out <- tibble(
  statistic = c(
    "Proportion observations within nominal 95% PPI",
    "Standardised deviance",
    "Mean absolute residual",
    "Maximum absolute residual",
    "Bayesian Tukey discrepancy (75th percentile)",
    "Bayesian Tukey discrepancy (25th percentile)"
  ),
  observed = c(prop_within_obs, dev_obs, mar_obs, maxar_obs,
               tukey75_obs, tukey25_obs),
  replicated_median = c(
    median(prop_within_rep),
    median(dev_rep),
    median(mar_rep),
    median(maxar_rep),
    median(tukey75_rep),
    median(tukey25_rep)
  ),
  bayesian_pvalue = c(pval_ppi, pval_dev, pval_mar, pval_maxar,
                       pval_tukey75, pval_tukey25)
)

cat("\nPPC summary (Table S6):\n")
print(ppc_out %>% mutate(across(where(is.numeric), ~round(., 4))))

write_csv(ppc_out, "outputs/tables/ppc_bayesian_pvalues.csv")
cat("\n  Saved: outputs/tables/ppc_bayesian_pvalues.csv\n\n")

cat("Bayesian p-values within (0.05, 0.95) = no evidence of model misfit:\n")
within_range <- ppc_out$bayesian_pvalue > 0.05 & ppc_out$bayesian_pvalue < 0.95
cat(sprintf("  %d of %d statistics within (0.05, 0.95)\n",
            sum(within_range), nrow(ppc_out)))

cat("\n=== 06h complete ===\n")
