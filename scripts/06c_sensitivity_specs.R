###############################################################################
# 06c_sensitivity_specs.R
# Sensitivity analysis for the hierarchical Bayesian forecast (06c).
# Tests robustness of "P(DS > 5%) ~ 0" finding to model-spec alternatives:
#   Spec A (primary): linear logit + random intercepts/slopes (06c)
#   Spec B: RW1 on time (non-parametric trend)
#   Spec C: post-2015 data only (avoids pre-decline peak dominance)
#   Spec D: post-2022 data only (current MIC definition only; 24 obs)
#   Spec E: looser slope variation prior (P(SD>2)=0.05 vs 0.5)
###############################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(INLA)
})

cat("=== 06c sensitivity specifications ===\n\n")

set.seed(42)
N_POST <- 500   # smaller for speed (sensitivity, not primary)
FORECAST_YEARS <- 2025:2029

panel <- read_csv("data/processed/panel_jurisdiction_year.csv",
                  show_col_types = FALSE) %>%
  arrange(jurisdiction, year) %>%
  mutate(
    t = year - 2024,
    post2022 = as.integer(year >= 2022),
    ceftriaxone_ds_n = round(ceftriaxone_ds_n),
    isolates_tested = round(isolates_tested)
  )

jurisdictions <- sort(unique(panel$jurisdiction))

build_data <- function(panel_subset) {
  fc <- expand_grid(year = FORECAST_YEARS, jurisdiction = jurisdictions) %>%
    mutate(
      t = year - 2024,
      post2022 = 1L,
      ceftriaxone_ds_n = NA_integer_,
      isolates_tested = NA_integer_,
      jurisdiction_id = match(jurisdiction, jurisdictions)
    )
  bind_rows(
    panel_subset %>% select(year, jurisdiction, jurisdiction_id, t, post2022,
                            ceftriaxone_ds_n, isolates_tested),
    fc
  ) %>%
    mutate(
      jur_int = jurisdiction_id,
      jur_slope = jurisdiction_id,
      yr_factor = year - min(year) + 1,
      isolates_for_inla = if_else(is.na(isolates_tested), 1L,
                                  isolates_tested)
    )
}

p5_table <- function(fit, data, label) {
  ps <- inla.posterior.sample(N_POST, fit, seed = 42L)
  forecast_idx <- which(is.na(data$ceftriaxone_ds_n))
  forecast_meta <- data[forecast_idx,
                         c("jurisdiction", "year", "t", "post2022")]
  pred_names <- paste0("Predictor:", forecast_idx)
  post_logit <- vapply(ps, function(s) s$latent[pred_names, 1],
                       numeric(length(forecast_idx)))
  post_pct <- plogis(post_logit) * 100

  tibble(
    spec = label,
    jurisdiction = forecast_meta$jurisdiction,
    year = forecast_meta$year,
    median_pct = apply(post_pct, 1, median),
    upper95 = apply(post_pct, 1, quantile, 0.975),
    p_exceed5 = apply(post_pct, 1, function(x) mean(x > 5))
  )
}

results <- list()

# ----- Spec A (re-fit primary as reference) -----
cat("Spec A: linear logit + random intercept/slope (primary)\n")
data_A <- build_data(panel)
prior_int <- list(prec = list(prior = "pc.prec", param = c(2, 0.05)))
prior_slope <- list(prec = list(prior = "pc.prec", param = c(0.5, 0.05)))
fit_A <- inla(
  ceftriaxone_ds_n ~ 1 + t + post2022 +
    f(jur_int, model = "iid", hyper = prior_int) +
    f(jur_slope, t, model = "iid", hyper = prior_slope),
  family = "binomial", Ntrials = isolates_for_inla, data = data_A,
  control.predictor = list(link = 1, compute = TRUE),
  control.compute = list(config = TRUE, dic = TRUE, waic = TRUE)
)
cat(sprintf("  WAIC=%.2f; intercept=%.3f, t=%.3f, post2022=%.3f\n",
            fit_A$waic$waic,
            fit_A$summary.fixed["(Intercept)", "mean"],
            fit_A$summary.fixed["t", "mean"],
            fit_A$summary.fixed["post2022", "mean"]))
results$A <- p5_table(fit_A, data_A, "A: linear+random slope (full data)")

# ----- Spec B: RW1 on time -----
cat("\nSpec B: RW1 on time (non-parametric trend)\n")
data_B <- build_data(panel)
prior_rw <- list(prec = list(prior = "pc.prec", param = c(1, 0.05)))
fit_B <- inla(
  ceftriaxone_ds_n ~ 1 + post2022 +
    f(yr_factor, model = "rw1", hyper = prior_rw) +
    f(jur_int, model = "iid", hyper = prior_int),
  family = "binomial", Ntrials = isolates_for_inla, data = data_B,
  control.predictor = list(link = 1, compute = TRUE),
  control.compute = list(config = TRUE, dic = TRUE, waic = TRUE)
)
cat(sprintf("  WAIC=%.2f; intercept=%.3f, post2022=%.3f\n",
            fit_B$waic$waic,
            fit_B$summary.fixed["(Intercept)", "mean"],
            fit_B$summary.fixed["post2022", "mean"]))
results$B <- p5_table(fit_B, data_B, "B: RW1 on time (full data)")

# ----- Spec C: post-2015 data only -----
cat("\nSpec C: post-2015 data only (avoids pre-decline peak)\n")
panel_post2015 <- panel %>% filter(year >= 2015)
data_C <- build_data(panel_post2015)
fit_C <- inla(
  ceftriaxone_ds_n ~ 1 + t + post2022 +
    f(jur_int, model = "iid", hyper = prior_int) +
    f(jur_slope, t, model = "iid", hyper = prior_slope),
  family = "binomial", Ntrials = isolates_for_inla, data = data_C,
  control.predictor = list(link = 1, compute = TRUE),
  control.compute = list(config = TRUE, dic = TRUE, waic = TRUE)
)
cat(sprintf("  WAIC=%.2f; intercept=%.3f, t=%.3f, post2022=%.3f\n",
            fit_C$waic$waic,
            fit_C$summary.fixed["(Intercept)", "mean"],
            fit_C$summary.fixed["t", "mean"],
            fit_C$summary.fixed["post2022", "mean"]))
results$C <- p5_table(fit_C, data_C, "C: post-2015 only")

# ----- Spec D: post-2022 only (current MIC definition) -----
cat("\nSpec D: post-2022 data only (current MIC; 24 obs)\n")
panel_post2022 <- panel %>% filter(year >= 2022)
data_D <- build_data(panel_post2022)
fit_D <- tryCatch(
  inla(
    ceftriaxone_ds_n ~ 1 + t +
      f(jur_int, model = "iid", hyper = prior_int),
    family = "binomial", Ntrials = isolates_for_inla, data = data_D,
    control.predictor = list(link = 1, compute = TRUE),
    control.compute = list(config = TRUE, dic = TRUE, waic = TRUE)
  ),
  error = function(e) { cat("  Failed:", conditionMessage(e), "\n"); NULL }
)
if (!is.null(fit_D)) {
  cat(sprintf("  WAIC=%.2f; intercept=%.3f, t=%.3f\n",
              fit_D$waic$waic,
              fit_D$summary.fixed["(Intercept)", "mean"],
              fit_D$summary.fixed["t", "mean"]))
  results$D <- p5_table(fit_D, data_D, "D: post-2022 only")
}

# ----- Spec E: looser slope variation prior -----
cat("\nSpec E: looser random-slope prior P(SD>2)=0.05 (vs 0.5)\n")
data_E <- build_data(panel)
prior_slope_loose <- list(prec = list(prior = "pc.prec", param = c(2, 0.05)))
fit_E <- inla(
  ceftriaxone_ds_n ~ 1 + t + post2022 +
    f(jur_int, model = "iid", hyper = prior_int) +
    f(jur_slope, t, model = "iid", hyper = prior_slope_loose),
  family = "binomial", Ntrials = isolates_for_inla, data = data_E,
  control.predictor = list(link = 1, compute = TRUE),
  control.compute = list(config = TRUE, dic = TRUE, waic = TRUE)
)
cat(sprintf("  WAIC=%.2f; intercept=%.3f, t=%.3f, post2022=%.3f\n",
            fit_E$waic$waic,
            fit_E$summary.fixed["(Intercept)", "mean"],
            fit_E$summary.fixed["t", "mean"],
            fit_E$summary.fixed["post2022", "mean"]))
results$E <- p5_table(fit_E, data_E, "E: looser slope prior")

# ----- Combine -----
all_results <- bind_rows(results)

cat("\n\n=== Summary: P(DS > 5%) by spec, jurisdiction, year (only VIC, NSW shown) ===\n")
all_results %>%
  filter(jurisdiction %in% c("VIC", "NSW"), year %in% c(2025, 2027, 2029)) %>%
  mutate(
    p_exceed5 = round(p_exceed5, 4),
    median_pct = round(median_pct, 3),
    upper95 = round(upper95, 2)
  ) %>%
  arrange(jurisdiction, year, spec) %>%
  print(n = Inf)

cat("\n=== Maximum P(DS > 5%) per spec across all jurisdictions and years ===\n")
all_results %>%
  group_by(spec) %>%
  summarise(
    max_p_exceed = max(p_exceed5),
    where = paste(jurisdiction[which.max(p_exceed5)],
                  year[which.max(p_exceed5)], sep = "_"),
    .groups = "drop"
  ) %>%
  mutate(max_p_exceed = round(max_p_exceed, 4)) %>%
  print()

write_csv(all_results, "outputs/tables/hierarchical_sensitivity_specs.csv")
cat("\n  Saved: outputs/tables/hierarchical_sensitivity_specs.csv\n")
cat("\n=== Sensitivity complete ===\n")
