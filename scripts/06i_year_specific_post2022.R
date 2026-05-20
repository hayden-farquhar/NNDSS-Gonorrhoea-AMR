###############################################################################
# 06i_year_specific_post2022.R
#
# Robustness check for the MIC redefinition identifying assumption:
# fit year-specific post-2022 fixed effects (separate indicator for 2022,
# 2023, 2024) and compare to the single post-2022 fixed effect.
#
# If the year-specific effects are similar, the level-shift assumption is
# defensible. If they differ substantially, the single fixed effect is
# absorbing year-by-year variation (e.g., COVID rebound, doxy-PEP rollout)
# rather than the MIC redefinition alone.
#
# Output: outputs/tables/year_specific_post2022.csv
###############################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(INLA)
})

set.seed(42)

cat("=== 06i: Year-specific post-2022 fixed effects ===\n\n")

panel <- read_csv("data/processed/panel_jurisdiction_year.csv",
                  show_col_types = FALSE) %>%
  arrange(jurisdiction_id, year)

jurisdictions <- c("ACT", "NSW", "NT", "QLD", "SA", "TAS", "VIC", "WA")
years <- sort(unique(panel$year))

data_obs <- panel %>%
  mutate(
    post2022 = as.integer(year >= 2022),
    y2022 = as.integer(year == 2022),
    y2023 = as.integer(year == 2023),
    y2024 = as.integer(year == 2024),
    jur_int = jurisdiction_id,
    yr_factor = match(year, years),
    isolates_for_inla = isolates_tested
  )

prior_iid <- list(prec = list(prior = "pc.prec", param = c(2, 0.05)))
prior_rw1 <- list(prec = list(prior = "pc.prec", param = c(1, 0.05)))

cat("Fitting model with year-specific 2022/2023/2024 fixed effects...\n")
fit_yearly <- inla(
  ceftriaxone_ds_n ~ 1 + y2022 + y2023 + y2024 +
    f(jur_int, model = "iid", hyper = prior_iid) +
    f(yr_factor, model = "rw1", hyper = prior_rw1,
      constr = TRUE, scale.model = TRUE),
  family = "binomial",
  Ntrials = data_obs$isolates_for_inla,
  data = data_obs,
  control.predictor = list(link = 1, compute = TRUE),
  control.compute = list(config = TRUE, waic = TRUE),
  control.fixed = list(mean = 0, prec = 0.1,
                       mean.intercept = 0, prec.intercept = 0.1),
  verbose = FALSE
)

cat("\nFixed effect estimates:\n")
print(round(fit_yearly$summary.fixed, 3))
cat(sprintf("\nWAIC: %.2f\n", fit_yearly$waic$waic))

# Compare against single post-2022 indicator
cat("\nFitting model with single post-2022 fixed effect (reference)...\n")
fit_pooled <- inla(
  ceftriaxone_ds_n ~ 1 + post2022 +
    f(jur_int, model = "iid", hyper = prior_iid) +
    f(yr_factor, model = "rw1", hyper = prior_rw1,
      constr = TRUE, scale.model = TRUE),
  family = "binomial",
  Ntrials = data_obs$isolates_for_inla,
  data = data_obs,
  control.predictor = list(link = 1, compute = TRUE),
  control.compute = list(config = TRUE, waic = TRUE),
  control.fixed = list(mean = 0, prec = 0.1,
                       mean.intercept = 0, prec.intercept = 0.1),
  verbose = FALSE
)

cat("\nReference fixed effect (single post-2022 indicator):\n")
print(round(fit_pooled$summary.fixed, 3))
cat(sprintf("WAIC: %.2f\n", fit_pooled$waic$waic))

# Compile output
out <- tibble(
  effect = c("post2022 (pooled)", "y2022", "y2023", "y2024"),
  estimate = c(
    fit_pooled$summary.fixed["post2022", "mean"],
    fit_yearly$summary.fixed["y2022", "mean"],
    fit_yearly$summary.fixed["y2023", "mean"],
    fit_yearly$summary.fixed["y2024", "mean"]
  ),
  lo95 = c(
    fit_pooled$summary.fixed["post2022", "0.025quant"],
    fit_yearly$summary.fixed["y2022", "0.025quant"],
    fit_yearly$summary.fixed["y2023", "0.025quant"],
    fit_yearly$summary.fixed["y2024", "0.025quant"]
  ),
  hi95 = c(
    fit_pooled$summary.fixed["post2022", "0.975quant"],
    fit_yearly$summary.fixed["y2022", "0.975quant"],
    fit_yearly$summary.fixed["y2023", "0.975quant"],
    fit_yearly$summary.fixed["y2024", "0.975quant"]
  )
)

cat("\nYear-specific vs pooled post-2022 effect (logit scale):\n")
print(out %>% mutate(across(where(is.numeric), ~round(., 3))))

cat("\nInterpretation:\n")
cat("If y2022/y2023/y2024 are similar to each other and to the pooled\n")
cat("post-2022 estimate, the level-shift assumption is supported.\n")
cat("If they differ substantially, the single fixed effect is absorbing\n")
cat("year-by-year variation (COVID rebound, doxy-PEP rollout, etc).\n\n")

write_csv(out, "outputs/tables/year_specific_post2022.csv")
cat("  Saved: outputs/tables/year_specific_post2022.csv\n\n")

cat("=== 06i complete ===\n")
