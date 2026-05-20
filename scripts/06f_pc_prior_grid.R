###############################################################################
# 06f_pc_prior_grid.R
#
# PC prior sensitivity grid for the hierarchical Bayesian forecast (06c).
# Varies the scale parameter `u` and the prior probability `α` for:
#   - IID jurisdiction intercept SD
#   - RW1 temporal innovation SD
#
# Reports VIC 2029 P(DS > 5%) across the 9-cell grid for each prior, plus
# variation of the post-2022 fixed-effect prior precision.
#
# Output: outputs/tables/pc_prior_grid_sensitivity.csv, Table S3 content.
###############################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(INLA)
})

set.seed(42)
N_POST <- 2000

cat("=== 06f: PC prior sensitivity grid ===\n\n")

panel <- read_csv("data/processed/panel_jurisdiction_year.csv",
                  show_col_types = FALSE) %>%
  arrange(jurisdiction_id, year)

jurisdictions <- c("ACT", "NSW", "NT", "QLD", "SA", "TAS", "VIC", "WA")
years <- sort(unique(panel$year))
n_jur <- length(jurisdictions)
n_years <- length(years)
years_forecast <- 2025:2029

# Build dataset with forecast rows
data_obs <- panel %>%
  mutate(
    post2022 = as.integer(year >= 2022),
    jur_int = jurisdiction_id,
    yr_factor = match(year, years),
    isolates_for_inla = isolates_tested
  ) %>%
  select(jur_int, yr_factor, year, jurisdiction,
         ceftriaxone_ds_n, isolates_for_inla, post2022)

data_fc <- expand_grid(jur_int = 1:n_jur, year = years_forecast) %>%
  mutate(
    yr_factor = match(year, c(years, years_forecast)),
    post2022 = 1L,
    jurisdiction = jurisdictions[jur_int],
    ceftriaxone_ds_n = NA_integer_,
    isolates_for_inla = 1L
  ) %>%
  select(jur_int, yr_factor, year, jurisdiction,
         ceftriaxone_ds_n, isolates_for_inla, post2022)

data_inla <- bind_rows(data_obs, data_fc)
fc_idx <- which(is.na(data_inla$ceftriaxone_ds_n))
vic_id <- which(jurisdictions == "VIC")
fc_vic_2029 <- which(data_inla$jur_int == vic_id & data_inla$year == 2029)

fit_one <- function(u_int, alpha_int, u_rw, alpha_rw, prec_post2022 = 0.1) {
  prior_iid <- list(prec = list(prior = "pc.prec", param = c(u_int, alpha_int)))
  prior_rw1 <- list(prec = list(prior = "pc.prec", param = c(u_rw, alpha_rw)))

  fit <- inla(
    ceftriaxone_ds_n ~ 1 + post2022 +
      f(jur_int, model = "iid", hyper = prior_iid) +
      f(yr_factor, model = "rw1", hyper = prior_rw1,
        constr = TRUE, scale.model = TRUE),
    family = "binomial",
    Ntrials = data_inla$isolates_for_inla,
    data = data_inla,
    control.predictor = list(link = 1, compute = TRUE),
    control.compute = list(config = TRUE),
    control.fixed = list(mean = 0, prec = prec_post2022,
                         mean.intercept = 0, prec.intercept = 0.1),
    verbose = FALSE
  )

  # VIC 2029 P(DS > 5%) from posterior sampling
  ps <- inla.posterior.sample(N_POST, fit, seed = 42L)
  lp <- vapply(ps, function(s) s$latent[fc_vic_2029, 1], numeric(1))
  prob <- plogis(lp)
  mean(prob > 0.05)
}

# =============================================================================
# Grid 1: PC prior for IID intercept (vary u_int, alpha_int)
# RW1 prior held at default u=1, alpha=0.05
# =============================================================================

cat("Grid 1: PC prior for IID jurisdiction intercept...\n")
grid_iid <- expand_grid(u_int = c(0.5, 1, 2),
                         alpha_int = c(0.01, 0.05, 0.10)) %>%
  rowwise() %>%
  mutate(vic_2029_p = fit_one(u_int, alpha_int, 1, 0.05)) %>%
  ungroup() %>%
  mutate(prior = "IID intercept SD")

cat("Grid 1 results:\n")
print(grid_iid)

# =============================================================================
# Grid 2: PC prior for RW1 innovation (vary u_rw, alpha_rw)
# IID prior held at default u=2, alpha=0.05
# =============================================================================

cat("\nGrid 2: PC prior for RW1 temporal innovation...\n")
grid_rw <- expand_grid(u_rw = c(0.5, 1, 2),
                       alpha_rw = c(0.01, 0.05, 0.10)) %>%
  rowwise() %>%
  mutate(vic_2029_p = fit_one(2, 0.05, u_rw, alpha_rw)) %>%
  ungroup() %>%
  mutate(prior = "RW1 innovation SD")

cat("Grid 2 results:\n")
print(grid_rw)

# =============================================================================
# Post-2022 fixed-effect prior precision
# =============================================================================

cat("\nGrid 3: post-2022 fixed-effect prior precision...\n")
grid_post <- tibble(prec_post2022 = c(0.01, 0.1, 1.0)) %>%
  rowwise() %>%
  mutate(vic_2029_p = fit_one(2, 0.05, 1, 0.05, prec_post2022 = prec_post2022)) %>%
  ungroup() %>%
  mutate(prior = "post-2022 prec")

cat("Grid 3 results:\n")
print(grid_post)

# =============================================================================
# Combine and save
# =============================================================================

grid_all <- bind_rows(
  grid_iid %>% transmute(prior, u = u_int, alpha = alpha_int, vic_2029_p),
  grid_rw %>% transmute(prior, u = u_rw, alpha = alpha_rw, vic_2029_p),
  grid_post %>% transmute(prior, u = prec_post2022, alpha = NA_real_, vic_2029_p)
)

write_csv(grid_all, "outputs/tables/pc_prior_grid_sensitivity.csv")

cat("\nSummary of variation:\n")
cat(sprintf("  IID grid: VIC 2029 P range %.3f to %.3f\n",
            min(grid_iid$vic_2029_p), max(grid_iid$vic_2029_p)))
cat(sprintf("  RW1 grid: VIC 2029 P range %.3f to %.3f\n",
            min(grid_rw$vic_2029_p), max(grid_rw$vic_2029_p)))
cat(sprintf("  post-2022 prec grid: range %.3f to %.3f\n",
            min(grid_post$vic_2029_p), max(grid_post$vic_2029_p)))
cat("\n  Saved: outputs/tables/pc_prior_grid_sensitivity.csv\n\n")
cat("=== 06f complete ===\n")
