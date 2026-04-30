###############################################################################
# 05d_changepoint.R
# Tier 3.2: Bayesian changepoint analysis.
#
# Approach: post-hoc analysis of the RW1 posterior from the primary 06c
# hierarchical model. The RW1 trend gamma_t has first-differences
#   delta_t = gamma_t - gamma_{t-1}
# whose posterior magnitude indicates years of structural change. Years
# with high posterior probability of |delta_t| exceeding a threshold are
# de-facto changepoints. This avoids fitting separate segmented regressions
# while remaining methodologically defensible (the RW1 model is flexible
# enough to find the true changepoints if they exist).
#
# Auxiliary: per-jurisdiction simple changepoint scan via profile-likelihood.
# For each jurisdiction, fit piecewise linear logit-DS with breakpoint at
# tau in {2013, 2014, 2015, 2018, 2019, 2020, 2022}; compute DIC; report
# the best tau per jurisdiction.
#
# Outputs:
#   outputs/tables/changepoint_rw1_jumps.csv          -- national RW1 first-diffs
#   outputs/tables/changepoint_jurisdiction_break.csv -- best tau per jurisdiction
#   outputs/figures/fig_supp_changepoints.png
###############################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(INLA)
  library(patchwork)
})

cat("=== 05d: Bayesian changepoint analysis ===\n\n")

set.seed(42)
N_POST <- 1000

panel <- read_csv("data/processed/panel_jurisdiction_year.csv",
                  show_col_types = FALSE) %>%
  arrange(jurisdiction, year) %>%
  mutate(
    post2022 = as.integer(year >= 2022),
    ceftriaxone_ds_n = round(ceftriaxone_ds_n),
    isolates_tested = round(isolates_tested)
  )

jurisdictions <- sort(unique(panel$jurisdiction))
years <- sort(unique(panel$year))   # 2010-2024
n_years <- length(years)
yr_min <- min(years)

# =============================================================================
# 1. NATIONAL RW1 FIRST-DIFFERENCE ANALYSIS
# =============================================================================

cat("--- 1. National RW1 first-difference changepoint scan ---\n")

# Refit the primary 06c spec to get clean RW1 posterior samples
prior_iid_int <- list(prec = list(prior = "pc.prec", param = c(2, 0.05)))
prior_rw1     <- list(prec = list(prior = "pc.prec", param = c(1, 0.05)))

data_inla <- panel %>%
  mutate(
    jur_int = jurisdiction_id,
    yr_factor = year - yr_min + 1,
    isolates_for_inla = pmax(isolates_tested, 1L)
  )

fit <- inla(
  ceftriaxone_ds_n ~ 1 + post2022 +
    f(jur_int, model = "iid", hyper = prior_iid_int) +
    f(yr_factor, model = "rw1", hyper = prior_rw1,
      constr = TRUE, scale.model = TRUE),
  family = "binomial", Ntrials = isolates_for_inla, data = data_inla,
  control.predictor = list(link = 1, compute = TRUE),
  control.compute = list(config = TRUE),
  control.fixed = list(mean = 0, prec = 0.1,
                       mean.intercept = 0, prec.intercept = 0.1),
  verbose = FALSE
)
cat(sprintf("  Model fitted; drawing %d posterior samples...\n", N_POST))

ps <- inla.posterior.sample(N_POST, fit, seed = 42L)

# Extract RW1 gamma_t draws
extract_rw1 <- function(s) {
  rn <- rownames(s$latent)
  rw1_names <- paste0("yr_factor:", 1:n_years)
  s$latent[rw1_names, 1]
}
gamma_post <- vapply(ps, extract_rw1, numeric(n_years))   # [n_years x N_POST]

# First differences
delta_post <- diff(gamma_post)   # [(n_years-1) x N_POST]
diff_years <- years[-1]          # years 2011-2024 (delta corresponds to t)

# Summarise
diff_summary <- tibble(
  year = diff_years,
  delta_mean = rowMeans(delta_post),
  delta_lo95 = apply(delta_post, 1, quantile, 0.025),
  delta_hi95 = apply(delta_post, 1, quantile, 0.975),
  abs_mean = rowMeans(abs(delta_post)),
  p_abs_gt_0.5 = rowMeans(abs(delta_post) > 0.5),
  p_abs_gt_1   = rowMeans(abs(delta_post) > 1.0)
)

cat("\nRW1 first differences (logit scale):\n")
print(diff_summary %>% mutate(across(where(is.numeric), ~round(., 3))))

write_csv(diff_summary, "outputs/tables/changepoint_rw1_jumps.csv")
cat("\n  Saved: outputs/tables/changepoint_rw1_jumps.csv\n")

# =============================================================================
# 2. PER-JURISDICTION PROFILE-LIKELIHOOD CHANGEPOINT
# =============================================================================

cat("\n--- 2. Per-jurisdiction profile-likelihood changepoint scan ---\n")

candidate_taus <- c(2013, 2014, 2015, 2018, 2019, 2020, 2022)

profile_one <- function(jur, tau) {
  sub <- panel %>% filter(jurisdiction == jur)
  sub$t_pre  <- pmin(sub$year - tau, 0)   # negative for years <= tau, 0 after
  sub$t_post <- pmax(sub$year - tau, 0)   # 0 before tau, positive for years > tau

  # Fit binomial logit with two slopes
  fit_jur <- tryCatch(
    glm(cbind(ceftriaxone_ds_n, isolates_tested - ceftriaxone_ds_n) ~
          t_pre + t_post,
        data = sub, family = binomial),
    error = function(e) NULL
  )
  if (is.null(fit_jur) || any(is.na(coef(fit_jur)))) return(NULL)

  tibble(
    jurisdiction = jur,
    tau = tau,
    aic = AIC(fit_jur),
    deviance = fit_jur$deviance,
    slope_pre  = coef(fit_jur)["t_pre"],
    slope_post = coef(fit_jur)["t_post"],
    slope_diff = coef(fit_jur)["t_post"] - coef(fit_jur)["t_pre"],
    converged = fit_jur$converged
  )
}

profiles <- map2_dfr(rep(jurisdictions, each = length(candidate_taus)),
                     rep(candidate_taus, times = length(jurisdictions)),
                     profile_one)

# Best tau per jurisdiction (lowest AIC)
best_break <- profiles %>%
  group_by(jurisdiction) %>%
  slice_min(aic, n = 1) %>%
  ungroup() %>%
  arrange(jurisdiction)

cat("\nBest break-point year per jurisdiction (lowest AIC):\n")
print(best_break %>%
        mutate(across(c(aic, deviance, starts_with("slope")), ~round(., 3))))

# Compare to no-break null
null_aics <- map_dbl(jurisdictions, function(jur) {
  sub <- panel %>% filter(jurisdiction == jur)
  fit_null <- tryCatch(
    glm(cbind(ceftriaxone_ds_n, isolates_tested - ceftriaxone_ds_n) ~
          I(year - 2024),
        data = sub, family = binomial),
    error = function(e) NULL
  )
  if (is.null(fit_null)) NA_real_ else AIC(fit_null)
})

best_break <- best_break %>%
  left_join(tibble(jurisdiction = jurisdictions, null_aic = null_aics),
            by = "jurisdiction") %>%
  mutate(delta_aic = aic - null_aic,
         break_supported = delta_aic < -2)

cat("\nBreak-point support (deltaAIC vs null linear; <-2 supports break):\n")
print(best_break %>%
        select(jurisdiction, tau, null_aic, aic, delta_aic,
               break_supported) %>%
        mutate(across(where(is.numeric), ~round(., 2))))

write_csv(best_break, "outputs/tables/changepoint_jurisdiction_break.csv")
cat("\n  Saved: outputs/tables/changepoint_jurisdiction_break.csv\n")

# =============================================================================
# FIGURE
# =============================================================================

p_diff <- ggplot(diff_summary, aes(x = year, y = delta_mean)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_errorbar(aes(ymin = delta_lo95, ymax = delta_hi95),
                width = 0.3, linewidth = 0.5, colour = "grey40") +
  geom_point(aes(colour = p_abs_gt_0.5), size = 3) +
  scale_colour_gradient(low = "grey80", high = "darkred",
                         name = "P(|delta| > 0.5)") +
  scale_x_continuous(breaks = seq(2010, 2024, 2)) +
  labs(title = "RW1 first-differences (national temporal trend)",
       subtitle = "Posterior delta_t = gamma_t - gamma_{t-1} on logit scale; large |delta| = candidate changepoint",
       x = NULL, y = "Posterior delta (logit scale)") +
  theme_minimal(base_size = 11)

p_breaks <- best_break %>%
  ggplot(aes(x = reorder(jurisdiction, -delta_aic), y = delta_aic,
             fill = break_supported)) +
  geom_col(width = 0.65) +
  geom_text(aes(label = paste0("tau=", tau)), vjust = -0.5, size = 3.5) +
  geom_hline(yintercept = -2, linetype = "dashed", colour = "darkred") +
  scale_fill_manual(values = c(`TRUE` = "steelblue", `FALSE` = "grey60"),
                    name = "Break supported (deltaAIC < -2)") +
  labs(title = "Per-jurisdiction best-break year",
       subtitle = "Lowest AIC over candidate taus {2013, 2014, 2015, 2018, 2019, 2020, 2022}; deltaAIC vs no-break linear null",
       x = NULL, y = "deltaAIC (best break - linear null)") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom")

p_combined <- p_diff / p_breaks +
  plot_layout(heights = c(1, 1)) +
  plot_annotation(
    title = "Tier 3.2 — Bayesian changepoint analysis",
    theme = theme(plot.title = element_text(face = "bold"))
  )

ggsave("outputs/figures/fig_supp_changepoints.png",
       p_combined, width = 11, height = 9, dpi = 300, bg = "white")
cat("  Saved: outputs/figures/fig_supp_changepoints.png\n")

cat("\n=== 05d: Changepoint analysis complete ===\n")
