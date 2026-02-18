###############################################################################
# 05_bym_spatiotemporal.R
# Bayesian spatio-temporal modelling of AMR gonorrhoea using BYM framework
#
# Models fitted via R-INLA (Integrated Nested Laplace Approximation)
#
# Model structure:
#   Y_it ~ Poisson(E_it * theta_it)
#   log(theta_it) = alpha + u_i + v_i + gamma_t + phi_it
#
# Where:
#   Y_it = observed ceftriaxone DS count in jurisdiction i, year t
#   E_it = expected count (isolates * national DS rate)
#   u_i  = ICAR spatial effect (structured)
#   v_i  = IID spatial effect (unstructured)
#   gamma_t = temporal trend (RW1 or RW2)
#   phi_it  = space-time interaction
#
# Models compared:
#   M1: Intercept only (null)
#   M2: Spatial only (BYM)
#   M3: Temporal only (RW1)
#   M4: Spatial + Temporal
#   M5: Spatial + Temporal + Space-Time interaction (Type I-IV)
#
# Output:
#   outputs/tables/model_comparison.csv
#   outputs/tables/posterior_estimates.csv
#   outputs/figures/fig05_spatial_effects.png
#   outputs/figures/fig06_temporal_trend.png
#   outputs/figures/fig07_fitted_vs_observed.png
###############################################################################

library(tidyverse)
library(INLA)
library(sf)
library(patchwork)

# =============================================================================
# 0. LOAD DATA
# =============================================================================

cat("=== Loading data for BYM modelling ===\n")

panel <- read_csv("data/processed/panel_jurisdiction_year.csv",
                  show_col_types = FALSE)

# Load INLA graph file
graph_file <- "data/spatial/aus_states.graph"

# Load spatial data for mapping
aus_states <- tryCatch(
  st_read("data/spatial/aus_states.gpkg", quiet = TRUE),
  error = function(e) NULL
)

# Jurisdictions and time setup
jurisdictions <- c("ACT", "NSW", "NT", "QLD", "SA", "TAS", "VIC", "WA")
n_jur <- length(jurisdictions)
n_years <- n_distinct(panel$year)
years <- sort(unique(panel$year))

cat("  Jurisdictions:", n_jur, "\n")
cat("  Years:", min(years), "-", max(years), "(", n_years, ")\n")

# =============================================================================
# 1. PREPARE MODEL DATA
# =============================================================================

cat("\n=== Preparing model data ===\n")

# Focus on ceftriaxone DS as primary outcome
# Use FULL time series (2010-2024) but note MIC threshold change
# Model the count of DS isolates as Poisson with expected count offset

model_data <- panel %>%
  arrange(jurisdiction_id, year) %>%
  mutate(
    # Outcome: observed DS count
    y = ceftriaxone_ds_n,

    # Expected count (based on national rate)
    E = expected_ceftriaxone_ds,

    # Ensure E > 0 (replace zeros with small value)
    E = pmax(E, 0.01),

    # Spatial indices
    id_space = jurisdiction_id,          # For BYM spatial effect
    id_space_iid = jurisdiction_id,      # For unstructured effect
    id_space_icar = jurisdiction_id,     # For ICAR effect

    # Temporal index
    id_time = time_index,                # For RW1/RW2 temporal effect
    id_time_iid = time_index,            # For IID time effect

    # Space-time interaction index
    id_spacetime = (jurisdiction_id - 1) * n_years + time_index,

    # MIC threshold indicator (covariate)
    mic_who = as.integer(year >= 2022),

    # Log notification rate (covariate)
    log_notif_rate = log(notification_rate + 1)
  )

cat("  Rows:", nrow(model_data), "\n")
cat("  Total observed DS:", sum(model_data$y), "\n")
cat("  Total expected DS:", round(sum(model_data$E), 1), "\n")
cat("  Years with WHO threshold:", sum(model_data$mic_who) / n_jur, "\n")

# =============================================================================
# 2. MODEL SPECIFICATIONS
# =============================================================================

cat("\n=== Fitting models ===\n")

# Default priors (INLA defaults for BYM2)
# PC prior for spatial precision: P(sigma > 1) = 0.01
# PC prior for mixing parameter phi: P(phi < 0.5) = 0.5

# --- M1: Null model (intercept only) ---
cat("  M1: Null model...\n")
m1 <- inla(
  y ~ 1 + mic_who,
  family = "poisson",
  data = model_data,
  E = E,
  control.compute = list(dic = TRUE, waic = TRUE, config = TRUE),
  control.predictor = list(compute = TRUE)
)

# --- M2: Spatial only (BYM2) ---
cat("  M2: Spatial BYM2...\n")
m2 <- inla(
  y ~ 1 + mic_who +
    f(id_space, model = "bym2", graph = graph_file,
      hyper = list(
        prec = list(prior = "pc.prec", param = c(1, 0.01)),
        phi = list(prior = "pc", param = c(0.5, 0.5))
      )),
  family = "poisson",
  data = model_data,
  E = E,
  control.compute = list(dic = TRUE, waic = TRUE, config = TRUE),
  control.predictor = list(compute = TRUE)
)

# --- M3: Temporal only (RW1) ---
cat("  M3: Temporal RW1...\n")
m3 <- inla(
  y ~ 1 + mic_who +
    f(id_time, model = "rw1",
      hyper = list(prec = list(prior = "pc.prec", param = c(0.5, 0.01)))),
  family = "poisson",
  data = model_data,
  E = E,
  control.compute = list(dic = TRUE, waic = TRUE, config = TRUE),
  control.predictor = list(compute = TRUE)
)

# --- M4: Spatial + Temporal ---
cat("  M4: Spatial + Temporal...\n")
m4 <- inla(
  y ~ 1 + mic_who +
    f(id_space, model = "bym2", graph = graph_file,
      hyper = list(
        prec = list(prior = "pc.prec", param = c(1, 0.01)),
        phi = list(prior = "pc", param = c(0.5, 0.5))
      )) +
    f(id_time, model = "rw1",
      hyper = list(prec = list(prior = "pc.prec", param = c(0.5, 0.01)))),
  family = "poisson",
  data = model_data,
  E = E,
  control.compute = list(dic = TRUE, waic = TRUE, config = TRUE),
  control.predictor = list(compute = TRUE)
)

# --- M5: Spatial + Temporal + Type I interaction ---
# Type I: IID x IID (unstructured space-time interaction)
cat("  M5: Spatial + Temporal + Interaction (Type I)...\n")
m5 <- inla(
  y ~ 1 + mic_who +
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
  control.predictor = list(compute = TRUE)
)

# --- M6: With notification rate covariate ---
cat("  M6: Full model + notification rate covariate...\n")
m6 <- inla(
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
  control.predictor = list(compute = TRUE)
)

# =============================================================================
# 3. MODEL COMPARISON
# =============================================================================

cat("\n=== Model comparison ===\n")

models <- list(M1 = m1, M2 = m2, M3 = m3, M4 = m4, M5 = m5, M6 = m6)
model_names <- c(
  "M1: Null + MIC threshold",
  "M2: BYM2 spatial",
  "M3: RW1 temporal",
  "M4: BYM2 + RW1",
  "M5: BYM2 + RW1 + interaction",
  "M6: M5 + notification rate"
)

comparison <- tibble(
  model = names(models),
  description = model_names,
  dic = map_dbl(models, ~ .x$dic$dic),
  p_dic = map_dbl(models, ~ .x$dic$p.eff),
  waic = map_dbl(models, ~ .x$waic$waic),
  p_waic = map_dbl(models, ~ .x$waic$p.eff),
  marginal_loglik = map_dbl(models, ~ .x$mlik[1, 1])
) %>%
  mutate(
    delta_dic = dic - min(dic),
    delta_waic = waic - min(waic)
  ) %>%
  arrange(waic)

cat("\nModel comparison table:\n")
print(comparison, width = Inf)

write_csv(comparison, "outputs/tables/model_comparison.csv")
cat("  Saved: outputs/tables/model_comparison.csv\n")

# =============================================================================
# 4. BEST MODEL RESULTS
# =============================================================================

cat("\n=== Best model results ===\n")

# Select best model by WAIC
best_model_name <- comparison$model[1]
best_model <- models[[best_model_name]]
cat("  Best model:", best_model_name, "-", comparison$description[1], "\n")

# Fixed effects
cat("\nFixed effects:\n")
print(round(best_model$summary.fixed, 4))

# Hyperparameters
cat("\nHyperparameters:\n")
print(round(best_model$summary.hyperpar, 4))

# =============================================================================
# 5. EXTRACT SPATIAL EFFECTS
# =============================================================================

cat("\n=== Extracting spatial effects ===\n")

# Use M5 (or best model with spatial component)
spatial_model <- if (best_model_name %in% c("M1", "M3")) m5 else best_model

# BYM2 spatial effects (first n_jur are combined, next n_jur are structured)
spatial_effects <- tibble(
  jurisdiction = jurisdictions,
  jurisdiction_id = 1:n_jur,
  # Total spatial effect (u_i + v_i combined in BYM2)
  mean_spatial = spatial_model$summary.random$id_space$mean[1:n_jur],
  sd_spatial = spatial_model$summary.random$id_space$sd[1:n_jur],
  q025_spatial = spatial_model$summary.random$id_space$`0.025quant`[1:n_jur],
  q975_spatial = spatial_model$summary.random$id_space$`0.975quant`[1:n_jur],
  # Relative risk (exponentiated)
  rr_spatial = exp(mean_spatial),
  rr_lower = exp(q025_spatial),
  rr_upper = exp(q975_spatial)
)

cat("\nJurisdiction-specific spatial relative risks:\n")
spatial_effects %>%
  mutate(across(where(is.numeric), ~round(., 3))) %>%
  select(jurisdiction, rr_spatial, rr_lower, rr_upper) %>%
  arrange(desc(rr_spatial)) %>%
  print()

# =============================================================================
# 6. EXTRACT TEMPORAL TREND
# =============================================================================

cat("\n=== Extracting temporal trend ===\n")

temporal_effects <- tibble(
  year = years,
  time_index = 1:n_years,
  mean_temporal = spatial_model$summary.random$id_time$mean,
  sd_temporal = spatial_model$summary.random$id_time$sd,
  q025_temporal = spatial_model$summary.random$id_time$`0.025quant`,
  q975_temporal = spatial_model$summary.random$id_time$`0.975quant`,
  rr_temporal = exp(mean_temporal),
  rr_lower = exp(q025_temporal),
  rr_upper = exp(q975_temporal)
)

cat("\nTemporal relative risks:\n")
temporal_effects %>%
  mutate(across(where(is.numeric), ~round(., 3))) %>%
  select(year, rr_temporal, rr_lower, rr_upper) %>%
  print(n = 20)

# =============================================================================
# 7. FITTED VALUES AND MODEL FIT
# =============================================================================

cat("\n=== Model fit assessment ===\n")

model_data$fitted <- spatial_model$summary.fitted.values$mean * model_data$E
model_data$fitted_lower <- spatial_model$summary.fitted.values$`0.025quant` * model_data$E
model_data$fitted_upper <- spatial_model$summary.fitted.values$`0.975quant` * model_data$E

# Correlation between observed and fitted
cor_obs_fit <- cor(model_data$y, model_data$fitted, use = "complete.obs")
cat("  Correlation (observed vs fitted):", round(cor_obs_fit, 3), "\n")

# =============================================================================
# 8. SAVE POSTERIOR ESTIMATES
# =============================================================================

posterior_estimates <- bind_rows(
  spatial_effects %>%
    select(jurisdiction, mean = mean_spatial, sd = sd_spatial,
           q025 = q025_spatial, q975 = q975_spatial) %>%
    mutate(effect = "spatial", year = NA),
  temporal_effects %>%
    select(year, mean = mean_temporal, sd = sd_temporal,
           q025 = q025_temporal, q975 = q975_temporal) %>%
    mutate(effect = "temporal", jurisdiction = NA)
)

write_csv(posterior_estimates, "outputs/tables/posterior_estimates.csv")
cat("  Saved: outputs/tables/posterior_estimates.csv\n")

# =============================================================================
# 9. FIGURES
# =============================================================================

cat("\n=== Generating figures ===\n")

# --- Fig 5: Spatial relative risks ---
fig5 <- ggplot(spatial_effects,
               aes(x = reorder(jurisdiction, rr_spatial), y = rr_spatial)) +
  geom_point(size = 3, colour = "#377EB8") +
  geom_errorbar(aes(ymin = rr_lower, ymax = rr_upper),
                width = 0.2, colour = "#377EB8") +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50") +
  coord_flip() +
  labs(
    title = "Jurisdiction-specific spatial relative risks for ceftriaxone DS",
    subtitle = paste("BYM2 model,", min(years), "\u2013", max(years)),
    x = "",
    y = "Relative Risk (95% CrI)"
  ) +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold"))

ggsave("outputs/figures/fig05_spatial_effects.png",
       fig5, width = 8, height = 5, dpi = 300, bg = "white")
cat("  Saved: outputs/figures/fig05_spatial_effects.png\n")

# --- Fig 6: Temporal trend ---
fig6 <- ggplot(temporal_effects, aes(x = year, y = rr_temporal)) +
  geom_ribbon(aes(ymin = rr_lower, ymax = rr_upper),
              fill = "#377EB8", alpha = 0.2) +
  geom_line(colour = "#377EB8", linewidth = 1) +
  geom_point(colour = "#377EB8", size = 2) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_vline(xintercept = 2021.5, linetype = "dotted", colour = "grey40") +
  scale_x_continuous(breaks = seq(2010, 2024, 2)) +
  labs(
    title = "Temporal trend in ceftriaxone DS relative risk",
    subtitle = paste("RW1 temporal effect,", min(years), "\u2013", max(years)),
    x = "Year",
    y = "Relative Risk (95% CrI)"
  ) +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold"))

ggsave("outputs/figures/fig06_temporal_trend.png",
       fig6, width = 9, height = 5, dpi = 300, bg = "white")
cat("  Saved: outputs/figures/fig06_temporal_trend.png\n")

# --- Fig 7: Observed vs Fitted ---
fig7 <- ggplot(model_data, aes(x = fitted, y = y)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
  geom_point(aes(colour = jurisdiction), size = 2, alpha = 0.7) +
  geom_errorbarh(aes(xmin = fitted_lower, xmax = fitted_upper, colour = jurisdiction),
                 alpha = 0.3, height = 0) +
  scale_colour_manual(values = c(
    "ACT" = "#E41A1C", "NSW" = "#377EB8", "NT" = "#4DAF4A", "QLD" = "#984EA3",
    "SA" = "#FF7F00", "TAS" = "#A65628", "VIC" = "#F781BF", "WA" = "#999999"
  )) +
  labs(
    title = "Observed vs. fitted ceftriaxone DS counts",
    subtitle = paste("r =", round(cor_obs_fit, 3)),
    x = "Fitted (posterior mean)",
    y = "Observed",
    colour = "Jurisdiction"
  ) +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold"))

ggsave("outputs/figures/fig07_fitted_vs_observed.png",
       fig7, width = 8, height = 6, dpi = 300, bg = "white")
cat("  Saved: outputs/figures/fig07_fitted_vs_observed.png\n")

# --- Fig 8: Jurisdiction-specific fitted trends ---
fig8 <- ggplot(model_data, aes(x = year)) +
  geom_ribbon(aes(ymin = fitted_lower, ymax = fitted_upper),
              fill = "#377EB8", alpha = 0.2) +
  geom_line(aes(y = fitted), colour = "#377EB8", linewidth = 0.8) +
  geom_point(aes(y = y), colour = "black", size = 1.5) +
  facet_wrap(~jurisdiction, scales = "free_y", ncol = 4) +
  scale_x_continuous(breaks = seq(2010, 2024, 4)) +
  labs(
    title = "Observed and fitted ceftriaxone DS counts by jurisdiction",
    subtitle = "Black dots = observed; blue line = fitted (95% CrI shaded)",
    x = "Year",
    y = "DS isolate count"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold"),
    strip.text = element_text(face = "bold")
  )

ggsave("outputs/figures/fig08_jurisdiction_fitted.png",
       fig8, width = 12, height = 6, dpi = 300, bg = "white")
cat("  Saved: outputs/figures/fig08_jurisdiction_fitted.png\n")

# =============================================================================
# 10. SENSITIVITY: AZITHROMYCIN RESISTANCE MODEL
# =============================================================================

cat("\n=== Sensitivity: Azithromycin resistance model ===\n")

model_data_azith <- model_data %>%
  mutate(
    y_azith = azithromycin_r_n,
    E_azith = expected_azithromycin_r,
    E_azith = pmax(E_azith, 0.01)
  )

m_azith <- inla(
  y_azith ~ 1 +
    f(id_space, model = "bym2", graph = graph_file,
      hyper = list(
        prec = list(prior = "pc.prec", param = c(1, 0.01)),
        phi = list(prior = "pc", param = c(0.5, 0.5))
      )) +
    f(id_time, model = "rw1",
      hyper = list(prec = list(prior = "pc.prec", param = c(0.5, 0.01)))),
  family = "poisson",
  data = model_data_azith,
  E = E_azith,
  control.compute = list(dic = TRUE, waic = TRUE),
  control.predictor = list(compute = TRUE)
)

cat("  Azithromycin model DIC:", round(m_azith$dic$dic, 1), "\n")
cat("  Azithromycin model WAIC:", round(m_azith$waic$waic, 1), "\n")

# Azithromycin spatial effects
azith_spatial <- tibble(
  jurisdiction = jurisdictions,
  rr_azith = exp(m_azith$summary.random$id_space$mean[1:n_jur]),
  rr_lower = exp(m_azith$summary.random$id_space$`0.025quant`[1:n_jur]),
  rr_upper = exp(m_azith$summary.random$id_space$`0.975quant`[1:n_jur])
)

cat("\nAzithromycin spatial relative risks:\n")
azith_spatial %>%
  mutate(across(where(is.numeric), ~round(., 3))) %>%
  arrange(desc(rr_azith)) %>%
  print()

cat("\n=== BYM spatio-temporal modelling complete ===\n")
