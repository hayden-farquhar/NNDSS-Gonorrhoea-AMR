###############################################################################
# 09_sensitivity_validation.R
# Sensitivity analyses, model diagnostics, and data validation
#
# Analyses:
#   1. Internal data validation (DS counts, totals)
#   2. Prior sensitivity analysis (vary PC priors)
#   3. Posterior exceedance probabilities P(RR > 1)
#   4. Variance decomposition (spatial / temporal / interaction)
#   5. CPO/PIT model diagnostics
#   6. Space-time interaction effects (jurisdiction-year residuals)
#   7. Alternative interaction structures (Type II, III, IV)
#   8. Pooled small-jurisdiction sensitivity (ACT + TAS + NT)
#
# Output:
#   outputs/tables/sensitivity_prior.csv
#   outputs/tables/exceedance_probabilities.csv
#   outputs/tables/variance_decomposition.csv
#   outputs/tables/interaction_type_comparison.csv
#   outputs/tables/data_validation.csv
#   outputs/tables/pooled_jurisdiction_sensitivity.csv
#   outputs/figures/fig_supp_spacetime_interaction.png
#   outputs/figures/fig_supp_cpo_diagnostics.png
#   outputs/figures/fig_supp_pit_histogram.png
###############################################################################

library(tidyverse)
library(INLA)
library(patchwork)

# =============================================================================
# 0. LOAD DATA AND REBUILD MODEL DATA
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
# 1. INTERNAL DATA VALIDATION
# =============================================================================

cat("\n=== 1. Internal data validation ===\n")

validation <- panel %>%
  mutate(
    # Recalculate DS count from percentage and isolates
    ds_recalc = round(ceftriaxone_ds_pct / 100 * isolates_tested),
    ds_diff = ceftriaxone_ds_n - ds_recalc,
    # Flag discrepancies
    discrepancy = abs(ds_diff) > 1
  )

n_discrep <- sum(validation$discrepancy)
cat("  Total jurisdiction-years:", nrow(validation), "\n")
cat("  DS count discrepancies (|diff| > 1):", n_discrep, "\n")

if (n_discrep > 0) {
  cat("\n  Discrepant records:\n")
  validation %>%
    filter(discrepancy) %>%
    select(year, jurisdiction, isolates_tested, ceftriaxone_ds_pct,
           ceftriaxone_ds_n, ds_recalc, ds_diff) %>%
    print(n = 30)
}

# Check annual national totals
annual_totals <- panel %>%
  group_by(year) %>%
  summarise(
    total_isolates = sum(isolates_tested),
    total_ds = sum(ceftriaxone_ds_n),
    national_ds_pct = total_ds / total_isolates * 100,
    reported_national_pct = first(national_ceftriaxone_ds_pct),
    pct_diff = abs(national_ds_pct - reported_national_pct),
    .groups = "drop"
  )

cat("\n  Annual totals vs reported national rates:\n")
annual_totals %>%
  mutate(across(where(is.numeric), ~round(., 2))) %>%
  print(n = 20)

write_csv(
  bind_rows(
    validation %>% select(year, jurisdiction, ds_diff, discrepancy) %>%
      mutate(check = "ds_count"),
    annual_totals %>% select(year, pct_diff) %>%
      mutate(jurisdiction = "National", discrepancy = pct_diff > 0.5, check = "national_rate")
  ),
  "outputs/tables/data_validation.csv"
)
cat("  Saved: outputs/tables/data_validation.csv\n")


# =============================================================================
# 2. PRIOR SENSITIVITY ANALYSIS
# =============================================================================

cat("\n=== 2. Prior sensitivity analysis ===\n")

# Reference model (M6 priors): sigma_spatial > 1 @ 0.01, phi < 0.5 @ 0.5,
#                                sigma_temporal > 0.5 @ 0.01

# Define prior scenarios
prior_scenarios <- list(
  "Reference" = list(
    spatial_prec = c(1, 0.01), phi = c(0.5, 0.5), temporal_prec = c(0.5, 0.01)
  ),
  "Wider spatial" = list(
    spatial_prec = c(2, 0.01), phi = c(0.5, 0.5), temporal_prec = c(0.5, 0.01)
  ),
  "Tighter spatial" = list(
    spatial_prec = c(0.5, 0.01), phi = c(0.5, 0.5), temporal_prec = c(0.5, 0.01)
  ),
  "Favour ICAR" = list(
    spatial_prec = c(1, 0.01), phi = c(0.5, 0.8), temporal_prec = c(0.5, 0.01)
  ),
  "Wider temporal" = list(
    spatial_prec = c(1, 0.01), phi = c(0.5, 0.5), temporal_prec = c(1, 0.01)
  )
)

sensitivity_results <- list()

for (scenario_name in names(prior_scenarios)) {
  cat("  Fitting:", scenario_name, "... ")
  priors <- prior_scenarios[[scenario_name]]

  fit <- tryCatch({
    inla(
      y ~ 1 + mic_who + log_notif_rate +
        f(id_space, model = "bym2", graph = graph_file,
          hyper = list(
            prec = list(prior = "pc.prec", param = priors$spatial_prec),
            phi = list(prior = "pc", param = priors$phi)
          )) +
        f(id_time, model = "rw1",
          hyper = list(prec = list(prior = "pc.prec", param = priors$temporal_prec))) +
        f(id_spacetime, model = "iid",
          hyper = list(prec = list(prior = "pc.prec", param = c(0.5, 0.01)))),
      family = "poisson",
      data = model_data,
      E = E,
      control.compute = list(dic = TRUE, waic = TRUE, cpo = TRUE),
      control.predictor = list(compute = TRUE)
    )
  }, error = function(e) { cat("FAILED\n"); NULL })

  if (is.null(fit)) next
  cat("done\n")

  # Extract spatial RRs
  spatial_rr <- tibble(
    jurisdiction = jurisdictions,
    rr = exp(fit$summary.random$id_space$mean[1:n_jur]),
    rr_lower = exp(fit$summary.random$id_space$`0.025quant`[1:n_jur]),
    rr_upper = exp(fit$summary.random$id_space$`0.975quant`[1:n_jur])
  )

  sensitivity_results[[scenario_name]] <- spatial_rr %>%
    mutate(
      scenario = scenario_name,
      waic = fit$waic$waic,
      notif_beta = fit$summary.fixed["log_notif_rate", "mean"],
      notif_lower = fit$summary.fixed["log_notif_rate", "0.025quant"],
      notif_upper = fit$summary.fixed["log_notif_rate", "0.975quant"]
    )
}

sensitivity_df <- bind_rows(sensitivity_results)
cat("\n  Spatial RR comparison across prior scenarios:\n")
sensitivity_df %>%
  filter(jurisdiction %in% c("VIC", "NSW", "NT")) %>%
  select(scenario, jurisdiction, rr, rr_lower, rr_upper, waic) %>%
  mutate(across(where(is.numeric), ~round(., 3))) %>%
  pivot_wider(names_from = jurisdiction, values_from = c(rr, rr_lower, rr_upper)) %>%
  print()

write_csv(sensitivity_df, "outputs/tables/sensitivity_prior.csv")
cat("  Saved: outputs/tables/sensitivity_prior.csv\n")


# =============================================================================
# 3. POSTERIOR EXCEEDANCE PROBABILITIES
# =============================================================================

cat("\n=== 3. Posterior exceedance probabilities ===\n")

# Refit reference model to get marginals
cat("  Fitting reference model with marginals...\n")
m_ref <- inla(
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
  control.compute = list(dic = TRUE, waic = TRUE, cpo = TRUE, config = TRUE),
  control.predictor = list(compute = TRUE)
)

# P(RR > 1) = P(spatial effect > 0) for each jurisdiction
exceedance <- tibble(
  jurisdiction = jurisdictions,
  mean_effect = m_ref$summary.random$id_space$mean[1:n_jur],
  rr = exp(mean_effect),
  rr_lower = exp(m_ref$summary.random$id_space$`0.025quant`[1:n_jur]),
  rr_upper = exp(m_ref$summary.random$id_space$`0.975quant`[1:n_jur])
)

# Calculate exceedance probability from marginals
for (i in 1:n_jur) {
  marg <- m_ref$marginals.random$id_space[[i]]
  # P(effect > 0) = P(RR > 1)
  exceedance$p_rr_gt_1[i] <- 1 - inla.pmarginal(0, marg)
  # P(RR > 1.5) — substantially elevated risk
  exceedance$p_rr_gt_1.5[i] <- 1 - inla.pmarginal(log(1.5), marg)
  # P(RR > 2.0)
  exceedance$p_rr_gt_2.0[i] <- 1 - inla.pmarginal(log(2.0), marg)
}

cat("\n  Posterior exceedance probabilities:\n")
exceedance %>%
  select(jurisdiction, rr, p_rr_gt_1, p_rr_gt_1.5, p_rr_gt_2.0) %>%
  mutate(across(where(is.numeric), ~round(., 3))) %>%
  arrange(desc(rr)) %>%
  print()

write_csv(exceedance, "outputs/tables/exceedance_probabilities.csv")
cat("  Saved: outputs/tables/exceedance_probabilities.csv\n")


# =============================================================================
# 4. VARIANCE DECOMPOSITION
# =============================================================================

cat("\n=== 4. Variance decomposition ===\n")

# Extract variance components from hyperparameters
# BYM2: precision -> variance = 1/precision
hyper <- m_ref$summary.hyperpar

cat("\n  Hyperparameter summary:\n")
print(round(hyper, 4))

# Extract variances from random effects
var_spatial <- var(m_ref$summary.random$id_space$mean[1:n_jur])
var_temporal <- var(m_ref$summary.random$id_time$mean)
var_interaction <- var(m_ref$summary.random$id_spacetime$mean)
var_total <- var_spatial + var_temporal + var_interaction

variance_decomp <- tibble(
  component = c("Spatial (u_i + v_i)", "Temporal (gamma_t)",
                "Space-time interaction (phi_it)", "Total"),
  variance = c(var_spatial, var_temporal, var_interaction, var_total),
  pct_total = c(var_spatial, var_temporal, var_interaction, var_total) / var_total * 100
)

cat("\n  Variance decomposition (posterior means):\n")
variance_decomp %>%
  mutate(across(where(is.numeric), ~round(., 4))) %>%
  print()

write_csv(variance_decomp, "outputs/tables/variance_decomposition.csv")
cat("  Saved: outputs/tables/variance_decomposition.csv\n")


# =============================================================================
# 5. CPO / PIT DIAGNOSTICS
# =============================================================================

cat("\n=== 5. CPO/PIT diagnostics ===\n")

cpo_vals <- m_ref$cpo$cpo
pit_vals <- m_ref$cpo$pit

# CPO failure check
cpo_failures <- sum(m_ref$cpo$failure > 0, na.rm = TRUE)
cat("  CPO failures:", cpo_failures, "of", length(cpo_vals), "\n")

# Log pseudo-marginal likelihood (sum of log CPO)
lcpo <- -sum(log(cpo_vals), na.rm = TRUE)
cat("  -sum(log(CPO)) =", round(lcpo, 2), "\n")

# Identify influential observations (low CPO)
cpo_df <- model_data %>%
  select(year, jurisdiction, y, E) %>%
  mutate(
    cpo = cpo_vals,
    pit = pit_vals,
    log_cpo = log(cpo),
    # Flag influential: CPO < mean - 2*SD
    influential = log_cpo < (mean(log_cpo, na.rm = TRUE) - 2 * sd(log_cpo, na.rm = TRUE))
  )

cat("\n  Influential observations (low CPO):\n")
cpo_df %>%
  filter(influential) %>%
  select(year, jurisdiction, y, cpo, log_cpo) %>%
  mutate(across(where(is.numeric), ~round(., 4))) %>%
  arrange(cpo) %>%
  print()

# CPO plot
fig_cpo <- ggplot(cpo_df, aes(x = seq_along(cpo), y = log_cpo)) +
  geom_point(aes(colour = influential), size = 1.5, alpha = 0.7) +
  geom_hline(yintercept = mean(cpo_df$log_cpo, na.rm = TRUE) - 2 * sd(cpo_df$log_cpo, na.rm = TRUE),
             linetype = "dashed", colour = "red") +
  scale_colour_manual(values = c("FALSE" = "grey50", "TRUE" = "red"),
                      labels = c("Normal", "Influential"), name = NULL) +
  geom_text(data = cpo_df %>% filter(influential),
            aes(label = paste(jurisdiction, year)),
            size = 2.5, nudge_y = 0.3, colour = "red") +
  labs(x = "Observation index", y = "log(CPO)",
       title = "Conditional Predictive Ordinates") +
  theme_minimal(base_size = 10) +
  theme(plot.title = element_text(face = "bold", size = 11))

# PIT histogram (should be uniform if model is well-calibrated)
fig_pit <- ggplot(cpo_df, aes(x = pit)) +
  geom_histogram(bins = 10, fill = "steelblue", colour = "white", alpha = 0.8) +
  geom_hline(yintercept = nrow(cpo_df) / 10, linetype = "dashed", colour = "red") +
  labs(x = "PIT value", y = "Count",
       title = "PIT histogram (uniform = well-calibrated)") +
  theme_minimal(base_size = 10) +
  theme(plot.title = element_text(face = "bold", size = 11))

ggsave("outputs/figures/fig_supp_cpo_diagnostics.png",
       fig_cpo, width = 8, height = 4, dpi = 300, bg = "white")
ggsave("outputs/figures/fig_supp_pit_histogram.png",
       fig_pit, width = 6, height = 4, dpi = 300, bg = "white")
cat("  Saved: fig_supp_cpo_diagnostics.png, fig_supp_pit_histogram.png\n")


# =============================================================================
# 6. SPACE-TIME INTERACTION EFFECTS
# =============================================================================

cat("\n=== 6. Space-time interaction effects ===\n")

# Extract phi_it (space-time interaction)
st_effects <- tibble(
  jurisdiction = rep(jurisdictions, each = n_years),
  year = rep(years, times = n_jur),
  mean_st = m_ref$summary.random$id_spacetime$mean,
  sd_st = m_ref$summary.random$id_spacetime$sd,
  q025_st = m_ref$summary.random$id_spacetime$`0.025quant`,
  q975_st = m_ref$summary.random$id_spacetime$`0.975quant`,
  rr_st = exp(mean_st),
  # Flag significant deviations from expected
  significant = (q025_st > 0) | (q975_st < 0)
)

cat("  Significant space-time interactions:\n")
st_effects %>%
  filter(significant) %>%
  select(jurisdiction, year, rr_st, q025_st, q975_st) %>%
  mutate(across(where(is.numeric), ~round(., 3))) %>%
  arrange(desc(abs(rr_st - 1))) %>%
  print(n = 20)

# Heatmap of space-time interaction RR
jur_order <- c("VIC", "NSW", "WA", "TAS", "QLD", "SA", "ACT", "NT")

fig_st <- st_effects %>%
  mutate(jurisdiction = factor(jurisdiction, levels = rev(jur_order))) %>%
  ggplot(aes(x = year, y = jurisdiction, fill = mean_st)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  geom_point(data = . %>% filter(significant),
             shape = 8, size = 1.5, colour = "black") +
  scale_fill_gradient2(
    low = "#2166AC", mid = "white", high = "#B2182B",
    midpoint = 0, name = "log(RR)\ninteraction",
    limits = c(-max(abs(st_effects$mean_st)), max(abs(st_effects$mean_st)))
  ) +
  scale_x_continuous(breaks = 2010:2024) +
  labs(
    title = "Space-time interaction effects (phi_it)",
    subtitle = "Asterisks (*) indicate 95% CrI excludes zero",
    x = "Year", y = NULL
  ) +
  theme_minimal(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
    axis.text.y = element_text(face = "bold"),
    panel.grid = element_blank()
  )

ggsave("outputs/figures/fig_supp_spacetime_interaction.png",
       fig_st, width = 10, height = 4, dpi = 300, bg = "white")
cat("  Saved: fig_supp_spacetime_interaction.png\n")


# =============================================================================
# 7. ALTERNATIVE INTERACTION STRUCTURES
# =============================================================================

cat("\n=== 7. Alternative interaction structures ===\n")

# Type I (already fitted): IID x IID (current best model)
# Type II: Structured space (ICAR) x IID time
# Type III: IID space x Structured time (RW1)
# Type IV: Structured space (ICAR) x Structured time (RW1)

# For Type II-IV, we need the Kronecker product approach
# INLA supports this via the group= and control.group= arguments

cat("  Type II: ICAR x IID ...\n")
m_type2 <- tryCatch({
  inla(
    y ~ 1 + mic_who + log_notif_rate +
      f(id_space, model = "bym2", graph = graph_file,
        hyper = list(
          prec = list(prior = "pc.prec", param = c(1, 0.01)),
          phi = list(prior = "pc", param = c(0.5, 0.5))
        )) +
      f(id_time, model = "rw1",
        hyper = list(prec = list(prior = "pc.prec", param = c(0.5, 0.01)))) +
      f(id_spacetime, model = "iid",
        group = model_data$id_space,
        control.group = list(model = "besag", graph = graph_file),
        hyper = list(prec = list(prior = "pc.prec", param = c(0.5, 0.01)))),
    family = "poisson",
    data = model_data,
    E = E,
    control.compute = list(dic = TRUE, waic = TRUE),
    control.predictor = list(compute = TRUE)
  )
}, error = function(e) { cat("  FAILED:", e$message, "\n"); NULL })

cat("  Type III: IID x RW1 ...\n")
# For Type III, use time as main effect with spatial group
model_data$id_time_st <- model_data$id_time
model_data$id_space_group <- model_data$id_space

m_type3 <- tryCatch({
  inla(
    y ~ 1 + mic_who + log_notif_rate +
      f(id_space, model = "bym2", graph = graph_file,
        hyper = list(
          prec = list(prior = "pc.prec", param = c(1, 0.01)),
          phi = list(prior = "pc", param = c(0.5, 0.5))
        )) +
      f(id_time, model = "rw1",
        hyper = list(prec = list(prior = "pc.prec", param = c(0.5, 0.01)))) +
      f(id_time_st, model = "iid",
        group = id_space_group,
        control.group = list(model = "iid"),
        hyper = list(prec = list(prior = "pc.prec", param = c(0.5, 0.01)))),
    family = "poisson",
    data = model_data,
    E = E,
    control.compute = list(dic = TRUE, waic = TRUE),
    control.predictor = list(compute = TRUE)
  )
}, error = function(e) { cat("  FAILED:", e$message, "\n"); NULL })

cat("  Type IV: ICAR x RW1 ...\n")
m_type4 <- tryCatch({
  inla(
    y ~ 1 + mic_who + log_notif_rate +
      f(id_space, model = "bym2", graph = graph_file,
        hyper = list(
          prec = list(prior = "pc.prec", param = c(1, 0.01)),
          phi = list(prior = "pc", param = c(0.5, 0.5))
        )) +
      f(id_time, model = "rw1",
        hyper = list(prec = list(prior = "pc.prec", param = c(0.5, 0.01)))) +
      f(id_time_st, model = "iid",
        group = id_space_group,
        control.group = list(model = "besag", graph = graph_file),
        hyper = list(prec = list(prior = "pc.prec", param = c(0.5, 0.01)))),
    family = "poisson",
    data = model_data,
    E = E,
    control.compute = list(dic = TRUE, waic = TRUE),
    control.predictor = list(compute = TRUE)
  )
}, error = function(e) { cat("  FAILED:", e$message, "\n"); NULL })

# Compare all interaction types
interaction_comparison <- tibble(
  type = character(),
  description = character(),
  waic = numeric(),
  dic = numeric(),
  p_waic = numeric()
)

# Type I (from reference model)
interaction_comparison <- bind_rows(interaction_comparison,
  tibble(type = "Type I", description = "IID x IID",
         waic = m_ref$waic$waic, dic = m_ref$dic$dic,
         p_waic = m_ref$waic$p.eff))

if (!is.null(m_type2)) {
  interaction_comparison <- bind_rows(interaction_comparison,
    tibble(type = "Type II", description = "IID x ICAR",
           waic = m_type2$waic$waic, dic = m_type2$dic$dic,
           p_waic = m_type2$waic$p.eff))
}
if (!is.null(m_type3)) {
  interaction_comparison <- bind_rows(interaction_comparison,
    tibble(type = "Type III", description = "IID(space) x IID(time) grouped",
           waic = m_type3$waic$waic, dic = m_type3$dic$dic,
           p_waic = m_type3$waic$p.eff))
}
if (!is.null(m_type4)) {
  interaction_comparison <- bind_rows(interaction_comparison,
    tibble(type = "Type IV", description = "IID x ICAR grouped",
           waic = m_type4$waic$waic, dic = m_type4$dic$dic,
           p_waic = m_type4$waic$p.eff))
}

interaction_comparison <- interaction_comparison %>%
  mutate(delta_waic = waic - min(waic)) %>%
  arrange(waic)

cat("\n  Interaction type comparison:\n")
interaction_comparison %>%
  mutate(across(where(is.numeric), ~round(., 2))) %>%
  print()

write_csv(interaction_comparison, "outputs/tables/interaction_type_comparison.csv")
cat("  Saved: outputs/tables/interaction_type_comparison.csv\n")


# =============================================================================
# 8. POOLED SMALL-JURISDICTION SENSITIVITY
# =============================================================================

cat("\n=== 8. Pooled small-jurisdiction sensitivity ===\n")

# Merge ACT + TAS + NT into "Other" and refit with 6 spatial units
# New adjacency: Other borders NSW, QLD, SA, WA, VIC (union of ACT/TAS/NT borders)

# Recode jurisdictions
panel_pooled <- panel %>%
  mutate(
    jurisdiction_pooled = case_when(
      jurisdiction %in% c("ACT", "NT", "TAS") ~ "Other",
      TRUE ~ jurisdiction
    )
  ) %>%
  group_by(year, jurisdiction_pooled) %>%
  summarise(
    isolates_tested = sum(isolates_tested),
    ceftriaxone_ds_n = sum(ceftriaxone_ds_n),
    ceftriaxone_ds_pct = ceftriaxone_ds_n / isolates_tested * 100,
    nndss_notifications = sum(nndss_notifications),
    erp = sum(erp),
    notification_rate = nndss_notifications / erp * 100000,
    national_ceftriaxone_ds_pct = first(national_ceftriaxone_ds_pct),
    .groups = "drop"
  ) %>%
  mutate(
    expected_ds = isolates_tested * national_ceftriaxone_ds_pct / 100,
    expected_ds = pmax(expected_ds, 0.01),
    mic_who = as.integer(year >= 2022),
    log_notif_rate = log(notification_rate + 1)
  )

# Assign IDs
pooled_jur <- sort(unique(panel_pooled$jurisdiction_pooled))
n_pooled <- length(pooled_jur)

panel_pooled <- panel_pooled %>%
  mutate(
    id_space = match(jurisdiction_pooled, pooled_jur),
    id_time = year - min(year) + 1,
    id_spacetime = (id_space - 1) * n_years + id_time
  )

# Build adjacency matrix for pooled jurisdictions
# NSW, Other, QLD, SA, VIC, WA
# Other = ACT+NT+TAS: borders NSW (ACT), QLD (NT), SA (NT), WA (NT), VIC (TAS/ACT)
pooled_adj <- matrix(0, nrow = n_pooled, ncol = n_pooled)
rownames(pooled_adj) <- colnames(pooled_adj) <- pooled_jur

# Define connections
# NSW: Other, QLD, SA, VIC
pooled_adj["NSW", "Other"] <- pooled_adj["Other", "NSW"] <- 1
pooled_adj["NSW", "QLD"] <- pooled_adj["QLD", "NSW"] <- 1
pooled_adj["NSW", "SA"] <- pooled_adj["SA", "NSW"] <- 1
pooled_adj["NSW", "VIC"] <- pooled_adj["VIC", "NSW"] <- 1
# Other: NSW, QLD, SA, WA, VIC
pooled_adj["Other", "QLD"] <- pooled_adj["QLD", "Other"] <- 1
pooled_adj["Other", "SA"] <- pooled_adj["SA", "Other"] <- 1
pooled_adj["Other", "WA"] <- pooled_adj["WA", "Other"] <- 1
pooled_adj["Other", "VIC"] <- pooled_adj["VIC", "Other"] <- 1
# QLD: NSW, Other, SA, NT(->Other already)
pooled_adj["QLD", "SA"] <- pooled_adj["SA", "QLD"] <- 1
# SA: NSW, Other, QLD, VIC, WA
pooled_adj["SA", "VIC"] <- pooled_adj["VIC", "SA"] <- 1
pooled_adj["SA", "WA"] <- pooled_adj["WA", "SA"] <- 1
# WA: Other, SA, NT(->Other already)

# Write pooled graph file
graph_pooled <- "data/spatial/aus_states_pooled.graph"
con <- file(graph_pooled, "w")
writeLines(as.character(n_pooled), con)
for (i in 1:n_pooled) {
  neighbours <- which(pooled_adj[i, ] == 1)
  writeLines(paste(i, length(neighbours), paste(neighbours, collapse = " ")), con)
}
close(con)

cat("  Pooled jurisdictions:", paste(pooled_jur, collapse = ", "), "\n")
cat("  Fitting pooled model...\n")

m_pooled <- tryCatch({
  inla(
    ceftriaxone_ds_n ~ 1 + mic_who + log_notif_rate +
      f(id_space, model = "bym2", graph = graph_pooled,
        hyper = list(
          prec = list(prior = "pc.prec", param = c(1, 0.01)),
          phi = list(prior = "pc", param = c(0.5, 0.5))
        )) +
      f(id_time, model = "rw1",
        hyper = list(prec = list(prior = "pc.prec", param = c(0.5, 0.01)))) +
      f(id_spacetime, model = "iid",
        hyper = list(prec = list(prior = "pc.prec", param = c(0.5, 0.01)))),
    family = "poisson",
    data = panel_pooled,
    E = expected_ds,
    control.compute = list(dic = TRUE, waic = TRUE),
    control.predictor = list(compute = TRUE)
  )
}, error = function(e) { cat("  FAILED:", e$message, "\n"); NULL })

if (!is.null(m_pooled)) {
  pooled_spatial <- tibble(
    jurisdiction = pooled_jur,
    rr = exp(m_pooled$summary.random$id_space$mean[1:n_pooled]),
    rr_lower = exp(m_pooled$summary.random$id_space$`0.025quant`[1:n_pooled]),
    rr_upper = exp(m_pooled$summary.random$id_space$`0.975quant`[1:n_pooled]),
    model = "Pooled (6 units)"
  )

  # Compare with original 8-jurisdiction model
  original_spatial <- tibble(
    jurisdiction = jurisdictions,
    rr = exp(m_ref$summary.random$id_space$mean[1:n_jur]),
    rr_lower = exp(m_ref$summary.random$id_space$`0.025quant`[1:n_jur]),
    rr_upper = exp(m_ref$summary.random$id_space$`0.975quant`[1:n_jur]),
    model = "Original (8 units)"
  )

  pooled_comparison <- bind_rows(original_spatial, pooled_spatial)

  cat("\n  Comparison of spatial RRs:\n")
  cat("  Original (8 units):\n")
  original_spatial %>%
    mutate(across(where(is.numeric), ~round(., 3))) %>%
    arrange(desc(rr)) %>%
    print()

  cat("\n  Pooled (6 units, ACT+NT+TAS -> Other):\n")
  pooled_spatial %>%
    mutate(across(where(is.numeric), ~round(., 3))) %>%
    arrange(desc(rr)) %>%
    print()

  cat("\n  Pooled WAIC:", round(m_pooled$waic$waic, 1), "\n")

  write_csv(pooled_comparison, "outputs/tables/pooled_jurisdiction_sensitivity.csv")
  cat("  Saved: outputs/tables/pooled_jurisdiction_sensitivity.csv\n")
}


# =============================================================================
# SUMMARY
# =============================================================================

cat("\n")
cat("=" %>% strrep(70), "\n")
cat("=== Sensitivity analyses and validation complete ===\n")
cat("=" %>% strrep(70), "\n")
cat("\nOutput files:\n")
cat("  Tables:\n")
cat("    outputs/tables/data_validation.csv\n")
cat("    outputs/tables/sensitivity_prior.csv\n")
cat("    outputs/tables/exceedance_probabilities.csv\n")
cat("    outputs/tables/variance_decomposition.csv\n")
cat("    outputs/tables/interaction_type_comparison.csv\n")
cat("    outputs/tables/pooled_jurisdiction_sensitivity.csv\n")
cat("  Figures:\n")
cat("    outputs/figures/fig_supp_cpo_diagnostics.png\n")
cat("    outputs/figures/fig_supp_pit_histogram.png\n")
cat("    outputs/figures/fig_supp_spacetime_interaction.png\n")
