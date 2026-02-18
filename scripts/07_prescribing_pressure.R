###############################################################################
# 07_prescribing_pressure.R
# Association between PBS antibacterial prescribing pressure and ceftriaxone
# decreased susceptibility (DS) in Neisseria gonorrhoeae
#
# Data source: AIHW PBS/RPBS prescriptions, ATC Level 2
#   "Antibacterials for systemic use" (J01) by state/territory, monthly
#   Historical file: May 2002 – Jan 2015
#   Monthly file:    Jan 2015 – Dec 2025
#
# Analyses:
#   1. Extract and aggregate J01 scripts per ERP by jurisdiction and year
#   2. Descriptive: prescribing trends, jurisdiction comparison
#   3. BYM2 model with prescribing covariate (contemporaneous)
#   4. BYM2 models with 1-year and 2-year lagged prescribing
#   5. Sensitivity: azithromycin resistance as outcome
#   6. Comparison of prescribing in high- vs low-resistance jurisdictions
#
# Notes:
#   - PBS data are at ATC Level 2 (J01 total antibacterials), NOT individual
#     drugs. Azithromycin, ciprofloxacin, ceftriaxone are not separately
#     available. This is acknowledged as a key limitation.
#   - Azithromycin is largely absent from PBS (dispensed via hospital/sexual
#     health clinic supply), so J01 represents broader prescribing ecology.
#   - Ceftriaxone IV is almost entirely hospital-administered and does not
#     appear in PBS community dispensing data.
#   - Values are "Scripts per ERP" (prescriptions per estimated resident
#     population), already population-adjusted.
#
# Output:
#   data/processed/pbs_j01_by_jurisdiction_year.csv
#   outputs/tables/prescribing_pressure_models.csv
#   outputs/tables/prescribing_descriptive.csv
#   outputs/figures/fig_pbs_j01_trends.png
#   outputs/figures/fig_supp_prescribing_lagged.png
###############################################################################

library(tidyverse)
library(readxl)
library(INLA)
library(patchwork)

# =============================================================================
# 0. LOAD BASE DATA
# =============================================================================

cat("=== Loading base data ===\n")

panel <- read_csv("data/processed/panel_jurisdiction_year.csv",
                  show_col_types = FALSE)
graph_file <- "data/spatial/aus_states.graph"

jurisdictions <- c("ACT", "NSW", "NT", "QLD", "SA", "TAS", "VIC", "WA")
n_jur <- length(jurisdictions)
years <- sort(unique(panel$year))
n_years <- length(years)

dir.create("outputs/tables", showWarnings = FALSE, recursive = TRUE)
dir.create("outputs/figures", showWarnings = FALSE, recursive = TRUE)

# =============================================================================
# 1. EXTRACT PBS J01 DATA
# =============================================================================

cat("\n=== 1. Extracting PBS J01 antibacterial prescribing data ===\n")

# Function to extract J01 from an AIHW PBS ATC2 Excel file
extract_j01 <- function(filepath, label) {
  cat(sprintf("  Reading %s ...\n", label))

  d <- suppressMessages(
    read_excel(filepath, sheet = "Table 2", .name_repair = "minimal")
  )

  # First data row contains column headers
  header_row <- d[1, ]
  col_names <- c("state", "type", "age_group", "value",
                 as.character(unlist(header_row[5:ncol(d)])))
  names(d) <- col_names
  d <- d[-1, ]  # drop header row

  # Filter to J01 Antibacterials, Total age group, Scripts per ERP
  j01 <- d %>%
    filter(grepl("Antibacterial", type, ignore.case = TRUE),
           age_group == "Total",
           value == "Scripts per ERP")

  cat(sprintf("    Found %d state rows for J01 Total Scripts/ERP\n", nrow(j01)))

  # Pivot to long format
  month_cols <- col_names[5:length(col_names)]

  j01_long <- j01 %>%
    select(state, all_of(month_cols)) %>%
    pivot_longer(cols = -state, names_to = "month_str", values_to = "scripts_per_erp") %>%
    mutate(
      scripts_per_erp = as.numeric(scripts_per_erp),
      # Parse month: format is "MMM-YYYY" e.g. "JAN-2015"
      date = lubridate::my(month_str),
      year = lubridate::year(date),
      month = lubridate::month(date),
      jurisdiction = state
    ) %>%
    filter(!is.na(scripts_per_erp))

  cat(sprintf("    Date range: %s to %s\n",
              format(min(j01_long$date), "%b %Y"),
              format(max(j01_long$date), "%b %Y")))

  return(j01_long)
}

# Extract from both files
j01_historical <- extract_j01(
  "data/raw/pbs/AIHW-HWE-098-PBS-ATC2-prescriptions-historical-data.xlsx",
  "Historical (2002-2015)"
)

j01_monthly <- extract_j01(
  "data/raw/pbs/AIHW-HWE-098-PBS-ATC2-prescriptions-monthly-data.xlsx",
  "Monthly (2015-2025)"
)

# Combine, removing overlap (Jan 2015 appears in both)
j01_all <- bind_rows(
  j01_historical %>% filter(date < as.Date("2015-01-01")),
  j01_monthly
) %>%
  arrange(jurisdiction, date)

cat(sprintf("\n  Combined dataset: %d monthly observations\n", nrow(j01_all)))
cat(sprintf("  Date range: %s to %s\n",
            format(min(j01_all$date), "%b %Y"),
            format(max(j01_all$date), "%b %Y")))

# Aggregate to annual: sum monthly scripts per ERP to get annual scripts per ERP
j01_annual <- j01_all %>%
  filter(year >= 2010, year <= 2024) %>%
  group_by(jurisdiction, year) %>%
  summarise(
    j01_scripts_per_erp = sum(scripts_per_erp, na.rm = TRUE),
    n_months = n(),
    .groups = "drop"
  ) %>%
  # Only keep complete years (12 months)
  filter(n_months == 12)

cat(sprintf("  Annual aggregates: %d jurisdiction-years (complete years only)\n",
            nrow(j01_annual)))

# Check coverage
cat("\n  Year coverage by jurisdiction:\n")
j01_annual %>%
  group_by(jurisdiction) %>%
  summarise(years = paste(range(year), collapse = "-"), n = n()) %>%
  print()

# Save
write_csv(j01_annual, "data/processed/pbs_j01_by_jurisdiction_year.csv")
cat("  Saved: data/processed/pbs_j01_by_jurisdiction_year.csv\n")


# =============================================================================
# 2. DESCRIPTIVE ANALYSIS
# =============================================================================

cat("\n=== 2. Descriptive prescribing analysis ===\n")

# Merge with panel
panel_pbs <- panel %>%
  left_join(j01_annual %>% select(jurisdiction, year, j01_scripts_per_erp),
            by = c("jurisdiction", "year"))

# Descriptive summary by jurisdiction
desc_summary <- panel_pbs %>%
  filter(!is.na(j01_scripts_per_erp)) %>%
  group_by(jurisdiction) %>%
  summarise(
    years_available = n(),
    mean_j01_scripts = mean(j01_scripts_per_erp),
    sd_j01_scripts = sd(j01_scripts_per_erp),
    min_j01_scripts = min(j01_scripts_per_erp),
    max_j01_scripts = max(j01_scripts_per_erp),
    trend_pct_change = (last(j01_scripts_per_erp) - first(j01_scripts_per_erp)) /
                        first(j01_scripts_per_erp) * 100,
    mean_ceftriaxone_ds_pct = mean(ceftriaxone_ds_pct),
    mean_notification_rate = mean(notification_rate),
    .groups = "drop"
  ) %>%
  arrange(desc(mean_j01_scripts))

cat("\n  J01 prescribing summary by jurisdiction:\n")
print(desc_summary %>% select(jurisdiction, mean_j01_scripts, sd_j01_scripts,
                               trend_pct_change, mean_ceftriaxone_ds_pct))

write_csv(desc_summary, "outputs/tables/prescribing_descriptive.csv")
cat("  Saved: outputs/tables/prescribing_descriptive.csv\n")

# Spearman correlation: jurisdiction-level mean J01 vs mean DS%
cor_test <- cor.test(desc_summary$mean_j01_scripts,
                     desc_summary$mean_ceftriaxone_ds_pct,
                     method = "spearman")
cat(sprintf("\n  Jurisdiction-level correlation (J01 vs DS%%): rho=%.3f, p=%.3f\n",
            cor_test$estimate, cor_test$p.value))

# ---- Prescribing trend figure ----
cat("\n  Generating prescribing trend figure...\n")

p_trends <- panel_pbs %>%
  filter(!is.na(j01_scripts_per_erp)) %>%
  ggplot(aes(x = year, y = j01_scripts_per_erp, colour = jurisdiction)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.5) +
  scale_colour_brewer(palette = "Set2") +
  labs(x = "Year",
       y = "J01 antibacterial scripts per capita (annual)",
       colour = "Jurisdiction",
       title = "Community antibacterial prescribing (PBS J01) by jurisdiction") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom",
        panel.grid.minor = element_blank())

# National trend
p_national <- panel_pbs %>%
  filter(!is.na(j01_scripts_per_erp)) %>%
  group_by(year) %>%
  summarise(
    mean_j01 = mean(j01_scripts_per_erp),
    se_j01 = sd(j01_scripts_per_erp) / sqrt(n()),
    .groups = "drop"
  ) %>%
  ggplot(aes(x = year, y = mean_j01)) +
  geom_ribbon(aes(ymin = mean_j01 - 1.96 * se_j01,
                  ymax = mean_j01 + 1.96 * se_j01),
              alpha = 0.2, fill = "steelblue") +
  geom_line(linewidth = 1, colour = "steelblue") +
  geom_point(size = 2, colour = "steelblue") +
  labs(x = "Year",
       y = "Mean J01 scripts per capita",
       title = "National mean antibacterial prescribing trend") +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank())

p_combined <- p_trends / p_national + plot_layout(heights = c(2, 1))

ggsave("outputs/figures/fig_pbs_j01_trends.png", p_combined,
       width = 8, height = 8, dpi = 300, bg = "white")
cat("  Saved: outputs/figures/fig_pbs_j01_trends.png\n")


# =============================================================================
# 3. BYM2 MODELS WITH PRESCRIBING COVARIATE
# =============================================================================

cat("\n=== 3. Fitting BYM2 models with prescribing pressure ===\n")

# Prepare model data (same structure as script 12)
model_data <- panel_pbs %>%
  filter(!is.na(j01_scripts_per_erp)) %>%
  arrange(jurisdiction_id, year) %>%
  mutate(
    y = ceftriaxone_ds_n,
    E = pmax(expected_ceftriaxone_ds, 0.01),
    id_space = jurisdiction_id,
    id_time = time_index,
    id_spacetime = (jurisdiction_id - 1) * n_years + time_index,
    mic_who = as.integer(year >= 2022),
    log_notif_rate = log(notification_rate + 1),
    # Standardise prescribing for comparable coefficient
    z_j01_scripts = scale(j01_scripts_per_erp)[, 1]
  )

# Create lagged prescribing variables
model_data <- model_data %>%
  group_by(jurisdiction) %>%
  arrange(year) %>%
  mutate(
    z_j01_lag1 = dplyr::lag(z_j01_scripts, 1),
    z_j01_lag2 = dplyr::lag(z_j01_scripts, 2)
  ) %>%
  ungroup()

cat(sprintf("  Model data: %d rows (after PBS merge)\n", nrow(model_data)))
cat(sprintf("  Lag-1 available: %d rows\n", sum(!is.na(model_data$z_j01_lag1))))
cat(sprintf("  Lag-2 available: %d rows\n", sum(!is.na(model_data$z_j01_lag2))))

# Base BYM2 random effects (same as M6 reference model)
base_random <- paste0(
  "f(id_space, model='bym2', graph='", graph_file, "',",
  "  hyper=list(prec=list(prior='pc.prec', param=c(1, 0.01)),",
  "             phi=list(prior='pc', param=c(0.5, 0.5)))) + ",
  "f(id_time, model='rw1',",
  "  hyper=list(prec=list(prior='pc.prec', param=c(0.5, 0.01)))) + ",
  "f(id_spacetime, model='iid',",
  "  hyper=list(prec=list(prior='pc.prec', param=c(0.5, 0.01))))"
)

# Define models
prescribing_models <- list(
  "M6 reference (no PBS)" = list(
    formula = "y ~ 1 + mic_who + log_notif_rate",
    data_filter = TRUE  # use all rows
  ),
  "M6 + J01 (contemporaneous)" = list(
    formula = "y ~ 1 + mic_who + log_notif_rate + z_j01_scripts",
    data_filter = TRUE
  ),
  "M6 + J01 (lag 1 year)" = list(
    formula = "y ~ 1 + mic_who + log_notif_rate + z_j01_lag1",
    data_filter = quote(!is.na(z_j01_lag1))
  ),
  "M6 + J01 (lag 2 years)" = list(
    formula = "y ~ 1 + mic_who + log_notif_rate + z_j01_lag2",
    data_filter = quote(!is.na(z_j01_lag2))
  ),
  "M6 + J01 (contemp + lag1)" = list(
    formula = "y ~ 1 + mic_who + log_notif_rate + z_j01_scripts + z_j01_lag1",
    data_filter = quote(!is.na(z_j01_lag1))
  )
)

results_list <- list()

for (model_name in names(prescribing_models)) {
  cat(sprintf("  Fitting: %s ...", model_name))

  spec <- prescribing_models[[model_name]]
  formula_str <- paste(spec$formula, "+", base_random)
  formula_obj <- as.formula(formula_str)

  # Apply data filter
  if (is.logical(spec$data_filter)) {
    fit_data <- model_data
  } else {
    fit_data <- model_data %>% filter(!!spec$data_filter)
  }

  m <- tryCatch(
    inla(formula_obj,
         family = "poisson",
         data = fit_data,
         E = E,
         control.compute = list(dic = TRUE, waic = TRUE),
         control.predictor = list(compute = TRUE),
         verbose = FALSE),
    error = function(e) { cat(sprintf(" FAILED: %s\n", e$message)); return(NULL) }
  )

  if (!is.null(m)) {
    fixed <- m$summary.fixed
    n_obs <- nrow(fit_data)

    result <- tibble(
      model = model_name,
      waic = m$waic$waic,
      dic = m$dic$dic,
      n_obs = n_obs
    )

    # Extract prescribing covariate effects
    pbs_covs <- grep("j01", rownames(fixed), value = TRUE)
    for (cov in pbs_covs) {
      beta <- fixed[cov, ]
      result[[paste0("beta_", cov)]] <- beta$mean
      result[[paste0("lower_", cov)]] <- beta$`0.025quant`
      result[[paste0("upper_", cov)]] <- beta$`0.975quant`
      cat(sprintf(" %s: beta=%.3f [%.3f, %.3f]",
                  cov, beta$mean, beta$`0.025quant`, beta$`0.975quant`))
    }

    # Extract phi (spatial fraction)
    hyper_names <- names(m$summary.hyperpar$mean)
    phi_idx <- grep("Phi", hyper_names)
    if (length(phi_idx) > 0) {
      result$phi <- m$summary.hyperpar$mean[phi_idx]
    }

    results_list[[model_name]] <- result
    cat(sprintf(" WAIC=%.1f\n", m$waic$waic))
  }
}

# Compile results
results_df <- bind_rows(results_list)
cat("\n  === Model comparison ===\n")
print(results_df %>% select(model, waic, dic, n_obs))

# ---- Fair WAIC comparison on matched subsets ----
# WAIC is not comparable across different sample sizes. Re-fit reference model
# on the same subsets used for lagged models.
cat("\n  --- Fair WAIC comparison (matched subsets) ---\n")

matched_subsets <- list(
  "n=112 (lag-1 subset)" = quote(!is.na(z_j01_lag1)),
  "n=104 (lag-2 subset)" = quote(!is.na(z_j01_lag2))
)

matched_results <- list()
for (subset_name in names(matched_subsets)) {
  cat(sprintf("  Fitting M6 reference on %s ...", subset_name))
  fit_data <- model_data %>% filter(!!matched_subsets[[subset_name]])

  formula_obj <- as.formula(paste("y ~ 1 + mic_who + log_notif_rate +", base_random))
  m <- tryCatch(
    inla(formula_obj,
         family = "poisson",
         data = fit_data,
         E = E,
         control.compute = list(dic = TRUE, waic = TRUE),
         control.predictor = list(compute = TRUE),
         verbose = FALSE),
    error = function(e) { cat(" FAILED\n"); return(NULL) }
  )
  if (!is.null(m)) {
    matched_results[[subset_name]] <- tibble(
      model = paste("M6 reference", subset_name),
      waic = m$waic$waic,
      dic = m$dic$dic,
      n_obs = nrow(fit_data)
    )
    cat(sprintf(" WAIC=%.1f (n=%d)\n", m$waic$waic, nrow(fit_data)))
  }
}

matched_df <- bind_rows(matched_results)
results_df <- bind_rows(results_df, matched_df)

cat("\n  === FAIR WAIC COMPARISONS ===\n")
cat("  Lag-1 comparison (n=112):\n")
ref_112 <- matched_df$waic[matched_df$n_obs == 112]
lag1_waic <- results_df$waic[results_df$model == "M6 + J01 (lag 1 year)"]
if (length(ref_112) > 0 && length(lag1_waic) > 0) {
  cat(sprintf("    Reference: %.1f, + J01 lag-1: %.1f, ΔWAIC=%.1f\n",
              ref_112, lag1_waic, ref_112 - lag1_waic))
}

cat("  Lag-2 comparison (n=104):\n")
ref_104 <- matched_df$waic[matched_df$n_obs == 104]
lag2_waic <- results_df$waic[results_df$model == "M6 + J01 (lag 2 years)"]
if (length(ref_104) > 0 && length(lag2_waic) > 0) {
  cat(sprintf("    Reference: %.1f, + J01 lag-2: %.1f, ΔWAIC=%.1f\n",
              ref_104, lag2_waic, ref_104 - lag2_waic))
}

write_csv(results_df, "outputs/tables/prescribing_pressure_models.csv")
cat("  Saved: outputs/tables/prescribing_pressure_models.csv\n")


# =============================================================================
# 4. SENSITIVITY: AZITHROMYCIN RESISTANCE AS OUTCOME
# =============================================================================

cat("\n=== 4. Sensitivity: J01 prescribing vs azithromycin resistance ===\n")

# Prepare azithromycin model data
azi_data <- panel_pbs %>%
  filter(!is.na(j01_scripts_per_erp)) %>%
  arrange(jurisdiction_id, year) %>%
  mutate(
    y = azithromycin_r_n,
    E = pmax(expected_azithromycin_r, 0.01),
    id_space = jurisdiction_id,
    id_time = time_index,
    id_spacetime = (jurisdiction_id - 1) * n_years + time_index,
    log_notif_rate = log(notification_rate + 1),
    z_j01_scripts = scale(j01_scripts_per_erp)[, 1]
  ) %>%
  group_by(jurisdiction) %>%
  arrange(year) %>%
  mutate(
    z_j01_lag1 = dplyr::lag(z_j01_scripts, 1),
    z_j01_lag2 = dplyr::lag(z_j01_scripts, 2)
  ) %>%
  ungroup()

azi_models <- list(
  "Azi: reference" = list(
    formula = "y ~ 1 + log_notif_rate",
    data_filter = TRUE
  ),
  "Azi: + J01 (contemporaneous)" = list(
    formula = "y ~ 1 + log_notif_rate + z_j01_scripts",
    data_filter = TRUE
  ),
  "Azi: + J01 (lag 1 year)" = list(
    formula = "y ~ 1 + log_notif_rate + z_j01_lag1",
    data_filter = quote(!is.na(z_j01_lag1))
  )
)

azi_results <- list()

for (model_name in names(azi_models)) {
  cat(sprintf("  Fitting: %s ...", model_name))

  spec <- azi_models[[model_name]]
  formula_str <- paste(spec$formula, "+", base_random)
  formula_obj <- as.formula(formula_str)

  if (is.logical(spec$data_filter)) {
    fit_data <- azi_data
  } else {
    fit_data <- azi_data %>% filter(!!spec$data_filter)
  }

  m <- tryCatch(
    inla(formula_obj,
         family = "poisson",
         data = fit_data,
         E = E,
         control.compute = list(dic = TRUE, waic = TRUE),
         control.predictor = list(compute = TRUE),
         verbose = FALSE),
    error = function(e) { cat(sprintf(" FAILED: %s\n", e$message)); return(NULL) }
  )

  if (!is.null(m)) {
    fixed <- m$summary.fixed
    result <- tibble(
      model = model_name,
      waic = m$waic$waic,
      dic = m$dic$dic,
      n_obs = nrow(fit_data)
    )

    pbs_covs <- grep("j01", rownames(fixed), value = TRUE)
    for (cov in pbs_covs) {
      beta <- fixed[cov, ]
      result[[paste0("beta_", cov)]] <- beta$mean
      result[[paste0("lower_", cov)]] <- beta$`0.025quant`
      result[[paste0("upper_", cov)]] <- beta$`0.975quant`
      cat(sprintf(" %s: beta=%.3f [%.3f, %.3f]",
                  cov, beta$mean, beta$`0.025quant`, beta$`0.975quant`))
    }

    azi_results[[model_name]] <- result
    cat(sprintf(" WAIC=%.1f\n", m$waic$waic))
  }
}

azi_results_df <- bind_rows(azi_results)
cat("\n  === Azithromycin model comparison ===\n")
print(azi_results_df %>% select(model, waic, dic, n_obs))

# Append to main results
all_results <- bind_rows(results_df, azi_results_df)
write_csv(all_results, "outputs/tables/prescribing_pressure_models.csv")
cat("  Updated: outputs/tables/prescribing_pressure_models.csv\n")


# =============================================================================
# 5. HIGH vs LOW RESISTANCE JURISDICTION COMPARISON
# =============================================================================

cat("\n=== 5. Prescribing in high- vs low-resistance jurisdictions ===\n")

# Classify jurisdictions based on BYM2 spatial RR > 1
high_rr <- c("VIC", "NSW")  # RR > 1 from Phase 3 results
low_rr <- setdiff(jurisdictions, high_rr)

comparison <- panel_pbs %>%
  filter(!is.na(j01_scripts_per_erp)) %>%
  mutate(resistance_group = if_else(jurisdiction %in% high_rr,
                                     "High RR (VIC, NSW)",
                                     "Low RR (other)")) %>%
  group_by(resistance_group, year) %>%
  summarise(
    mean_j01 = mean(j01_scripts_per_erp),
    sd_j01 = sd(j01_scripts_per_erp),
    mean_ds_pct = mean(ceftriaxone_ds_pct),
    .groups = "drop"
  )

cat("\n  Mean J01 prescribing by resistance group:\n")
comparison %>%
  group_by(resistance_group) %>%
  summarise(
    overall_mean_j01 = mean(mean_j01),
    overall_sd_j01 = sd(mean_j01),
    overall_mean_ds = mean(mean_ds_pct)
  ) %>%
  print()

# Wilcoxon test: J01 prescribing in high vs low RR jurisdictions
high_data <- panel_pbs %>%
  filter(!is.na(j01_scripts_per_erp), jurisdiction %in% high_rr) %>%
  pull(j01_scripts_per_erp)
low_data <- panel_pbs %>%
  filter(!is.na(j01_scripts_per_erp), jurisdiction %in% low_rr) %>%
  pull(j01_scripts_per_erp)

wilcox_test <- wilcox.test(high_data, low_data)
cat(sprintf("\n  Wilcoxon test (high vs low RR): W=%.0f, p=%.4f\n",
            wilcox_test$statistic, wilcox_test$p.value))
cat(sprintf("    High RR mean: %.4f, Low RR mean: %.4f\n",
            mean(high_data), mean(low_data)))


# =============================================================================
# 6. LAGGED EFFECT VISUALISATION
# =============================================================================

cat("\n=== 6. Generating lagged effect figure ===\n")

# Extract betas from results for forest-style plot
lag_effects <- all_results %>%
  filter(grepl("J01|j01", model)) %>%
  select(model, starts_with("beta_z"), starts_with("lower_z"), starts_with("upper_z")) %>%
  # Reshape: each row = one covariate effect
  pivot_longer(cols = -model,
               names_to = c(".value", "covariate"),
               names_pattern = "(beta|lower|upper)_(.+)") %>%
  filter(!is.na(beta)) %>%
  mutate(
    outcome = if_else(grepl("^Azi", model), "Azithromycin R", "Ceftriaxone DS"),
    lag_label = case_when(
      covariate == "z_j01_scripts" ~ "Contemporaneous",
      covariate == "z_j01_lag1" ~ "1-year lag",
      covariate == "z_j01_lag2" ~ "2-year lag",
      TRUE ~ covariate
    )
  )

if (nrow(lag_effects) > 0) {
  p_forest <- lag_effects %>%
    ggplot(aes(x = beta, y = lag_label, colour = outcome)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_pointrange(aes(xmin = lower, xmax = upper),
                    position = position_dodge(width = 0.4),
                    size = 0.6) +
    scale_colour_manual(values = c("Ceftriaxone DS" = "#D73027",
                                    "Azithromycin R" = "#4575B4")) +
    labs(x = "Coefficient (standardised J01 scripts per capita)",
         y = "",
         colour = "Outcome",
         title = "Association between J01 prescribing and AMR") +
    theme_minimal(base_size = 11) +
    theme(legend.position = "bottom",
          panel.grid.minor = element_blank())

  # Scatter: jurisdiction-level prescribing vs DS%
  p_scatter <- panel_pbs %>%
    filter(!is.na(j01_scripts_per_erp)) %>%
    group_by(jurisdiction) %>%
    summarise(
      mean_j01 = mean(j01_scripts_per_erp),
      mean_ds = mean(ceftriaxone_ds_pct),
      .groups = "drop"
    ) %>%
    ggplot(aes(x = mean_j01, y = mean_ds, label = jurisdiction)) +
    geom_point(size = 3, colour = "steelblue") +
    geom_text(vjust = -0.8, size = 3) +
    geom_smooth(method = "lm", se = TRUE, colour = "grey50",
                linewidth = 0.5, linetype = "dashed") +
    labs(x = "Mean J01 scripts per capita",
         y = "Mean ceftriaxone DS (%)",
         title = "Jurisdiction-level: prescribing vs resistance") +
    theme_minimal(base_size = 11) +
    theme(panel.grid.minor = element_blank())

  p_lag_combined <- p_forest | p_scatter
  ggsave("outputs/figures/fig_supp_prescribing_lagged.png", p_lag_combined,
         width = 12, height = 5, dpi = 300, bg = "white")
  cat("  Saved: outputs/figures/fig_supp_prescribing_lagged.png\n")
} else {
  cat("  No valid prescribing effects to plot.\n")
}


# =============================================================================
# 7. SUMMARY
# =============================================================================

cat("\n=== SUMMARY ===\n")
cat("  PBS J01 antibacterial prescribing data extracted and merged.\n")
cat("  Five BYM2 models fitted for ceftriaxone DS outcome.\n")
cat("  Three BYM2 models fitted for azithromycin R outcome.\n")
cat("  High vs low resistance jurisdiction comparison completed.\n")

cat("\n  Key limitation: PBS data are total J01 antibacterials (ATC Level 2),\n")
cat("  not individual drugs. Azithromycin and ceftriaxone are largely dispensed\n")
cat("  outside the PBS (hospital/sexual health clinic supply), so the J01 measure\n")
cat("  reflects broader community antibiotic prescribing ecology rather than\n")
cat("  gonorrhoea-specific treatment pressure.\n")

cat("\n=== Done ===\n")
