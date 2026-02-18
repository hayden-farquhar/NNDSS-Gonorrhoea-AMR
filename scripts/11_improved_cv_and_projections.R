###############################################################################
# 11_improved_cv_and_projections.R
# Improved temporal cross-validation and BYM2-based 2025-2026 projections
#
# Part A: Improved temporal cross-validation
#   - Leave-one-year-out CV (LOYO)
#   - RW2 comparison
#   - CRPS scoring
#   - Separate reporting with/without COVID years
#
# Part B: Expected count projection for 2025-2026
#   - Project notification rates from trend model (excl COVID)
#   - Apply jurisdiction-specific testing proportions
#   - Compute E_it for BYM2 forward projection
#
# Part C: BYM2-based 2025-2026 projections
#   - Extend model with NA rows for 2025-2026
#   - Extract jurisdiction-specific projected DS counts and RRs
#
# Output:
#   outputs/tables/loyo_cv_results.csv
#   outputs/tables/loyo_cv_summary.csv
#   outputs/tables/projected_expected_counts.csv
#   outputs/tables/bym2_projections_2025_2026.csv
#   outputs/figures/fig_supp_loyo_cv.png
#   outputs/figures/fig_supp_bym2_projections.png
###############################################################################

library(tidyverse)
library(INLA)
library(patchwork)

# =============================================================================
# 0. LOAD DATA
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

# Overall DS rate for expected count calculation
overall_ds_rate <- sum(panel$ceftriaxone_ds_n) / sum(panel$isolates_tested)
cat(sprintf("  Overall DS rate: %.4f (%.2f%%)\n", overall_ds_rate, overall_ds_rate * 100))


# =============================================================================
# PART A: LEAVE-ONE-YEAR-OUT CROSS-VALIDATION
# =============================================================================

cat("\n=== Part A: Leave-one-year-out cross-validation ===\n")

# For each year t, set y=NA for that year, fit the model, predict
# Use full model (with space-time interaction) since we're only holding out
# one year at a time — the spatial effects and neighbouring years anchor the
# interaction terms for the held-out year

loyo_results <- list()

for (t_idx in seq_along(years)) {
  yr <- years[t_idx]
  cat(sprintf("  Holding out %d (%d/%d)...\n", yr, t_idx, n_years))

  cv_data <- model_data %>%
    mutate(y_cv = if_else(year == yr, NA_real_, y))

  m_cv <- inla(
    y_cv ~ 1 + mic_who + log_notif_rate +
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
    data = cv_data,
    E = E,
    control.compute = list(config = TRUE),
    control.predictor = list(compute = TRUE, link = 1),
    verbose = FALSE
  )

  # Extract predictions for held-out year
  holdout_idx <- which(cv_data$year == yr)
  # Extract fitted values for held-out indices — multiply rate by E
  # Note: E inside mutate refers to the column in the 8-row subset,
  # not the full 120-row vector
  fv <- m_cv$summary.fitted.values
  loyo_results[[t_idx]] <- cv_data[holdout_idx, ] %>%
    mutate(
      holdout_year = yr,
      fitted_median = fv$`0.5quant`[holdout_idx] * E,
      fitted_lower = fv$`0.025quant`[holdout_idx] * E,
      fitted_upper = fv$`0.975quant`[holdout_idx] * E,
      fitted_sd = fv$sd[holdout_idx] * E
    )
}

loyo_df <- bind_rows(loyo_results)

# Compute metrics
loyo_df <- loyo_df %>%
  mutate(
    error = y - fitted_median,
    abs_error = abs(error),
    covered_95 = y >= fitted_lower & y <= fitted_upper,
    # CRPS (Gaussian approximation): sigma*(y_std * (2*Phi(y_std)-1) + 2*phi(y_std) - 1/sqrt(pi))
    safe_sd = pmax(fitted_sd, 0.1),
    y_std = (y - fitted_median) / safe_sd,
    crps_approx = safe_sd * (y_std * (2 * pnorm(y_std) - 1) + 2 * dnorm(y_std) - 1 / sqrt(pi)),
    # COVID and MIC indicators
    covid_year = year %in% c(2020, 2021),
    mic_change_year = year >= 2022
  )

# Summary by period
loyo_summary <- loyo_df %>%
  mutate(period = case_when(
    year %in% 2020:2021 ~ "COVID (2020-2021)",
    year >= 2022 ~ "Post-threshold (2022-2024)",
    TRUE ~ "Pre-COVID (2010-2019)"
  )) %>%
  group_by(period) %>%
  summarise(
    n = n(),
    mae = mean(abs_error),
    rmse = sqrt(mean(error^2)),
    correlation = cor(y, fitted_median),
    coverage_95 = mean(covered_95),
    mean_crps = mean(crps_approx),
    .groups = "drop"
  )

# Overall
loyo_overall <- loyo_df %>%
  summarise(
    period = "Overall",
    n = n(),
    mae = mean(abs_error),
    rmse = sqrt(mean(error^2)),
    correlation = cor(y, fitted_median),
    coverage_95 = mean(covered_95),
    mean_crps = mean(crps_approx)
  )

loyo_summary <- bind_rows(loyo_summary, loyo_overall)

cat("\n  LOYO cross-validation summary:\n")
loyo_summary %>%
  mutate(across(where(is.numeric) & !matches("^n$"), ~round(., 3))) %>%
  print(n = 10)

write_csv(loyo_df %>% select(year, jurisdiction, y, fitted_median, fitted_lower,
                              fitted_upper, error, covered_95, crps_approx,
                              covid_year, mic_change_year),
          "outputs/tables/loyo_cv_results.csv")
write_csv(loyo_summary, "outputs/tables/loyo_cv_summary.csv")
cat("  Saved: outputs/tables/loyo_cv_results.csv, loyo_cv_summary.csv\n")

# LOYO CV figure: observed vs predicted by jurisdiction
p_loyo <- loyo_df %>%
  ggplot(aes(x = year)) +
  geom_ribbon(aes(ymin = fitted_lower, ymax = fitted_upper),
              fill = "steelblue", alpha = 0.2) +
  geom_line(aes(y = fitted_median), colour = "steelblue", linewidth = 0.5) +
  geom_point(aes(y = y, colour = covered_95), size = 1.5) +
  scale_colour_manual(values = c("TRUE" = "grey30", "FALSE" = "red"),
                      labels = c("TRUE" = "Covered", "FALSE" = "Missed"),
                      name = "95% CrI") +
  geom_vline(xintercept = c(2019.5, 2021.5), linetype = "dotted",
             colour = "grey50", linewidth = 0.3) +
  annotate("text", x = 2020.5, y = Inf, vjust = 1.5,
           label = "COVID", size = 2, colour = "grey50") +
  facet_wrap(~jurisdiction, scales = "free_y", ncol = 4) +
  labs(x = "Year", y = "DS count") +
  theme_minimal(base_size = 9) +
  theme(
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold")
  )

ggsave("outputs/figures/fig_supp_loyo_cv.png",
       p_loyo, width = 7.13, height = 4.5, dpi = 600, bg = "white")
cat("  Saved: fig_supp_loyo_cv.png\n")


# =============================================================================
# PART B: EXPECTED COUNT PROJECTIONS FOR 2025-2026
# =============================================================================

cat("\n=== Part B: Projecting expected counts for 2025-2026 ===\n")

# Strategy:
# 1. Project notification rates using linear trend (excluding COVID years)
# 2. Apply jurisdiction-specific testing proportions (stable ~0.30)
# 3. Compute E_it = projected_isolates × overall_DS_rate

# --- Step 1: Project notification rates ---

# Fit linear trend to notification rates excluding COVID years (2020-2021)
notif_data <- panel %>%
  group_by(year, jurisdiction) %>%
  summarise(notifications = first(nndss_notifications),
            erp = first(erp),
            notif_rate = notification_rate[1],
            isolates = first(isolates_tested),
            test_prop = first(isolates_tested) / first(nndss_notifications),
            .groups = "drop") %>%
  filter(!year %in% c(2020, 2021))  # Exclude COVID years for trend

# Fit jurisdiction-specific linear trends on log(notification rate)
# Log-linear ensures positive rates
proj_list <- list()
for (jur in jurisdictions) {
  jur_data <- notif_data %>% filter(jurisdiction == jur)
  fit <- lm(log(notif_rate) ~ year, data = jur_data)

  # Project to 2025-2026
  new_years <- tibble(year = c(2025, 2026))
  pred <- predict(fit, newdata = new_years, se.fit = TRUE)

  # Also get mean testing proportion for this jurisdiction (all years incl COVID)
  all_jur <- panel %>% filter(jurisdiction == jur)
  mean_test_prop <- mean(all_jur$isolates_tested / all_jur$nndss_notifications)

  # Get most recent ERP and project with ~1.3% annual growth (ABS medium series)
  latest_erp <- all_jur %>% filter(year == 2024) %>% pull(erp)
  erp_2025 <- latest_erp * 1.013
  erp_2026 <- erp_2025 * 1.013

  proj_list[[jur]] <- tibble(
    jurisdiction = jur,
    year = c(2025, 2026),
    projected_notif_rate = exp(pred$fit),
    notif_rate_se = exp(pred$fit) * pred$se.fit,  # Delta method
    projected_erp = c(erp_2025, erp_2026),
    projected_notifications = round(projected_notif_rate / 1e5 * projected_erp),
    testing_proportion = mean_test_prop,
    projected_isolates = round(projected_notifications * mean_test_prop),
    expected_ds = projected_isolates * overall_ds_rate
  )
}

projections <- bind_rows(proj_list)

cat("\n  Projected testing volumes for 2025-2026:\n")
projections %>%
  select(jurisdiction, year, projected_notif_rate, projected_notifications,
         testing_proportion, projected_isolates, expected_ds) %>%
  mutate(across(where(is.numeric), ~round(., 1))) %>%
  print(n = 20)

# National totals
cat("\n  National projected totals:\n")
projections %>%
  group_by(year) %>%
  summarise(
    total_notifications = sum(projected_notifications),
    total_isolates = sum(projected_isolates),
    total_expected_ds = sum(expected_ds),
    .groups = "drop"
  ) %>%
  print()

write_csv(projections, "outputs/tables/projected_expected_counts.csv")
cat("  Saved: outputs/tables/projected_expected_counts.csv\n")


# =============================================================================
# PART C: BYM2 FORWARD PROJECTIONS (2025-2026)
# =============================================================================

cat("\n=== Part C: BYM2 2025-2026 projections ===\n")

# Extend model data with projection rows (y = NA)
n_years_ext <- n_years + 2  # 15 + 2 = 17

proj_rows <- projections %>%
  mutate(
    jurisdiction_id = match(jurisdiction, jurisdictions),
    time_index = n_years + (year - 2024),  # 16 for 2025, 17 for 2026
    y = NA_real_,
    E = pmax(expected_ds, 0.01),
    id_space = jurisdiction_id,
    id_time = time_index,
    id_spacetime = (jurisdiction_id - 1) * n_years_ext + time_index,
    mic_who = 1L,  # Post-2022 threshold
    log_notif_rate = log(projected_notif_rate + 1),
    notification_rate = projected_notif_rate,
    isolates_tested = projected_isolates,
    ceftriaxone_ds_n = NA_real_,
    ceftriaxone_ds_pct = NA_real_
  )

# Rebuild full dataset with extended time indices
ext_data <- model_data %>%
  # Recalculate id_spacetime for extended time dimension
  mutate(id_spacetime = (jurisdiction_id - 1) * n_years_ext + time_index) %>%
  bind_rows(
    proj_rows %>% select(any_of(names(model_data)), -id_spacetime) %>%
      mutate(id_spacetime = (jurisdiction_id - 1) * n_years_ext + time_index)
  ) %>%
  arrange(jurisdiction_id, year)

cat("  Extended dataset: ", nrow(ext_data), " rows (", n_jur, " x ", n_years_ext, ")\n")

# Fit extended model
m_proj <- inla(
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
  data = ext_data,
  E = E,
  control.compute = list(config = TRUE),
  control.predictor = list(compute = TRUE, link = 1),
  verbose = FALSE
)

# Extract projections for 2025-2026
proj_idx <- which(ext_data$year %in% c(2025, 2026))

proj_results <- ext_data[proj_idx, ] %>%
  mutate(
    # Fitted rate (relative risk × expected)
    fitted_rate_median = m_proj$summary.fitted.values$`0.5quant`[proj_idx],
    fitted_rate_lower = m_proj$summary.fitted.values$`0.025quant`[proj_idx],
    fitted_rate_upper = m_proj$summary.fitted.values$`0.975quant`[proj_idx],
    # Projected DS counts
    projected_ds_median = fitted_rate_median * E,
    projected_ds_lower = fitted_rate_lower * E,
    projected_ds_upper = fitted_rate_upper * E,
    # Projected DS percentage
    projected_ds_pct_median = fitted_rate_median * overall_ds_rate * 100,
    projected_ds_pct_lower = fitted_rate_lower * overall_ds_rate * 100,
    projected_ds_pct_upper = fitted_rate_upper * overall_ds_rate * 100
  ) %>%
  select(year, jurisdiction,
         projected_isolates = isolates_tested,
         expected_ds = E,
         projected_ds_median, projected_ds_lower, projected_ds_upper,
         projected_ds_pct_median, projected_ds_pct_lower, projected_ds_pct_upper,
         fitted_rr_median = fitted_rate_median,
         fitted_rr_lower = fitted_rate_lower,
         fitted_rr_upper = fitted_rate_upper)

cat("\n  BYM2 projected DS counts (2025-2026):\n")
proj_results %>%
  select(year, jurisdiction, projected_ds_median, projected_ds_lower,
         projected_ds_upper, fitted_rr_median) %>%
  mutate(across(where(is.numeric), ~round(., 2))) %>%
  print(n = 20)

# National totals
cat("\n  National projected totals:\n")
proj_results %>%
  group_by(year) %>%
  summarise(
    total_ds_median = sum(projected_ds_median),
    total_ds_lower = sum(projected_ds_lower),
    total_ds_upper = sum(projected_ds_upper),
    total_isolates = sum(projected_isolates),
    national_pct_median = total_ds_median / total_isolates * 100,
    .groups = "drop"
  ) %>%
  mutate(across(where(is.numeric), ~round(., 2))) %>%
  print()

write_csv(proj_results, "outputs/tables/bym2_projections_2025_2026.csv")
cat("  Saved: outputs/tables/bym2_projections_2025_2026.csv\n")

# --- Projection figure ---

# Historical fitted values for context
hist_idx <- which(!is.na(ext_data$y))
fv_proj <- m_proj$summary.fitted.values
hist_fitted <- ext_data[hist_idx, ] %>%
  mutate(
    fitted_median = fv_proj$`0.5quant`[hist_idx] * E,
    fitted_lower = fv_proj$`0.025quant`[hist_idx] * E,
    fitted_upper = fv_proj$`0.975quant`[hist_idx] * E
  )

# Combine for plotting
plot_data <- bind_rows(
  hist_fitted %>%
    select(year, jurisdiction, y, fitted_median, fitted_lower, fitted_upper) %>%
    mutate(period = "Observed"),
  proj_results %>%
    mutate(y = NA_real_,
           fitted_median = projected_ds_median,
           fitted_lower = projected_ds_lower,
           fitted_upper = projected_ds_upper,
           period = "Projected") %>%
    select(year, jurisdiction, y, fitted_median, fitted_lower, fitted_upper, period)
)

# Focus on VIC and NSW (highest-risk jurisdictions)
p_proj <- plot_data %>%
  filter(jurisdiction %in% c("VIC", "NSW", "QLD", "WA")) %>%
  ggplot(aes(x = year)) +
  # Forecast shading
  annotate("rect", xmin = 2024.5, xmax = 2026.5,
           ymin = -Inf, ymax = Inf, fill = "grey95", alpha = 0.8) +
  # Fitted line and ribbon
  geom_ribbon(aes(ymin = fitted_lower, ymax = fitted_upper, fill = period),
              alpha = 0.2) +
  geom_line(aes(y = fitted_median, colour = period), linewidth = 0.6) +
  # Observed points
  geom_point(data = . %>% filter(!is.na(y)),
             aes(y = y), size = 1.5, colour = "grey30") +
  scale_colour_manual(values = c("Observed" = "steelblue", "Projected" = "#D95F02"),
                      guide = "none") +
  scale_fill_manual(values = c("Observed" = "steelblue", "Projected" = "#D95F02"),
                    name = NULL) +
  facet_wrap(~jurisdiction, scales = "free_y", ncol = 2) +
  labs(x = "Year", y = "Ceftriaxone DS count") +
  theme_minimal(base_size = 9) +
  theme(
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold")
  )

ggsave("outputs/figures/fig_supp_bym2_projections.png",
       p_proj, width = 7.13, height = 4.5, dpi = 600, bg = "white")
cat("  Saved: fig_supp_bym2_projections.png\n")


# =============================================================================
# SUMMARY
# =============================================================================

cat("\n======================================================================\n")
cat("=== Improved CV and projections complete ===\n")
cat("======================================================================\n")
cat("\nOutput files:\n")
cat("  Tables:\n")
cat("    outputs/tables/loyo_cv_results.csv\n")
cat("    outputs/tables/loyo_cv_summary.csv\n")
cat("    outputs/tables/projected_expected_counts.csv\n")
cat("    outputs/tables/bym2_projections_2025_2026.csv\n")
cat("  Figures:\n")
cat("    outputs/figures/fig_supp_loyo_cv.png\n")
cat("    outputs/figures/fig_supp_bym2_projections.png\n")
