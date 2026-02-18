###############################################################################
# 03_panel_construction.R
# Build unified panel dataset: jurisdiction x year
#
# Merges:
#   - AGSP resistance data (ceftriaxone DS, azithromycin R, ciprofloxacin R)
#   - NNDSS notification counts
#   - ABS Estimated Resident Population
#   - Derived variables (rates, expected counts)
#
# Output: data/processed/panel_jurisdiction_year.csv
#         data/processed/panel_summary.txt
###############################################################################

library(tidyverse)

# =============================================================================
# 1. LOAD DATA SOURCES
# =============================================================================

cat("=== Loading data sources ===\n")

# AGSP resistance data
agsp <- read_csv("data/raw/agsp/agsp_resistance_by_jurisdiction.csv",
                 show_col_types = FALSE)
cat("  AGSP resistance:", nrow(agsp), "rows\n")

# AGSP national summary
agsp_national <- read_csv("data/raw/agsp/agsp_national_summary.csv",
                          show_col_types = FALSE)

# NNDSS notifications
nndss <- read_csv("data/raw/nndss/nndss_gonorrhoea_notifications.csv",
                  show_col_types = FALSE) %>%
  filter(jurisdiction != "Australia")
cat("  NNDSS notifications:", nrow(nndss), "rows\n")

# ABS ERP
erp <- read_csv("data/raw/abs/abs_erp_by_state.csv",
                show_col_types = FALSE) %>%
  filter(jurisdiction != "Australia")
cat("  ABS ERP:", nrow(erp), "rows\n")

# Adjacency matrix
adj_matrix <- read_csv("data/spatial/adjacency_matrix.csv",
                       show_col_types = FALSE)

# =============================================================================
# 2. CONSTRUCT PANEL
# =============================================================================

cat("\n=== Constructing panel dataset ===\n")

# Start with AGSP resistance data as the backbone
panel <- agsp %>%
  select(year, jurisdiction, isolates_tested,
         ceftriaxone_ds_pct, ceftriaxone_ds_n, mic_threshold,
         azithromycin_r_pct, azithromycin_r_n,
         ciprofloxacin_r_pct, ciprofloxacin_r_n)

# Merge notifications (prefer AGSP-reported notifications; fill from NNDSS)
panel <- panel %>%
  left_join(
    nndss %>% select(year, jurisdiction, nndss_notifications = notifications),
    by = c("year", "jurisdiction")
  )

# Merge ERP
panel <- panel %>%
  left_join(
    erp %>% select(year, jurisdiction, erp),
    by = c("year", "jurisdiction")
  )

# =============================================================================
# 3. DERIVED VARIABLES
# =============================================================================

cat("=== Calculating derived variables ===\n")

panel <- panel %>%
  mutate(
    # Notification rate per 100,000 population
    notification_rate = nndss_notifications / erp * 100000,

    # Isolate testing proportion (% of notifications that were cultured)
    testing_proportion = isolates_tested / nndss_notifications * 100,

    # National ceftriaxone DS rate for that year (for expected count calculation)
    # Join from national summary
    year_key = year
  )

# Add national average resistance rates for expected count calculation
national_rates <- agsp_national %>%
  select(year,
         national_ceftriaxone_ds_pct = ceftriaxone_ds_pct,
         national_azithromycin_r_pct = azithromycin_r_pct,
         national_ciprofloxacin_r_pct = ciprofloxacin_r_pct)

panel <- panel %>%
  left_join(national_rates, by = "year") %>%
  select(-year_key)

# Calculate expected counts (E_it) for BYM model
# E_it = isolates_tested_it * national_resistance_rate_t
panel <- panel %>%
  mutate(
    # Expected ceftriaxone DS count (for Poisson model)
    expected_ceftriaxone_ds = isolates_tested * national_ceftriaxone_ds_pct / 100,

    # Expected azithromycin R count
    expected_azithromycin_r = isolates_tested * national_azithromycin_r_pct / 100,

    # Standardised incidence ratio (SIR) = observed / expected
    sir_ceftriaxone = ceftriaxone_ds_n / expected_ceftriaxone_ds,
    sir_azithromycin = azithromycin_r_n / expected_azithromycin_r,

    # Time index (for temporal trend in BYM model)
    time_index = year - min(year) + 1,

    # Jurisdiction numeric ID (for spatial model)
    jurisdiction_id = as.integer(factor(jurisdiction,
                                       levels = c("ACT", "NSW", "NT", "QLD",
                                                   "SA", "TAS", "VIC", "WA")))
  )

# Replace Inf/NaN from zero expected counts
panel <- panel %>%
  mutate(
    sir_ceftriaxone = if_else(is.finite(sir_ceftriaxone), sir_ceftriaxone, NA_real_),
    sir_azithromycin = if_else(is.finite(sir_azithromycin), sir_azithromycin, NA_real_)
  )

# =============================================================================
# 4. SUMMARY STATISTICS
# =============================================================================

cat("\n=== Panel dataset summary ===\n")
cat("Dimensions:", nrow(panel), "rows x", ncol(panel), "columns\n")
cat("Years:", min(panel$year), "-", max(panel$year), "\n")
cat("Jurisdictions:", n_distinct(panel$jurisdiction), "\n")

cat("\nVariable summary:\n")
panel %>%
  summarise(
    across(c(isolates_tested, nndss_notifications, erp, notification_rate,
             ceftriaxone_ds_pct, azithromycin_r_pct, ciprofloxacin_r_pct),
           list(min = ~min(., na.rm = TRUE),
                median = ~median(., na.rm = TRUE),
                max = ~max(., na.rm = TRUE)),
           .names = "{.col}__{.fn}")
  ) %>%
  pivot_longer(everything(),
               names_to = c("variable", "stat"),
               names_sep = "__") %>%
  pivot_wider(names_from = stat, values_from = value) %>%
  mutate(across(where(is.numeric), ~round(., 2))) %>%
  print(n = 20)

cat("\nNotification rates by jurisdiction (2024):\n")
panel %>%
  filter(year == 2024) %>%
  select(jurisdiction, nndss_notifications, erp, notification_rate) %>%
  mutate(notification_rate = round(notification_rate, 1)) %>%
  arrange(desc(notification_rate)) %>%
  print()

cat("\nCeftriaxone DS by jurisdiction (most recent 3 years):\n")
panel %>%
  filter(year >= 2022) %>%
  select(year, jurisdiction, isolates_tested, ceftriaxone_ds_pct, mic_threshold) %>%
  pivot_wider(names_from = year,
              values_from = c(ceftriaxone_ds_pct, isolates_tested),
              names_glue = "{year}_{.value}") %>%
  print()

# =============================================================================
# 5. SAVE
# =============================================================================

dir.create("data/processed", showWarnings = FALSE, recursive = TRUE)
write_csv(panel, "data/processed/panel_jurisdiction_year.csv")
cat("\nSaved: data/processed/panel_jurisdiction_year.csv\n")

# Save summary to text file
sink("data/processed/panel_summary.txt")
cat("Panel Dataset Summary\n")
cat("=====================\n")
cat("Generated:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")
cat("Dimensions:", nrow(panel), "rows x", ncol(panel), "columns\n")
cat("Years:", min(panel$year), "-", max(panel$year), "\n")
cat("Jurisdictions:", paste(sort(unique(panel$jurisdiction)), collapse = ", "), "\n\n")

cat("Variables:\n")
cat(paste(names(panel), collapse = "\n"), "\n\n")

cat("National totals by year:\n")
panel %>%
  group_by(year) %>%
  summarise(
    total_isolates = sum(isolates_tested),
    total_notifications = sum(nndss_notifications),
    mean_rate = round(mean(notification_rate, na.rm = TRUE), 1),
    .groups = "drop"
  ) %>%
  as.data.frame() %>%
  print()

cat("\nCeftriaxone DS MIC threshold note:\n")
cat("  2010-2021: MIC >= 0.06 mg/L\n")
cat("  2022-2024: MIC >= 0.125 mg/L (WHO criterion)\n")
sink()

cat("Saved: data/processed/panel_summary.txt\n")
cat("\n=== Panel construction complete ===\n")
