###############################################################################
# 12_geographic_covariates.R
# Geographic covariate analyses for AMR gonorrhoea
#
# Seven analyses adding geographic/contextual depth to the BYM2 model:
#   1. SEIFA & remoteness as covariates
#   2. Syphilis co-circulation (Kirby Institute state-level rates)
#   3. Transport connectivity spatial weights (air passenger volumes)
#   4. International importation proxy (overseas arrivals by state)
#   5. STI testing intensity (AGSP isolates as proxy for lab coverage)
#   6. Indigenous population proportion as covariate
#   7. Spatial diffusion analysis (timing of DS emergence)
#
# Note: Some analyses use published aggregate data compiled in-script where
# programmatic download is not available. Sources are cited inline.
#
# Output:
#   data/processed/geographic_covariates.csv
#   outputs/tables/geographic_covariate_models.csv
#   outputs/tables/transport_adjacency_comparison.csv
#   outputs/tables/diffusion_analysis.csv
#   outputs/tables/covariate_correlation_matrix.csv
#   outputs/figures/fig_supp_covariate_forest.png
#   outputs/figures/fig_supp_transport_vs_geographic.png
#   outputs/figures/fig_supp_diffusion_plot.png
###############################################################################

library(tidyverse)
library(INLA)
library(patchwork)

# =============================================================================
# 0. LOAD BASE DATA
# =============================================================================

cat("=== Loading base data ===\n")

panel <- read_csv("data/processed/panel_jurisdiction_year.csv",
                  show_col_types = FALSE)
graph_file <- "data/spatial/aus_states.graph"
adj_csv <- read_csv("data/spatial/adjacency_matrix.csv", show_col_types = FALSE)

jurisdictions <- c("ACT", "NSW", "NT", "QLD", "SA", "TAS", "VIC", "WA")
n_jur <- length(jurisdictions)
years <- sort(unique(panel$year))
n_years <- length(years)

dir.create("outputs/tables", showWarnings = FALSE, recursive = TRUE)
dir.create("outputs/figures", showWarnings = FALSE, recursive = TRUE)


# =============================================================================
# 1. ASSEMBLE GEOGRAPHIC COVARIATES
# =============================================================================

cat("\n=== 1. Assembling geographic covariates ===\n")

# ---- 1a. SEIFA Index of Relative Socio-Economic Disadvantage (IRSD) ----
# Source: ABS 2033.0.55.001, Census 2021, state-level scores
# Higher score = less disadvantaged
cat("  1a. SEIFA IRSD by state...\n")
seifa <- tibble(
  jurisdiction = c("ACT", "NSW", "NT",  "QLD", "SA",  "TAS", "VIC", "WA"),
  seifa_irsd   = c(1116,  1001,  953,   992,   983,   948,   1010,  1015)
)

# ---- 1b. Remoteness: % population in major cities ----
# Source: ABS 3235.0, ERP by Remoteness Area, 2021
# Proportion of state population in "Major Cities of Australia" (RA1)
cat("  1b. Remoteness (% major city)...\n")
remoteness <- tibble(
  jurisdiction   = c("ACT", "NSW", "NT",  "QLD", "SA",  "TAS", "VIC", "WA"),
  pct_major_city = c(100,   73.1,  0,     62.6,  73.0,  0,     76.9,  79.0)
)

# ---- 1c. Syphilis notification rates by state ----
# Source: Kirby Institute surveillance data, state-level infectious syphilis
#         notification rates per 100,000, 2013-2022
# File: data/raw/syphilis/syphilis_rates_by_state.csv
cat("  1c. Syphilis rates (Kirby Institute, 2013-2022)...\n")
syphilis <- read_csv("data/raw/syphilis/syphilis_rates_by_state.csv",
                      show_col_types = FALSE) %>%
  rename(jurisdiction = state, syphilis_rate = rate_per_100k) %>%
  select(jurisdiction, year, syphilis_rate)
cat("    Loaded: ", nrow(syphilis), " rows (2013-2022)\n")

# ---- 1d. Domestic air passengers (transport connectivity proxy) ----
# Source: BITRE Airport Traffic Data, domestic passengers by airport, 2019
# (pre-COVID year for stable connectivity estimate)
# Using total domestic passengers at state capital airports as proxy for
# inter-state connectivity. Units: millions of domestic passengers/year.
cat("  1d. Domestic air passengers...\n")
air_passengers <- tibble(
  jurisdiction = c("ACT", "NSW", "NT",  "QLD", "SA",  "TAS", "VIC", "WA"),
  # Capital airport domestic passengers (millions, FY2019)
  # Source: BITRE Australian Domestic Aviation Activity, Table 1
  # ACT=Canberra, NSW=Sydney, NT=Darwin, QLD=Brisbane,
  # SA=Adelaide, TAS=Hobart, VIC=Melbourne, WA=Perth
  dom_pax_millions = c(3.2, 22.1, 1.8, 12.6, 4.5, 1.6, 18.5, 7.1)
)

# ---- 1e. International arrivals by state ----
# Source: ABS 3401.0 Overseas Arrivals and Departures
# Mean annual short-term visitor arrivals 2015-2019 (pre-COVID) by state
# of stay. Units: thousands.
cat("  1e. International arrivals...\n")
intl_arrivals <- tibble(
  jurisdiction = c("ACT", "NSW", "NT",  "QLD", "SA",  "TAS", "VIC", "WA"),
  # Mean annual short-term arrivals (thousands), 2015-2019
  intl_arrivals_k = c(50,  3650, 180, 2300, 450, 250, 2800, 900)
)

# ---- 1f. Indigenous population proportion ----
# Source: ABS 3238.0, ERP by Indigenous status, 2021
cat("  1f. Indigenous population proportion...\n")
indigenous <- tibble(
  jurisdiction = c("ACT", "NSW", "NT",   "QLD", "SA",  "TAS", "VIC", "WA"),
  pct_indigenous = c(2.0,  3.4,  26.3,   4.6,   2.4,   5.5,   1.0,   3.3)
)

# ---- 1g. AGSP testing coverage (isolates tested / notifications) ----
# Already in the panel data as testing_proportion
cat("  1g. Testing coverage (from panel data)...\n")

# ---- Merge all covariates ----
cat("  Merging all covariates with panel...\n")
geo_covariates <- panel %>%
  left_join(seifa, by = "jurisdiction") %>%
  left_join(remoteness, by = "jurisdiction") %>%
  left_join(syphilis, by = c("jurisdiction", "year")) %>%
  left_join(air_passengers, by = "jurisdiction") %>%
  left_join(intl_arrivals, by = "jurisdiction") %>%
  left_join(indigenous, by = "jurisdiction") %>%
  mutate(
    # Per-capita versions
    intl_arrivals_per_capita = intl_arrivals_k * 1000 / erp,
    dom_pax_per_capita = dom_pax_millions * 1e6 / erp,
    # Log transforms for skewed variables
    log_syphilis_rate = log(syphilis_rate + 1),
    log_intl_arrivals_pc = log(intl_arrivals_per_capita + 0.01),
    log_dom_pax_pc = log(dom_pax_per_capita + 0.01),
    # Standardised versions for comparable coefficients
    z_seifa = scale(seifa_irsd)[, 1],
    z_pct_major_city = scale(pct_major_city)[, 1],
    z_pct_indigenous = scale(pct_indigenous)[, 1],
    z_intl_arrivals_pc = scale(intl_arrivals_per_capita)[, 1],
    z_testing_prop = scale(testing_proportion)[, 1]
  )

write_csv(geo_covariates, "data/processed/geographic_covariates.csv")
cat("  Saved: data/processed/geographic_covariates.csv\n")

# Covariate correlation matrix (jurisdiction-level means)
jur_means <- geo_covariates %>%
  group_by(jurisdiction) %>%
  summarise(across(c(seifa_irsd, pct_major_city, pct_indigenous,
                     intl_arrivals_per_capita, dom_pax_per_capita,
                     testing_proportion, notification_rate),
                   ~mean(., na.rm = TRUE)),
            mean_syphilis = mean(syphilis_rate, na.rm = TRUE),
            mean_ds_pct = mean(ceftriaxone_ds_pct, na.rm = TRUE),
            .groups = "drop")

cor_mat <- jur_means %>%
  select(-jurisdiction) %>%
  cor(use = "pairwise.complete.obs", method = "spearman")

cat("\n  Jurisdiction-level Spearman correlations with mean DS%:\n")
cor_with_ds <- cor_mat[, "mean_ds_pct"]
sort(abs(cor_with_ds), decreasing = TRUE) %>%
  round(3) %>%
  print()

write_csv(as_tibble(cor_mat, rownames = "variable"),
          "outputs/tables/covariate_correlation_matrix.csv")
cat("  Saved: outputs/tables/covariate_correlation_matrix.csv\n")


# =============================================================================
# 2. BYM2 MODELS WITH GEOGRAPHIC COVARIATES
# =============================================================================

cat("\n=== 2. Fitting BYM2 models with geographic covariates ===\n")

# Build model data
model_data <- geo_covariates %>%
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

# Base formula components (same spatial/temporal structure as M6)
base_random <- paste0(
  "f(id_space, model='bym2', graph='", graph_file, "',",
  "  hyper=list(prec=list(prior='pc.prec', param=c(1, 0.01)),",
  "             phi=list(prior='pc', param=c(0.5, 0.5)))) + ",
  "f(id_time, model='rw1',",
  "  hyper=list(prec=list(prior='pc.prec', param=c(0.5, 0.01)))) + ",
  "f(id_spacetime, model='iid',",
  "  hyper=list(prec=list(prior='pc.prec', param=c(0.5, 0.01))))"
)

# Define covariate models to test
covariate_models <- list(
  "M6 (reference)" = "y ~ 1 + mic_who + log_notif_rate",
  "M6 + SEIFA" = "y ~ 1 + mic_who + log_notif_rate + z_seifa",
  "M6 + remoteness" = "y ~ 1 + mic_who + log_notif_rate + z_pct_major_city",
  "M6 + syphilis" = "y ~ 1 + mic_who + log_notif_rate + log_syphilis_rate",
  "M6 + intl arrivals" = "y ~ 1 + mic_who + log_notif_rate + z_intl_arrivals_pc",
  "M6 + testing" = "y ~ 1 + mic_who + log_notif_rate + z_testing_prop",
  "M6 + Indigenous %" = "y ~ 1 + mic_who + log_notif_rate + z_pct_indigenous",
  "M6 + intl + syphilis" = "y ~ 1 + mic_who + log_notif_rate + z_intl_arrivals_pc + log_syphilis_rate",
  "M6 + SEIFA + intl" = "y ~ 1 + mic_who + log_notif_rate + z_seifa + z_intl_arrivals_pc"
)

results_list <- list()

for (model_name in names(covariate_models)) {
  cat(sprintf("  Fitting: %s ...", model_name))

  formula_str <- paste(covariate_models[[model_name]], "+", base_random)
  formula_obj <- as.formula(formula_str)

  # Skip if syphilis covariate needed but years don't overlap
  has_syphilis <- grepl("syphilis", covariate_models[[model_name]])
  fit_data <- if (has_syphilis) {
    model_data %>% filter(!is.na(syphilis_rate))
  } else {
    model_data
  }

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
    # Extract fixed effects
    fixed <- m$summary.fixed
    n_obs <- nrow(fit_data)

    results_list[[model_name]] <- tibble(
      model = model_name,
      waic = m$waic$waic,
      dic = m$dic$dic,
      p_waic = m$waic$p.eff,
      n_obs = n_obs
    )

    # Print key covariate effect
    new_covariates <- setdiff(rownames(fixed), c("(Intercept)", "mic_who", "log_notif_rate"))
    if (length(new_covariates) > 0) {
      for (cov in new_covariates) {
        beta <- fixed[cov, ]
        cat(sprintf(" %s: beta=%.3f (%.3f to %.3f)",
                    cov, beta$mean, beta$`0.025quant`, beta$`0.975quant`))
        results_list[[model_name]][[paste0("beta_", cov)]] <- beta$mean
        results_list[[model_name]][[paste0("lower_", cov)]] <- beta$`0.025quant`
        results_list[[model_name]][[paste0("upper_", cov)]] <- beta$`0.975quant`
      }
    }
    cat(" done\n")
  }
}

model_comparison <- bind_rows(results_list) %>%
  arrange(waic)

cat("\n  Model comparison (sorted by WAIC):\n")
model_comparison %>%
  select(model, waic, dic, p_waic, n_obs) %>%
  mutate(across(where(is.numeric), ~round(., 1))) %>%
  print(n = 15)

write_csv(model_comparison, "outputs/tables/geographic_covariate_models.csv")
cat("  Saved: outputs/tables/geographic_covariate_models.csv\n")


# =============================================================================
# 3. TRANSPORT CONNECTIVITY SPATIAL WEIGHTS
# =============================================================================

cat("\n=== 3. Transport connectivity spatial weights ===\n")

# Build transport-weighted adjacency matrix
# Weight = sqrt(pax_i * pax_j) / max — proxy for inter-state connectivity
# This replaces binary geographic adjacency with a connectivity-based measure

pax <- air_passengers$dom_pax_millions
names(pax) <- air_passengers$jurisdiction

# Create connectivity matrix (all pairs connected, weighted by passenger flow)
transport_mat <- matrix(0, n_jur, n_jur,
                        dimnames = list(jurisdictions, jurisdictions))
for (i in 1:n_jur) {
  for (j in 1:n_jur) {
    if (i != j) {
      transport_mat[i, j] <- sqrt(pax[jurisdictions[i]] * pax[jurisdictions[j]])
    }
  }
}
# Normalise to 0-1
transport_mat <- transport_mat / max(transport_mat)

# Threshold: keep edges with weight > 0.15 (roughly top 60% of connections)
transport_binary <- (transport_mat > 0.15) * 1
diag(transport_binary) <- 0

cat("  Transport connectivity adjacency matrix:\n")
print(transport_binary)

cat("\n  vs Geographic adjacency matrix:\n")
geo_adj <- as.matrix(adj_csv[, -1])
rownames(geo_adj) <- adj_csv[[1]]
print(geo_adj[jurisdictions, jurisdictions])

# Write transport graph in INLA format
transport_graph_file <- "data/spatial/transport_connectivity.graph"
n <- n_jur
lines_out <- c(as.character(n))
for (i in 1:n) {
  neighbours <- which(transport_binary[i, ] > 0)
  lines_out <- c(lines_out,
                 paste(c(i, length(neighbours), neighbours), collapse = " "))
}
writeLines(lines_out, transport_graph_file)
cat("  Saved: ", transport_graph_file, "\n")

# Fit BYM2 with transport connectivity graph
cat("  Fitting BYM2 with transport connectivity graph...\n")
m_transport <- inla(
  y ~ 1 + mic_who + log_notif_rate +
    f(id_space, model = "bym2", graph = transport_graph_file,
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
  control.compute = list(dic = TRUE, waic = TRUE),
  control.predictor = list(compute = TRUE),
  verbose = FALSE
)

# Also fit with geographic adjacency for comparison (same as M6 reference)
m_geographic <- inla(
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
  control.compute = list(dic = TRUE, waic = TRUE),
  control.predictor = list(compute = TRUE),
  verbose = FALSE
)

# Compare spatial RRs
transport_rr <- tibble(
  jurisdiction = jurisdictions,
  rr_transport = exp(m_transport$summary.random$id_space$mean[1:n_jur]),
  rr_geographic = exp(m_geographic$summary.random$id_space$mean[1:n_jur])
)

# Compare phi (spatial structuring)
phi_transport <- m_transport$summary.hyperpar["Phi for id_space", "mean"]
phi_geographic <- m_geographic$summary.hyperpar["Phi for id_space", "mean"]

adj_comparison <- tibble(
  adjacency = c("Geographic (shared borders)", "Transport (air passengers)"),
  waic = c(m_geographic$waic$waic, m_transport$waic$waic),
  dic = c(m_geographic$dic$dic, m_transport$dic$dic),
  phi = c(phi_geographic, phi_transport)
)

cat("\n  Adjacency matrix comparison:\n")
adj_comparison %>%
  mutate(across(where(is.numeric), ~round(., 2))) %>%
  print()

cat("\n  Spatial RR comparison:\n")
transport_rr %>%
  mutate(across(where(is.numeric), ~round(., 3))) %>%
  print(n = 10)

write_csv(bind_rows(
  adj_comparison,
  transport_rr %>% pivot_longer(-jurisdiction,
                                names_to = "adjacency", values_to = "rr") %>%
    mutate(adjacency = recode(adjacency,
                              rr_transport = "Transport",
                              rr_geographic = "Geographic"))
), "outputs/tables/transport_adjacency_comparison.csv")
cat("  Saved: outputs/tables/transport_adjacency_comparison.csv\n")


# =============================================================================
# 4. SPATIAL DIFFUSION ANALYSIS
# =============================================================================

cat("\n=== 4. Spatial diffusion analysis ===\n")

# When did each jurisdiction first exceed key DS thresholds?
thresholds <- c(1, 2, 3, 5)

diffusion <- panel %>%
  group_by(jurisdiction) %>%
  summarise(
    first_year_gt1 = min(year[ceftriaxone_ds_pct > 1], na.rm = TRUE),
    first_year_gt2 = min(year[ceftriaxone_ds_pct > 2], na.rm = TRUE),
    first_year_gt3 = min(year[ceftriaxone_ds_pct > 3], na.rm = TRUE),
    first_year_gt5 = min(year[ceftriaxone_ds_pct > 5], na.rm = TRUE),
    peak_year = year[which.max(ceftriaxone_ds_pct)],
    peak_pct = max(ceftriaxone_ds_pct),
    .groups = "drop"
  ) %>%
  # Handle Inf (threshold never exceeded)
  mutate(across(starts_with("first_year"), ~if_else(is.infinite(.), NA_real_, .)))

# Add geographic context
diffusion <- diffusion %>%
  left_join(remoteness, by = "jurisdiction") %>%
  left_join(intl_arrivals, by = "jurisdiction") %>%
  left_join(air_passengers, by = "jurisdiction") %>%
  left_join(indigenous, by = "jurisdiction")

cat("\n  Threshold exceedance timing:\n")
diffusion %>%
  select(jurisdiction, first_year_gt1, first_year_gt2, first_year_gt3,
         first_year_gt5, peak_year, peak_pct) %>%
  print(n = 10)

# Test: does first exceedance correlate with connectivity/urbanisation?
cat("\n  Correlation of first exceedance (>2%) with geographic factors:\n")
diffusion_complete <- diffusion %>% filter(!is.na(first_year_gt2))
if (nrow(diffusion_complete) >= 5) {
  cor_tests <- list(
    "International arrivals" = cor.test(diffusion_complete$first_year_gt2,
                                         diffusion_complete$intl_arrivals_k,
                                         method = "spearman"),
    "Domestic passengers" = cor.test(diffusion_complete$first_year_gt2,
                                      diffusion_complete$dom_pax_millions,
                                      method = "spearman"),
    "% major city" = cor.test(diffusion_complete$first_year_gt2,
                               diffusion_complete$pct_major_city,
                               method = "spearman"),
    "% Indigenous" = cor.test(diffusion_complete$first_year_gt2,
                               diffusion_complete$pct_indigenous,
                               method = "spearman")
  )
  for (name in names(cor_tests)) {
    ct <- cor_tests[[name]]
    cat(sprintf("    %s: rho=%.3f, p=%.3f\n", name, ct$estimate, ct$p.value))
  }
} else {
  cat("    Insufficient jurisdictions exceeded >2% threshold\n")
}

# Diffusion sequence: order of peak DS by jurisdiction
cat("\n  Peak DS% sequence (earliest to latest):\n")
diffusion %>%
  arrange(peak_year) %>%
  select(jurisdiction, peak_year, peak_pct, pct_major_city, intl_arrivals_k) %>%
  print(n = 10)

write_csv(diffusion, "outputs/tables/diffusion_analysis.csv")
cat("  Saved: outputs/tables/diffusion_analysis.csv\n")


# =============================================================================
# 5. FIGURES
# =============================================================================

cat("\n=== 5. Generating figures ===\n")

# ---- Figure: Covariate effects forest plot ----
# Extract beta coefficients from single-covariate models

covariate_effects <- list()
single_models <- covariate_models[grepl("^M6 \\+", names(covariate_models)) &
                                    !grepl("\\+.*\\+", # Exclude multi-covariate
                                           sub("^M6 \\+ ", "",
                                               names(covariate_models)))]

for (model_name in names(single_models)) {
  formula_str <- paste(single_models[[model_name]], "+", base_random)
  formula_obj <- as.formula(formula_str)

  has_syphilis <- grepl("syphilis", single_models[[model_name]])
  fit_data <- if (has_syphilis) {
    model_data %>% filter(!is.na(syphilis_rate))
  } else {
    model_data
  }

  m <- tryCatch(
    inla(formula_obj, family = "poisson", data = fit_data, E = E,
         control.compute = list(waic = TRUE),
         control.predictor = list(compute = TRUE), verbose = FALSE),
    error = function(e) NULL
  )

  if (!is.null(m)) {
    fixed <- m$summary.fixed
    new_covs <- setdiff(rownames(fixed), c("(Intercept)", "mic_who", "log_notif_rate"))
    for (cov in new_covs) {
      covariate_effects[[length(covariate_effects) + 1]] <- tibble(
        model = model_name,
        covariate = cov,
        beta = fixed[cov, "mean"],
        lower = fixed[cov, "0.025quant"],
        upper = fixed[cov, "0.975quant"],
        significant = (fixed[cov, "0.025quant"] > 0 | fixed[cov, "0.975quant"] < 0),
        waic = m$waic$waic
      )
    }
  }
}

cov_df <- bind_rows(covariate_effects) %>%
  mutate(
    label = recode(covariate,
                   z_seifa = "SEIFA (IRSD)",
                   z_pct_major_city = "% major city",
                   log_syphilis_rate = "log(syphilis rate)",
                   z_intl_arrivals_pc = "Intl arrivals p.c.",
                   z_testing_prop = "Testing proportion",
                   z_pct_indigenous = "% Indigenous"),
    label = fct_reorder(label, abs(beta))
  )

p_forest <- ggplot(cov_df, aes(x = beta, y = label)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_linerange(aes(xmin = lower, xmax = upper), linewidth = 0.6,
                 colour = "grey40") +
  geom_point(aes(fill = significant), shape = 21, size = 3, colour = "grey20") +
  scale_fill_manual(values = c("FALSE" = "white", "TRUE" = "grey20"),
                    guide = "none") +
  geom_text(aes(x = upper + 0.05,
                label = sprintf("%.2f (%.2f, %.2f)", beta, lower, upper)),
            size = 2.5, hjust = 0, colour = "grey30") +
  labs(x = "Beta coefficient (log-relative risk scale)",
       y = NULL,
       title = "Geographic covariate effects on ceftriaxone DS risk") +
  theme_minimal(base_size = 9) +
  theme(
    plot.title = element_text(size = 10, face = "bold"),
    axis.text.y = element_text(size = 9),
    panel.grid.major.y = element_blank(),
    plot.margin = margin(5, 80, 5, 5)
  ) +
  coord_cartesian(clip = "off")

ggsave("outputs/figures/fig_supp_covariate_forest.png",
       p_forest, width = 6, height = 3.5, dpi = 600, bg = "white")
cat("  Saved: fig_supp_covariate_forest.png\n")

# ---- Figure: Transport vs geographic RR comparison ----
p_adj <- transport_rr %>%
  pivot_longer(-jurisdiction, names_to = "adjacency", values_to = "rr") %>%
  mutate(adjacency = recode(adjacency,
                            rr_geographic = "Geographic",
                            rr_transport = "Transport")) %>%
  ggplot(aes(x = jurisdiction, y = rr, fill = adjacency)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50") +
  scale_fill_manual(values = c("Geographic" = "steelblue", "Transport" = "#D95F02"),
                    name = "Adjacency") +
  labs(x = NULL, y = "Spatial relative risk",
       title = "Spatial RR: geographic vs transport adjacency") +
  theme_minimal(base_size = 9) +
  theme(
    plot.title = element_text(size = 10, face = "bold"),
    legend.position = "bottom"
  )

ggsave("outputs/figures/fig_supp_transport_vs_geographic.png",
       p_adj, width = 5, height = 3.5, dpi = 600, bg = "white")
cat("  Saved: fig_supp_transport_vs_geographic.png\n")

# ---- Figure: Diffusion plot ----
# Show threshold exceedance timing vs connectivity
diffusion_plot_data <- diffusion %>%
  filter(!is.na(first_year_gt2)) %>%
  mutate(label = jurisdiction)

if (nrow(diffusion_plot_data) >= 3) {
  p_diffusion <- ggplot(diffusion_plot_data,
                        aes(x = intl_arrivals_k, y = first_year_gt2)) +
    geom_point(aes(size = dom_pax_millions), colour = "steelblue", alpha = 0.7) +
    geom_text(aes(label = label), vjust = -1, size = 3) +
    geom_smooth(method = "lm", se = TRUE, colour = "grey50",
                linewidth = 0.5, linetype = "dashed") +
    scale_size_continuous(name = "Domestic\npax (M)", range = c(2, 8)) +
    labs(x = "International arrivals (thousands/year)",
         y = "Year first exceeded 2% DS",
         title = "DS emergence timing vs international connectivity") +
    theme_minimal(base_size = 9) +
    theme(plot.title = element_text(size = 10, face = "bold"))

  ggsave("outputs/figures/fig_supp_diffusion_plot.png",
         p_diffusion, width = 5, height = 4, dpi = 600, bg = "white")
  cat("  Saved: fig_supp_diffusion_plot.png\n")
} else {
  cat("  Insufficient data for diffusion plot\n")
}


# =============================================================================
# SUMMARY
# =============================================================================

cat("\n======================================================================\n")
cat("=== Geographic covariate analyses complete ===\n")
cat("======================================================================\n")
cat("\nOutput files:\n")
cat("  Data:\n")
cat("    data/processed/geographic_covariates.csv\n")
cat("  Tables:\n")
cat("    outputs/tables/geographic_covariate_models.csv\n")
cat("    outputs/tables/transport_adjacency_comparison.csv\n")
cat("    outputs/tables/diffusion_analysis.csv\n")
cat("    outputs/tables/covariate_correlation_matrix.csv\n")
cat("  Figures:\n")
cat("    outputs/figures/fig_supp_covariate_forest.png\n")
cat("    outputs/figures/fig_supp_transport_vs_geographic.png\n")
cat("    outputs/figures/fig_supp_diffusion_plot.png\n")
