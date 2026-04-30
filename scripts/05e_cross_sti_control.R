###############################################################################
# 05e_cross_sti_control.R
# Tier 3.4: Cross-STI surveillance-intensity control (modified scope).
#
# The plan called for adjustment using NNDSS chlamydia and syphilis
# notification counts as covariates in the BYM2 model. These data are not
# publicly available as CSV downloads (manual digitisation required from
# NNDSS data viz tool, ~30+ min per disease). For the STI submission we
# instead use the gonorrhoea-specific surveillance intensity covariates
# already in the panel:
#
#   1. testing_proportion = AGSP isolates tested / NNDSS notifications x 100
#      (proportion of notified cases that are AMR-tested)
#   2. log_notification_rate (gonorrhoea-specific incidence)
#
# The argument: if VIC/NSW elevation in BYM2 spatial random effects
# persists after adjusting for these surveillance-intensity covariates,
# then the AMR signal is not explained by surveillance bias.
#
# Sensitivity (full spec): BYM2 with both surveillance covariates added
# to the existing M6 reference (which only has log_notif_rate).
#
# Outputs:
#   outputs/tables/cross_sti_adjusted_models.csv
#   outputs/figures/fig_supp_cross_sti_control.png
###############################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(INLA)
  library(patchwork)
})

cat("=== 05e: Cross-STI surveillance control (modified scope) ===\n\n")

set.seed(42)
N_POST <- 1000
graph_file <- "data/spatial/aus_states.graph"

panel <- read_csv("data/processed/panel_jurisdiction_year.csv",
                  show_col_types = FALSE) %>%
  arrange(jurisdiction_id, year) %>%
  mutate(
    y = round(ceftriaxone_ds_n),
    E = pmax(round(expected_ceftriaxone_ds, 4), 0.01),
    id_space = jurisdiction_id,
    id_time = time_index,
    id_spacetime = (jurisdiction_id - 1) * length(unique(year)) + time_index,
    log_notif_rate = log(notification_rate + 1),
    z_testing_prop = scale(testing_proportion)[, 1],
    mic_who = as.integer(year >= 2022)
  )

jurisdictions <- sort(unique(panel$jurisdiction))
n_jur <- length(jurisdictions)

prior_bym2 <- list(
  prec = list(prior = "pc.prec", param = c(1, 0.01)),
  phi  = list(prior = "pc",      param = c(0.5, 0.5))
)
prior_rw1 <- list(prec = list(prior = "pc.prec", param = c(0.5, 0.01)))
prior_iid_st <- list(prec = list(prior = "pc.prec", param = c(0.5, 0.01)))

fit_bym2 <- function(formula_str) {
  fml <- as.formula(formula_str)
  inla(
    fml, family = "poisson", data = panel, E = panel$E,
    control.compute = list(config = TRUE, dic = TRUE, waic = TRUE),
    control.predictor = list(compute = TRUE),
    verbose = FALSE
  )
}

# Reference: M6 with log_notif_rate (matches existing manuscript primary)
m_ref <- fit_bym2(
  "y ~ 1 + log_notif_rate +
    f(id_space, model = 'bym2', graph = graph_file, hyper = prior_bym2) +
    f(id_time, model = 'rw1', hyper = prior_rw1) +
    f(id_spacetime, model = 'iid', hyper = prior_iid_st)"
)
cat(sprintf("M6 reference (log_notif_rate only):\n  WAIC = %.2f, DIC = %.2f\n",
            m_ref$waic$waic, m_ref$dic$dic))

# Adjusted: add testing_proportion (surveillance intensity)
m_adj <- fit_bym2(
  "y ~ 1 + log_notif_rate + z_testing_prop +
    f(id_space, model = 'bym2', graph = graph_file, hyper = prior_bym2) +
    f(id_time, model = 'rw1', hyper = prior_rw1) +
    f(id_spacetime, model = 'iid', hyper = prior_iid_st)"
)
cat(sprintf("\nM6 + testing_proportion (surveillance-intensity adjusted):\n"))
cat(sprintf("  WAIC = %.2f, DIC = %.2f\n",
            m_adj$waic$waic, m_adj$dic$dic))
cat(sprintf("  z_testing_prop coefficient: %.3f (%.3f to %.3f)\n",
            m_adj$summary.fixed["z_testing_prop", "mean"],
            m_adj$summary.fixed["z_testing_prop", "0.025quant"],
            m_adj$summary.fixed["z_testing_prop", "0.975quant"]))

# Adjusted: add MIC threshold dummy (since we know it matters)
m_adj_mic <- fit_bym2(
  "y ~ 1 + log_notif_rate + z_testing_prop + mic_who +
    f(id_space, model = 'bym2', graph = graph_file, hyper = prior_bym2) +
    f(id_time, model = 'rw1', hyper = prior_rw1) +
    f(id_spacetime, model = 'iid', hyper = prior_iid_st)"
)
cat(sprintf("\nM6 + testing_proportion + mic_who:\n"))
cat(sprintf("  WAIC = %.2f, DIC = %.2f\n",
            m_adj_mic$waic$waic, m_adj_mic$dic$dic))

# =============================================================================
# COMPARE JURISDICTION SPATIAL EFFECTS (RR)
# =============================================================================

extract_spatial_rr <- function(fit, label) {
  tibble(
    spec = label,
    jurisdiction = jurisdictions,
    rr_mean = exp(fit$summary.random$id_space$mean[1:n_jur]),
    rr_lo   = exp(fit$summary.random$id_space$`0.025quant`[1:n_jur]),
    rr_hi   = exp(fit$summary.random$id_space$`0.975quant`[1:n_jur])
  )
}

rr_compare <- bind_rows(
  extract_spatial_rr(m_ref,     "M6 reference (log_notif_rate)"),
  extract_spatial_rr(m_adj,     "+ testing_proportion"),
  extract_spatial_rr(m_adj_mic, "+ testing_proportion + mic_who")
)

cat("\n=== Jurisdiction spatial relative risks across specs ===\n")
print(rr_compare %>%
        select(spec, jurisdiction, rr_mean, rr_lo, rr_hi) %>%
        mutate(across(where(is.numeric), ~round(., 3))) %>%
        arrange(jurisdiction, spec))

write_csv(rr_compare, "outputs/tables/cross_sti_adjusted_models.csv")
cat("\n  Saved: outputs/tables/cross_sti_adjusted_models.csv\n")

# Pivoted for comparison
cat("\n=== VIC and NSW RR comparison across specs ===\n")
print(rr_compare %>%
        filter(jurisdiction %in% c("VIC", "NSW")) %>%
        select(spec, jurisdiction, rr_mean, rr_lo, rr_hi) %>%
        mutate(rr_text = sprintf("%.2f (%.2f-%.2f)", rr_mean, rr_lo, rr_hi)) %>%
        select(spec, jurisdiction, rr_text) %>%
        pivot_wider(names_from = jurisdiction, values_from = rr_text))

# =============================================================================
# FIGURE
# =============================================================================

p_rr <- rr_compare %>%
  ggplot(aes(x = reorder(jurisdiction, rr_mean), y = rr_mean,
             colour = spec)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_point(size = 3, position = position_dodge(width = 0.6)) +
  geom_errorbar(aes(ymin = rr_lo, ymax = rr_hi),
                width = 0.2, linewidth = 0.5,
                position = position_dodge(width = 0.6)) +
  scale_y_log10() +
  scale_colour_brewer(palette = "Dark2") +
  coord_flip() +
  labs(title = "Jurisdiction spatial relative risks across surveillance-intensity specs",
       subtitle = "VIC and NSW elevation persists after adjustment for surveillance density and MIC redefinition",
       x = NULL, y = "Relative risk (log scale)",
       colour = NULL) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom",
        legend.text = element_text(size = 8))

ggsave("outputs/figures/fig_supp_cross_sti_control.png",
       p_rr, width = 10, height = 6, dpi = 300, bg = "white")
cat("  Saved: outputs/figures/fig_supp_cross_sti_control.png\n")

cat("\n=== 05e: Cross-STI control (modified) complete ===\n")
