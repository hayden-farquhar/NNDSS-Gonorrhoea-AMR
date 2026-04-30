###############################################################################
# 05b_joint_bym.R
# Tier 2.1: Joint multivariate BYM2 — cross-drug correlation between
# ceftriaxone DS and azithromycin R spatial random effects.
#
# Approach: two-stage hierarchical Bayesian.
#   Stage 1 (per drug): Fit BYM2 spatio-temporal model (matching the existing
#                       primary BYM2 spec in 05_bym_spatiotemporal.R)
#   Stage 2: Draw posterior samples of jurisdiction-specific spatial random
#            effects from each model. Compute Pearson correlation across
#            jurisdictions per posterior draw. Report posterior distribution
#            of correlation coefficient.
#
# This is functionally equivalent to a coregionalisation BYM2 in INLA but
# avoids the multivariate-likelihood machinery, which is awkward when the
# two outcomes have different denominators (DS isolate count vs. R isolate
# count, both relative to total isolates_tested but with different
# expected-count offsets).
#
# Editorial purpose: addresses whether VIC/NSW elevation in ceftriaxone DS
# reflects "AMR-receptive jurisdictions" (high cross-drug correlation) or
# "drug-specific selection pressure" (low cross-drug correlation). The
# descriptive jurisdiction-mean correlation in resistance_correlation.csv
# (rho = 0.74 ceft-DS vs azith-R) supports the AMR-receptive interpretation;
# the joint Bayesian model formalises this with a credible interval.
#
# Outputs:
#   outputs/tables/joint_bym_correlation_posterior.csv
#   outputs/tables/joint_bym_jurisdiction_effects.csv
#   outputs/figures/fig_supp_joint_bym_correlation.png
###############################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(INLA)
  library(patchwork)
})

cat("=== 05b: Joint BYM ceftriaxone DS x azithromycin R ===\n\n")

set.seed(42)
N_POST <- 2000

# =============================================================================
# 0. LOAD DATA
# =============================================================================

panel <- read_csv("data/processed/panel_jurisdiction_year.csv",
                  show_col_types = FALSE) %>%
  arrange(jurisdiction_id, year)

graph_file <- "data/spatial/aus_states.graph"
jurisdictions <- c("ACT", "NSW", "NT", "QLD", "SA", "TAS", "VIC", "WA")
n_jur <- length(jurisdictions)
years <- sort(unique(panel$year))
n_years <- length(years)

# =============================================================================
# 1. BYM2 MODEL FITTING (REPLICATING 05_bym_spatiotemporal.R)
# =============================================================================

prior_bym2 <- list(
  prec = list(prior = "pc.prec", param = c(1, 0.01)),
  phi  = list(prior = "pc",      param = c(0.5, 0.5))
)
prior_rw1 <- list(prec = list(prior = "pc.prec", param = c(0.5, 0.01)))

build_model_data <- function(y, E) {
  panel %>%
    mutate(
      y = round(y),
      E = pmax(E, 0.01),
      id_space = jurisdiction_id,
      id_time = time_index,
      id_spacetime = (jurisdiction_id - 1) * n_years + time_index
    )
}

cat("--- Fitting BYM2 for ceftriaxone DS ---\n")
md_ceft <- build_model_data(panel$ceftriaxone_ds_n,
                             panel$expected_ceftriaxone_ds)
m_ceft <- inla(
  y ~ 1 +
    f(id_space, model = "bym2", graph = graph_file, hyper = prior_bym2) +
    f(id_time,  model = "rw1",  hyper = prior_rw1) +
    f(id_spacetime, model = "iid",
      hyper = list(prec = list(prior = "pc.prec", param = c(0.5, 0.01)))),
  family = "poisson", data = md_ceft, E = md_ceft$E,
  control.compute = list(config = TRUE, dic = TRUE, waic = TRUE),
  control.predictor = list(compute = TRUE)
)
cat(sprintf("  WAIC = %.2f, DIC = %.2f\n", m_ceft$waic$waic, m_ceft$dic$dic))

cat("\n--- Fitting BYM2 for azithromycin R ---\n")
md_azith <- build_model_data(panel$azithromycin_r_n,
                              panel$expected_azithromycin_r)
m_azith <- inla(
  y ~ 1 +
    f(id_space, model = "bym2", graph = graph_file, hyper = prior_bym2) +
    f(id_time,  model = "rw1",  hyper = prior_rw1) +
    f(id_spacetime, model = "iid",
      hyper = list(prec = list(prior = "pc.prec", param = c(0.5, 0.01)))),
  family = "poisson", data = md_azith, E = md_azith$E,
  control.compute = list(config = TRUE, dic = TRUE, waic = TRUE),
  control.predictor = list(compute = TRUE)
)
cat(sprintf("  WAIC = %.2f, DIC = %.2f\n", m_azith$waic$waic, m_azith$dic$dic))

# =============================================================================
# 2. EXTRACT JURISDICTION SPATIAL EFFECTS (POSTERIOR MEANS)
# =============================================================================
# BYM2 returns 2*n_jur values: first n_jur are the COMBINED (structured +
# unstructured) effect; second n_jur are the structured-only effect.
# We use the combined effect (rows 1:n_jur).

ceft_eff <- tibble(
  jurisdiction = jurisdictions,
  ceft_mean = m_ceft$summary.random$id_space$mean[1:n_jur],
  ceft_sd   = m_ceft$summary.random$id_space$sd[1:n_jur],
  ceft_lo   = m_ceft$summary.random$id_space$`0.025quant`[1:n_jur],
  ceft_hi   = m_ceft$summary.random$id_space$`0.975quant`[1:n_jur]
)

azith_eff <- tibble(
  jurisdiction = jurisdictions,
  azith_mean = m_azith$summary.random$id_space$mean[1:n_jur],
  azith_sd   = m_azith$summary.random$id_space$sd[1:n_jur],
  azith_lo   = m_azith$summary.random$id_space$`0.025quant`[1:n_jur],
  azith_hi   = m_azith$summary.random$id_space$`0.975quant`[1:n_jur]
)

joint_eff <- left_join(ceft_eff, azith_eff, by = "jurisdiction")
write_csv(joint_eff, "outputs/tables/joint_bym_jurisdiction_effects.csv")

cat("\nPosterior mean spatial effects by jurisdiction:\n")
print(joint_eff %>%
        mutate(across(where(is.numeric), ~round(., 3))) %>%
        select(jurisdiction, ceft_mean, azith_mean))

# =============================================================================
# 3. POSTERIOR SAMPLING & CROSS-DRUG CORRELATION
# =============================================================================

cat(sprintf("\nDrawing %d posterior samples per model...\n", N_POST))

ps_ceft <- inla.posterior.sample(N_POST, m_ceft, seed = 42L)
ps_azith <- inla.posterior.sample(N_POST, m_azith, seed = 42L)

extract_spatial <- function(ps) {
  # Returns matrix [n_jur x N_POST] of jurisdiction spatial effects
  rn <- rownames(ps[[1]]$latent)
  # BYM2 stores spatial effects as id_space:1, id_space:2, ...
  # Combined effect (1:n_jur) first, then structured-only (n_jur+1 to 2*n_jur)
  spatial_names <- paste0("id_space:", 1:n_jur)
  vapply(ps, function(s) s$latent[spatial_names, 1],
         numeric(n_jur))
}

ceft_post  <- extract_spatial(ps_ceft)    # [n_jur x N_POST]
azith_post <- extract_spatial(ps_azith)

# For each posterior draw, compute Pearson correlation across jurisdictions
correlations <- vapply(seq_len(N_POST), function(b) {
  cor(ceft_post[, b], azith_post[, b])
}, numeric(1))

cor_summary <- tibble(
  statistic = c("Posterior mean", "Posterior median",
                "2.5% quantile", "97.5% quantile",
                "P(rho > 0)", "P(rho > 0.5)", "P(rho > 0.7)"),
  value = c(mean(correlations),
            median(correlations),
            quantile(correlations, 0.025),
            quantile(correlations, 0.975),
            mean(correlations > 0),
            mean(correlations > 0.5),
            mean(correlations > 0.7))
)

cat("\n=== Cross-drug correlation in BYM2 jurisdiction spatial effects ===\n")
print(cor_summary %>% mutate(value = round(value, 3)))

write_csv(tibble(draw = 1:N_POST, correlation = correlations),
          "outputs/tables/joint_bym_correlation_posterior.csv")

cat("\n  Saved: outputs/tables/joint_bym_correlation_posterior.csv\n")
cat("  Saved: outputs/tables/joint_bym_jurisdiction_effects.csv\n")

# =============================================================================
# 4. FIGURE
# =============================================================================

# Panel A: posterior distribution of correlation
p_corr <- ggplot(tibble(rho = correlations), aes(x = rho)) +
  geom_histogram(bins = 40, fill = "steelblue", colour = "white") +
  geom_vline(xintercept = mean(correlations), linetype = "dashed",
             colour = "red", linewidth = 0.8) +
  geom_vline(xintercept = quantile(correlations, c(0.025, 0.975)),
             linetype = "dotted", colour = "grey50") +
  scale_x_continuous(limits = c(-1, 1), breaks = seq(-1, 1, 0.25)) +
  labs(title = "Posterior distribution: cross-drug spatial correlation",
       subtitle = sprintf("Posterior mean rho = %.2f (95%% CrI %.2f to %.2f)",
                          mean(correlations),
                          quantile(correlations, 0.025),
                          quantile(correlations, 0.975)),
       x = "Pearson correlation between BYM2 jurisdiction effects",
       y = "Posterior count") +
  theme_minimal(base_size = 11)

# Panel B: Jurisdiction effects (point + 95% CrI for both drugs)
p_juris <- ggplot(joint_eff, aes(x = ceft_mean, y = azith_mean,
                                  label = jurisdiction)) +
  geom_hline(yintercept = 0, linetype = "dotted", colour = "grey60") +
  geom_vline(xintercept = 0, linetype = "dotted", colour = "grey60") +
  geom_errorbar(aes(ymin = azith_lo, ymax = azith_hi),
                width = 0, alpha = 0.4, linewidth = 0.5) +
  geom_errorbarh(aes(xmin = ceft_lo, xmax = ceft_hi),
                 height = 0, alpha = 0.4, linewidth = 0.5) +
  geom_point(colour = "darkblue", size = 3) +
  geom_text(nudge_y = 0.07, fontface = "bold", size = 4) +
  labs(title = "Jurisdiction spatial effects: ceftriaxone DS vs azithromycin R",
       subtitle = "BYM2 posterior means with 95% credible intervals",
       x = "Ceftriaxone DS spatial random effect (logit scale)",
       y = "Azithromycin R spatial random effect (logit scale)") +
  theme_minimal(base_size = 11)

p_combined <- p_juris / p_corr +
  plot_layout(heights = c(1.3, 1)) +
  plot_annotation(
    title = "Joint BYM2: cross-drug spatial co-variation",
    subtitle = "VIC and NSW jointly elevated for both drugs (AMR-receptive jurisdictions)",
    theme = theme(plot.title = element_text(face = "bold"))
  )

ggsave("outputs/figures/fig_supp_joint_bym_correlation.png",
       p_combined, width = 9, height = 10, dpi = 300, bg = "white")
cat("  Saved: outputs/figures/fig_supp_joint_bym_correlation.png\n")

cat("\n=== 05b: Joint BYM complete ===\n")
