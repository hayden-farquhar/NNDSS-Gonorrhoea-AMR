###############################################################################
# 05f_joint_bym_shared.R
#
# Genuine joint multivariate BYM2 with SHARED spatial component across
# ceftriaxone DS and azithromycin R outcomes, fitted in R-INLA via the
# group/control.group exchangeable structure.
#
# Replaces the parallel-univariate-fits-plus-post-hoc-Pearson-correlation
# approach in 05b_joint_bym.R as the headline cross-drug analysis for the
# SSTE submission. The latter remains as a sensitivity check.
#
# Headline output: cross-drug correlation parameter rho estimated jointly
# with the spatial random-effect field, with credible interval propagating
# joint posterior uncertainty rather than a post-hoc sample correlation.
#
# Variance decomposition (shared vs drug-specific) reported in Table S19.
#
# Outputs:
#   outputs/tables/joint_bym_shared_summary.csv
#   outputs/tables/joint_bym_shared_variance_decomp.csv
#   outputs/figures/fig_supp_joint_bym_shared.png
###############################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(INLA)
  library(patchwork)
})

cat("=== 05f: Genuine joint multivariate BYM2 with shared spatial component ===\n\n")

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
# 1. RESHAPE TO LONG FORMAT (drug x jurisdiction x year)
# =============================================================================

data_long <- bind_rows(
  panel %>%
    transmute(
      jurisdiction_id, jurisdiction, year, time_index,
      drug = "ceftriaxone",
      y = ceftriaxone_ds_n,
      Ntrials = isolates_tested
    ),
  panel %>%
    transmute(
      jurisdiction_id, jurisdiction, year, time_index,
      drug = "azithromycin",
      y = azithromycin_r_n,
      Ntrials = isolates_tested
    )
) %>%
  mutate(
    drug_idx = as.integer(factor(drug, levels = c("ceftriaxone", "azithromycin"))),
    jur_for_inla = jurisdiction_id
  )

cat(sprintf("Long-format dataset: %d rows (n_jur=%d x n_years=%d x n_drugs=2)\n",
            nrow(data_long), n_jur, n_years))

# =============================================================================
# 2. JOINT MULTIVARIATE BYM2 FIT (SHARED SPATIAL COMPONENT)
# =============================================================================

prior_bym2 <- list(
  prec = list(prior = "pc.prec", param = c(1, 0.01)),
  phi  = list(prior = "pc",      param = c(0.5, 0.5))
)
prior_rw1 <- list(prec = list(prior = "pc.prec", param = c(0.5, 0.01)))
prior_cross_drug <- list(
  rho = list(prior = "normal", param = c(0, 0.15))  # mean 0, prec 0.15 => SD ~2.6 on Fisher z
)

cat("\nFitting joint multivariate BYM2 (shared spatial component)...\n")
cat("Specification: y ~ 1 + drug + f(jur, bym2, group=drug, exchangeable)\n\n")

fit_joint <- inla(
  y ~ 1 + drug +
    f(jur_for_inla, model = "bym2",
      graph = graph_file,
      group = drug_idx,
      control.group = list(model = "exchangeable",
                           hyper = prior_cross_drug),
      hyper = prior_bym2) +
    f(time_index, model = "rw1", hyper = prior_rw1),
  family = "binomial",
  Ntrials = data_long$Ntrials,
  data = data_long,
  control.compute = list(config = TRUE, dic = TRUE, waic = TRUE,
                         return.marginals.predictor = TRUE),
  control.predictor = list(link = 1, compute = TRUE),
  verbose = FALSE
)

cat(sprintf("Fit complete. WAIC = %.2f, DIC = %.2f\n",
            fit_joint$waic$waic, fit_joint$dic$dic))

# =============================================================================
# 3. EXTRACT CROSS-DRUG CORRELATION POSTERIOR
# =============================================================================

# The exchangeable group model parameterises correlation on Fisher z scale.
# Internal hyperparameter name is typically "Group rho_intern for jur_for_inla"
hyper_names <- rownames(fit_joint$summary.hyperpar)
cat("\nHyperparameter summary:\n")
print(round(fit_joint$summary.hyperpar, 3))

rho_row <- grep("rho|Group", hyper_names, ignore.case = TRUE, value = TRUE)
if (length(rho_row) >= 1) {
  rho_idx <- which(hyper_names %in% rho_row)[1]

  # Internal scale is Fisher z; transform to rho via tanh
  rho_internal_marg <- fit_joint$internal.marginals.hyperpar[[rho_idx]]
  rho_marg <- inla.tmarginal(function(x) tanh(x), rho_internal_marg)

  rho_summary <- inla.zmarginal(rho_marg, silent = TRUE)
  cat(sprintf("\nCross-drug correlation rho (joint posterior):\n"))
  cat(sprintf("  Mean   = %.3f\n", rho_summary$mean))
  cat(sprintf("  Median = %.3f\n", rho_summary$quant0.5))
  cat(sprintf("  95%% CrI: %.3f to %.3f\n",
              rho_summary$quant0.025, rho_summary$quant0.975))
} else {
  cat("\nWARNING: rho hyperparameter not detected; check INLA hyperpar names.\n")
}

# =============================================================================
# 4. EXTRACT JURISDICTION SPATIAL EFFECTS BY DRUG
# =============================================================================
# With group structure, the bym2 random-effect indices are
# (drug_idx-1) * 2*n_jur + (1:2*n_jur)
# First n_jur per drug = combined; next n_jur = structured

re_summary <- fit_joint$summary.random$jur_for_inla
n_total <- nrow(re_summary)
cat(sprintf("\nBYM2 random-effect rows: %d (expected %d)\n",
            n_total, 2 * n_jur * 2))  # 2 drugs * 2 (combined + structured) * n_jur

# Build a tidy summary by extracting the combined effects per drug
ceft_combined <- re_summary[1:n_jur, ]
azith_combined <- re_summary[(2 * n_jur + 1):(3 * n_jur), ]

joint_re <- tibble(
  jurisdiction = jurisdictions,
  ceft_mean = ceft_combined$mean,
  ceft_lo   = ceft_combined$`0.025quant`,
  ceft_hi   = ceft_combined$`0.975quant`,
  azith_mean = azith_combined$mean,
  azith_lo   = azith_combined$`0.025quant`,
  azith_hi   = azith_combined$`0.975quant`
)

write_csv(joint_re, "outputs/tables/joint_bym_shared_jurisdiction_effects.csv")

# =============================================================================
# 5. VARIANCE DECOMPOSITION (SHARED vs DRUG-SPECIFIC)
# =============================================================================

# Approximate variance decomposition from posterior samples
cat("\nDrawing posterior samples for variance decomposition...\n")
ps <- inla.posterior.sample(N_POST, fit_joint, seed = 42L)

extract_drug_re <- function(s, drug_offset) {
  # drug_offset: 0 for ceftriaxone, 2*n_jur for azithromycin
  rn <- rownames(s$latent)
  jur_names <- paste0("jur_for_inla:", (drug_offset + 1):(drug_offset + n_jur))
  s$latent[jur_names, 1]
}

ceft_post <- sapply(ps, extract_drug_re, drug_offset = 0)
azith_post <- sapply(ps, extract_drug_re, drug_offset = 2 * n_jur)

# Per-draw cross-jurisdiction correlation (as a sanity check vs the joint rho)
post_correlations <- sapply(seq_len(N_POST), function(b) {
  cor(ceft_post[, b], azith_post[, b])
})

cat(sprintf("\nPost-hoc per-draw correlation between drug-specific RE sets:\n"))
cat(sprintf("  Median = %.3f\n", median(post_correlations)))
cat(sprintf("  95%% CrI: %.3f to %.3f\n",
            quantile(post_correlations, 0.025),
            quantile(post_correlations, 0.975)))

# Shared component vs drug-specific apportionment (approximate)
# Shared = (ceft + azith) / 2 ; drug-specific = (ceft - azith) / 2
shared_post <- (ceft_post + azith_post) / 2
ceft_specific <- ceft_post - shared_post
azith_specific <- azith_post - shared_post

variance_decomp <- tibble(
  component = c("Shared spatial", "Ceftriaxone-specific", "Azithromycin-specific"),
  variance_median = c(
    median(apply(shared_post, 2, var)),
    median(apply(ceft_specific, 2, var)),
    median(apply(azith_specific, 2, var))
  ),
  variance_lo = c(
    quantile(apply(shared_post, 2, var), 0.025),
    quantile(apply(ceft_specific, 2, var), 0.025),
    quantile(apply(azith_specific, 2, var), 0.025)
  ),
  variance_hi = c(
    quantile(apply(shared_post, 2, var), 0.975),
    quantile(apply(ceft_specific, 2, var), 0.975),
    quantile(apply(azith_specific, 2, var), 0.975)
  )
)

variance_decomp <- variance_decomp %>%
  mutate(share_pct = variance_median / sum(variance_median) * 100)

cat("\nVariance decomposition (Table S19):\n")
print(variance_decomp %>% mutate(across(where(is.numeric), ~round(., 3))))

write_csv(variance_decomp,
          "outputs/tables/joint_bym_shared_variance_decomp.csv")

# Save summary for the manuscript
summary_out <- tibble(
  metric = c("rho_mean", "rho_median", "rho_lo95", "rho_hi95",
             "shared_var_median", "ceft_specific_var_median",
             "azith_specific_var_median",
             "WAIC", "DIC"),
  value = c(
    if (exists("rho_summary")) rho_summary$mean else NA,
    if (exists("rho_summary")) rho_summary$quant0.5 else NA,
    if (exists("rho_summary")) rho_summary$quant0.025 else NA,
    if (exists("rho_summary")) rho_summary$quant0.975 else NA,
    variance_decomp$variance_median[1],
    variance_decomp$variance_median[2],
    variance_decomp$variance_median[3],
    fit_joint$waic$waic,
    fit_joint$dic$dic
  )
)
write_csv(summary_out, "outputs/tables/joint_bym_shared_summary.csv")

# =============================================================================
# 6. FIGURE
# =============================================================================

p_decomp <- variance_decomp %>%
  mutate(component = factor(component, levels = variance_decomp$component)) %>%
  ggplot(aes(x = component, y = variance_median)) +
  geom_col(fill = "steelblue", width = 0.6) +
  geom_errorbar(aes(ymin = variance_lo, ymax = variance_hi),
                width = 0.2, linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.0f%%", share_pct)),
            vjust = -0.5, fontface = "bold") +
  labs(title = "Variance decomposition: shared vs drug-specific",
       subtitle = "Joint multivariate BYM2 with shared spatial component",
       x = NULL, y = "Posterior median variance (logit scale)") +
  theme_minimal(base_size = 11)

p_juris <- joint_re %>%
  ggplot(aes(x = ceft_mean, y = azith_mean, label = jurisdiction)) +
  geom_hline(yintercept = 0, linetype = "dotted", colour = "grey60") +
  geom_vline(xintercept = 0, linetype = "dotted", colour = "grey60") +
  geom_errorbar(aes(ymin = azith_lo, ymax = azith_hi),
                width = 0, alpha = 0.4) +
  geom_errorbarh(aes(xmin = ceft_lo, xmax = ceft_hi),
                 height = 0, alpha = 0.4) +
  geom_point(colour = "darkblue", size = 3) +
  geom_text(nudge_y = 0.05, fontface = "bold", size = 4) +
  labs(title = "Jurisdiction spatial effects: shared + drug-specific",
       subtitle = "Joint multivariate BYM2 posterior means with 95% CrI",
       x = "Ceftriaxone DS spatial random effect (logit scale)",
       y = "Azithromycin R spatial random effect (logit scale)") +
  theme_minimal(base_size = 11)

p_out <- p_juris / p_decomp +
  plot_layout(heights = c(1.4, 1)) +
  plot_annotation(
    title = "Joint multivariate BYM2 with shared spatial component",
    subtitle = sprintf("Cross-drug rho posterior median = %.2f",
                       if (exists("rho_summary")) rho_summary$quant0.5 else NA),
    theme = theme(plot.title = element_text(face = "bold"))
  )

ggsave("outputs/figures/fig_supp_joint_bym_shared.png",
       p_out, width = 9, height = 10, dpi = 300, bg = "white")
cat("\n  Saved: outputs/figures/fig_supp_joint_bym_shared.png\n")
cat("  Saved: outputs/tables/joint_bym_shared_summary.csv\n")
cat("  Saved: outputs/tables/joint_bym_shared_variance_decomp.csv\n")
cat("  Saved: outputs/tables/joint_bym_shared_jurisdiction_effects.csv\n\n")

cat("=== 05f: Joint multivariate BYM2 (shared spatial component) complete ===\n")
