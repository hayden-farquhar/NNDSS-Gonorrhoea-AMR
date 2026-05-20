###############################################################################
# 09b_psa_threshold.R
#
# Probabilistic sensitivity analysis on the decision-analytic threshold P*(DS).
# Cost inputs drawn from gamma/beta priors calibrated to plausible Australian
# price ranges; produces a posterior distribution of P* and P(P* < 5%) under
# the cost priors.
#
# Converts the deterministic point convergence (P* = 4.67% under base case ≈
# WHO 5%) into a probabilistic convergence claim with credible interval.
#
# Output: outputs/tables/psa_threshold_summary.csv, fig_supp_psa_threshold.png
###############################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(ggplot2)
})

set.seed(42)
N_DRAWS <- 100000

cat("=== 09b: PSA on decision-analytic threshold P*(DS) ===\n\n")

# =============================================================================
# COST PRIOR SPECIFICATIONS
# =============================================================================
# Base case from main analysis:
#   c_culture = 35   AUD per gonococcal culture (MBS-derived)
#   c_failure = 500  AUD per treatment-failure event
#   QALY decrement = 0.005 per failure (1-2 weeks of symptoms)
#   WTP = 50000 AUD per QALY (PBAC standard, deterministic anchor)
#
# Priors:
#   c_culture ~ Gamma(shape=20, rate=20/35)    => mean 35, SD ~ 8
#   c_failure ~ Gamma(shape=10, rate=10/500)   => mean 500, SD ~ 158
#   QALY decrement ~ Beta(2, 398)              => mean 0.005, SD ~ 0.0035

c_culture <- rgamma(N_DRAWS, shape = 20, rate = 20/35)
c_failure <- rgamma(N_DRAWS, shape = 10, rate = 10/500)
qaly_dec <- rbeta(N_DRAWS, shape1 = 2, shape2 = 398)
wtp <- 50000  # PBAC standard, held fixed

# P*(DS) = c_culture / (c_failure + WTP * QALY decrement)
p_star <- c_culture / (c_failure + wtp * qaly_dec) * 100  # as percentage

cat("PSA inputs (priors):\n")
cat(sprintf("  c_culture: Gamma(20, 20/35) => mean %.1f SD %.1f\n",
            mean(c_culture), sd(c_culture)))
cat(sprintf("  c_failure: Gamma(10, 10/500) => mean %.1f SD %.1f\n",
            mean(c_failure), sd(c_failure)))
cat(sprintf("  QALY decrement: Beta(2, 398) => mean %.4f SD %.4f\n",
            mean(qaly_dec), sd(qaly_dec)))

cat("\nP*(DS) posterior distribution:\n")
cat(sprintf("  Median = %.2f%%\n", median(p_star)))
cat(sprintf("  Mean   = %.2f%%\n", mean(p_star)))
cat(sprintf("  95%% CrI: %.2f%% to %.2f%%\n",
            quantile(p_star, 0.025), quantile(p_star, 0.975)))
cat(sprintf("  P(P* < 5%%) = %.3f\n", mean(p_star < 5)))
cat(sprintf("  P(P* < 3%%) = %.3f\n", mean(p_star < 3)))
cat(sprintf("  P(P* > 10%%) = %.3f\n", mean(p_star > 10)))

# Save summary
psa_summary <- tibble(
  metric = c("p_star_median", "p_star_mean", "p_star_lo95", "p_star_hi95",
             "P(P*<5%)", "P(P*<3%)", "P(P*>10%)"),
  value = c(
    median(p_star),
    mean(p_star),
    quantile(p_star, 0.025),
    quantile(p_star, 0.975),
    mean(p_star < 5),
    mean(p_star < 3),
    mean(p_star > 10)
  )
)
write_csv(psa_summary, "outputs/tables/psa_threshold_summary.csv")

# Figure
p_fig <- tibble(p_star = p_star) %>%
  ggplot(aes(x = p_star)) +
  geom_histogram(bins = 60, fill = "steelblue", colour = "white", alpha = 0.8) +
  geom_vline(xintercept = 5, linetype = "dashed", colour = "red", linewidth = 0.8) +
  geom_vline(xintercept = median(p_star), linetype = "solid",
             colour = "darkgreen", linewidth = 0.8) +
  scale_x_continuous(limits = c(0, 20), breaks = seq(0, 20, 2.5)) +
  labs(title = "Probabilistic sensitivity analysis on the decision-analytic threshold P*(DS)",
       subtitle = sprintf("Posterior median %.2f%% (95%% CrI %.2f-%.2f); P(P*<5%%) = %.2f",
                          median(p_star),
                          quantile(p_star, 0.025),
                          quantile(p_star, 0.975),
                          mean(p_star < 5)),
       caption = "Red dashed = WHO 5% policy threshold; green solid = PSA posterior median",
       x = "P*(DS), %", y = "Posterior count") +
  theme_minimal(base_size = 11)

ggsave("outputs/figures/fig_supp_psa_threshold.png",
       p_fig, width = 9, height = 6, dpi = 300, bg = "white")

cat("\n  Saved: outputs/tables/psa_threshold_summary.csv\n")
cat("  Saved: outputs/figures/fig_supp_psa_threshold.png\n\n")
cat("=== 09b complete ===\n")
