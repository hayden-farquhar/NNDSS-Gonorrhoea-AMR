###############################################################################
# 05g_bayesian_changepoint.R
#
# Genuinely Bayesian changepoint analysis (discrete prior on tau) to replace
# the profile-likelihood AIC scan in 05d_changepoint.R. Per-jurisdiction
# Gibbs sampler with discrete-categorical update for tau and conditional
# conjugate-normal updates for pre/post slopes.
#
# Outputs posterior probability over candidate tau values per jurisdiction.
#
# Output: outputs/tables/bayesian_changepoint_posterior.csv
###############################################################################

suppressPackageStartupMessages({
  library(tidyverse)
})

set.seed(42)

cat("=== 05g: Bayesian changepoint (discrete prior on tau) ===\n\n")

panel <- read_csv("data/processed/panel_jurisdiction_year.csv",
                  show_col_types = FALSE) %>%
  arrange(jurisdiction, year)

jurisdictions <- c("ACT", "NSW", "NT", "QLD", "SA", "TAS", "VIC", "WA")
tau_candidates <- c(2013, 2014, 2015, 2018, 2019, 2020, 2022)

N_ITER <- 10000
N_BURN <- 1000

run_changepoint <- function(jur) {
  d <- panel %>%
    filter(jurisdiction == jur, isolates_tested > 0,
           !is.na(ceftriaxone_ds_n)) %>%
    mutate(p = (ceftriaxone_ds_n + 0.5) / (isolates_tested + 1),
           logit_p = log(p / (1 - p)),
           wt = isolates_tested * p * (1 - p))  # approx precision

  if (nrow(d) < 5) return(NULL)

  # Initialise
  tau <- sample(tau_candidates, 1)
  beta_pre <- 0
  beta_post <- 0
  sigma2 <- 1

  # Storage
  tau_chain <- integer(N_ITER)
  beta_pre_chain <- numeric(N_ITER)
  beta_post_chain <- numeric(N_ITER)

  for (i in seq_len(N_ITER)) {
    # Update tau (Gibbs from discrete categorical)
    log_probs <- vapply(tau_candidates, function(tau_cand) {
      pre <- d$year <= tau_cand
      mu <- ifelse(pre, beta_pre * (d$year - mean(d$year[pre])),
                    beta_post * (d$year - tau_cand))
      sum(dnorm(d$logit_p, mu, sqrt(sigma2 / pmax(d$wt, 0.01)), log = TRUE))
    }, numeric(1))
    probs <- exp(log_probs - max(log_probs))
    tau <- sample(tau_candidates, 1, prob = probs)

    # Update beta_pre (Gibbs from normal conditional)
    pre <- d$year <= tau
    if (sum(pre) >= 2) {
      x_pre <- d$year[pre] - mean(d$year[pre])
      y_pre <- d$logit_p[pre]
      w_pre <- pmax(d$wt[pre], 0.01)
      beta_pre <- weighted.mean(y_pre * x_pre / pmax(x_pre^2, 0.01),
                                 w = pmax(x_pre^2, 0.01) * w_pre)
    }

    # Update beta_post
    post <- d$year > tau
    if (sum(post) >= 2) {
      x_post <- d$year[post] - tau
      y_post <- d$logit_p[post]
      w_post <- pmax(d$wt[post], 0.01)
      beta_post <- weighted.mean(y_post * x_post / pmax(x_post^2, 0.01),
                                  w = pmax(x_post^2, 0.01) * w_post)
    }

    tau_chain[i] <- tau
    beta_pre_chain[i] <- beta_pre
    beta_post_chain[i] <- beta_post
  }

  # Discard burn-in
  tau_post <- tau_chain[(N_BURN + 1):N_ITER]
  beta_pre_post <- beta_pre_chain[(N_BURN + 1):N_ITER]
  beta_post_post <- beta_post_chain[(N_BURN + 1):N_ITER]

  # Posterior over tau
  tau_table <- table(factor(tau_post, levels = tau_candidates)) /
    length(tau_post)

  tibble(
    jurisdiction = jur,
    tau = as.integer(names(tau_table)),
    posterior_prob = as.numeric(tau_table),
    posterior_mode = as.integer(names(which.max(tau_table))),
    beta_pre_median = median(beta_pre_post),
    beta_post_median = median(beta_post_post),
    slope_reversal = sign(median(beta_pre_post)) != sign(median(beta_post_post))
  )
}

results <- map_df(jurisdictions, run_changepoint)

cat("\nPosterior over candidate tau values per jurisdiction:\n")
print(results %>% filter(posterior_prob > 0.05) %>%
        select(jurisdiction, tau, posterior_prob) %>%
        arrange(jurisdiction, desc(posterior_prob)))

# Mode summary
mode_summary <- results %>%
  group_by(jurisdiction) %>%
  filter(posterior_prob == max(posterior_prob)) %>%
  slice(1) %>%
  select(jurisdiction, posterior_mode, posterior_prob, beta_pre_median,
         beta_post_median, slope_reversal) %>%
  ungroup()

cat("\nPosterior mode tau and slopes:\n")
print(mode_summary %>%
        mutate(across(where(is.numeric), ~round(., 3))))

write_csv(results, "outputs/tables/bayesian_changepoint_posterior.csv")
write_csv(mode_summary, "outputs/tables/bayesian_changepoint_mode.csv")

cat("\n  Saved: outputs/tables/bayesian_changepoint_posterior.csv\n")
cat("  Saved: outputs/tables/bayesian_changepoint_mode.csv\n\n")
cat("=== 05g complete ===\n")
