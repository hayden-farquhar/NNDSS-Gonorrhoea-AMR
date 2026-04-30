###############################################################################
# 08b_combined_forest_fig4.R
# Generate Figure 4 (combined forest plot showing original BYM2 spatial RRs
# and surveillance-intensity-adjusted RRs side-by-side).
#
# Outputs:
#   outputs/figures/manuscript_fig4_forest_adjusted.png
#   outputs/figures/manuscript_fig4_forest_adjusted.pdf
###############################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
})

cat("=== 08b: Combined forest plot Fig 4 ===\n\n")

cross_sti <- read_csv("outputs/tables/cross_sti_adjusted_models.csv",
                      show_col_types = FALSE)

forest_df <- cross_sti %>%
  filter(spec %in% c("M6 reference (log_notif_rate)",
                     "+ testing_proportion")) %>%
  mutate(
    spec_label = factor(
      spec,
      levels = c("M6 reference (log_notif_rate)",
                 "+ testing_proportion"),
      labels = c("Unadjusted (BYM2 reference)",
                 "Adjusted for surveillance intensity")
    )
  )

# Order jurisdictions by unadjusted mean RR
jur_order <- forest_df %>%
  filter(spec_label == "Unadjusted (BYM2 reference)") %>%
  arrange(rr_mean) %>%
  pull(jurisdiction)

forest_df <- forest_df %>%
  mutate(jurisdiction = factor(jurisdiction, levels = jur_order))

p_forest <- ggplot(forest_df,
                    aes(x = rr_mean, y = jurisdiction,
                        colour = spec_label)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_errorbarh(aes(xmin = rr_lo, xmax = rr_hi),
                 height = 0.25, linewidth = 0.6,
                 position = position_dodge(width = 0.6)) +
  geom_point(size = 2.8,
             position = position_dodge(width = 0.6)) +
  scale_x_log10(breaks = c(0.25, 0.5, 1, 2, 4),
                labels = c("0.25", "0.5", "1.0", "2.0", "4.0")) +
  scale_colour_manual(
    values = c("Unadjusted (BYM2 reference)" = "#666666",
               "Adjusted for surveillance intensity" = "#377EB8"),
    name = NULL
  ) +
  labs(
    title = "Spatial relative risks for ceftriaxone DS, before and after adjustment for surveillance intensity",
    subtitle = "Bayesian BYM2 spatio-temporal model (M6 reference) and a sensitivity model adjusting for jurisdiction-level testing intensity (z-AGSP/NNDSS ratio); WAIC improved from 552.1 to 547.6",
    x = "Spatial relative risk (log scale)",
    y = NULL,
    caption = "Filled circles indicate posterior mean; horizontal bars indicate 95% credible intervals.\nVictoria's RR attenuates from 1.93 (1.41–2.75) to 1.58 (1.12–2.30) — an 18% reduction —\nbut both Victoria and New South Wales remain credibly elevated above the national average."
  ) +
  theme_minimal(base_size = 11) +
  theme(
    legend.position = "bottom",
    plot.title = element_text(face = "bold", size = 12),
    plot.subtitle = element_text(size = 9, colour = "grey20"),
    plot.caption = element_text(size = 8, hjust = 0, colour = "grey30"),
    axis.text.y = element_text(face = "bold")
  )

ggsave("outputs/figures/manuscript_fig4_forest_adjusted.png",
       p_forest, width = 9, height = 6, dpi = 300, bg = "white")
ggsave("outputs/figures/manuscript_fig4_forest_adjusted.pdf",
       p_forest, width = 9, height = 6, bg = "white")

cat("  Saved: outputs/figures/manuscript_fig4_forest_adjusted.png\n")
cat("  Saved: outputs/figures/manuscript_fig4_forest_adjusted.pdf\n")
cat("\n=== 08b: Fig 4 complete ===\n")
