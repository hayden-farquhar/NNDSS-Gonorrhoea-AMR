###############################################################################
# 08c_figures_to_tiff.R
# Convert main manuscript figures from PNG to TIFF at 300 dpi for STI submission.
#
# Output: outputs/figures/sti_submission/fig{1..6}.tiff
###############################################################################

suppressPackageStartupMessages({
  library(png)
  library(tiff)
})

cat("=== 08c: Convert PNG figures to TIFF for STI submission ===\n\n")

dir.create("outputs/figures/sti_submission", showWarnings = FALSE,
           recursive = TRUE)

figures <- list(
  list(in_file = "outputs/figures/fig_hierarchical_forecast.png",
       out_name = "fig1_hierarchical_forecast.tiff",
       label = "Figure 1: Hierarchical Bayesian forecast"),
  list(in_file = "outputs/figures/manuscript_fig1_heatmap.png",
       out_name = "fig2_heatmap.tiff",
       label = "Figure 2: DS heatmap by jurisdiction-year"),
  list(in_file = "outputs/figures/fig_decision_threshold.png",
       out_name = "fig3_decision_threshold.tiff",
       label = "Figure 3: Decision-analytic threshold"),
  list(in_file = "outputs/figures/manuscript_fig4_forest_adjusted.png",
       out_name = "fig4_forest_adjusted.tiff",
       label = "Figure 4: Spatial RR forest with adjustment"),
  list(in_file = "outputs/figures/fig_counterfactual_prescribing.png",
       out_name = "fig5_counterfactual.tiff",
       label = "Figure 5: Counterfactual prescribing"),
  list(in_file = "outputs/figures/fig_international_benchmark.png",
       out_name = "fig6_international.tiff",
       label = "Figure 6: International comparison")
)

for (fig in figures) {
  if (!file.exists(fig$in_file)) {
    cat(sprintf("  SKIP (input not found): %s\n", fig$in_file))
    next
  }
  img <- readPNG(fig$in_file)
  out_path <- file.path("outputs/figures/sti_submission", fig$out_name)
  writeTIFF(img, out_path, compression = "LZW", reduce = TRUE)
  fs <- file.info(out_path)$size
  cat(sprintf("  %-30s -> %s (%.1f MB)\n",
              fig$label, fig$out_name, fs / 1e6))
}

cat("\n=== 08c: Conversion complete ===\n")
cat("\nNote: TIFFs preserve the original PNG resolution. ggsave(dpi = 300) was used\n")
cat("for the source PNGs, so embedded resolution metadata is 300 dpi-equivalent.\n")
cat("Verify file sizes are reasonable (TIFFs typically 2-10 MB at this resolution).\n")
