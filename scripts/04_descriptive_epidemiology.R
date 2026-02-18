###############################################################################
# 04_descriptive_epidemiology.R
# Descriptive epidemiology of gonorrhoea notifications and AMR trends
#
# Generates:
#   1. Notification rate trends by jurisdiction
#   2. Resistance proportion trends (ceftriaxone DS, azithromycin R)
#   3. Choropleth maps of resistance distribution
#   4. Moran's I spatial autocorrelation tests
#   5. Summary tables for manuscript
#
# Output:
#   outputs/figures/fig01_notification_trends.png
#   outputs/figures/fig02_ceftriaxone_ds_trends.png
#   outputs/figures/fig03_azithromycin_r_trends.png
#   outputs/figures/fig04_choropleth_ceftriaxone.png
#   outputs/tables/table01_descriptive_summary.csv
#   outputs/tables/morans_i_results.csv
###############################################################################

library(tidyverse)
library(sf)
library(spdep)
library(patchwork)
library(tmap)

# =============================================================================
# 0. LOAD DATA
# =============================================================================

panel <- read_csv("data/processed/panel_jurisdiction_year.csv",
                  show_col_types = FALSE)
adj_matrix <- read_csv("data/spatial/adjacency_matrix.csv",
                       show_col_types = FALSE)
agsp_national <- read_csv("data/raw/agsp/agsp_national_summary.csv",
                          show_col_types = FALSE)
xdr <- read_csv("data/raw/agsp/agsp_xdr_isolates.csv",
                show_col_types = FALSE)

# Load spatial data if available
aus_states <- tryCatch(
  st_read("data/spatial/aus_states.gpkg", quiet = TRUE),
  error = function(e) NULL
)

# Colour palette for jurisdictions
jur_colours <- c(
  "ACT" = "#E41A1C", "NSW" = "#377EB8", "NT" = "#4DAF4A", "QLD" = "#984EA3",
  "SA" = "#FF7F00", "TAS" = "#A65628", "VIC" = "#F781BF", "WA" = "#999999"
)

# Output directories
dir.create("outputs/figures", showWarnings = FALSE, recursive = TRUE)
dir.create("outputs/tables", showWarnings = FALSE, recursive = TRUE)

# =============================================================================
# 1. NOTIFICATION RATE TRENDS
# =============================================================================

cat("=== Figure 1: Notification rate trends ===\n")

fig1 <- ggplot(panel, aes(x = year, y = notification_rate,
                           colour = jurisdiction)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.5) +
  scale_colour_manual(values = jur_colours) +
  scale_x_continuous(breaks = seq(2010, 2024, 2)) +
  labs(
    title = "Gonorrhoea notification rates by jurisdiction, 2010\u20132024",
    x = "Year",
    y = "Notifications per 100,000 population",
    colour = "Jurisdiction"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "right",
    plot.title = element_text(face = "bold", size = 13),
    panel.grid.minor = element_blank()
  )

# NT has very high rates — create inset without NT
fig1_no_nt <- ggplot(panel %>% filter(jurisdiction != "NT"),
                     aes(x = year, y = notification_rate,
                         colour = jurisdiction)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.5) +
  scale_colour_manual(values = jur_colours) +
  scale_x_continuous(breaks = seq(2010, 2024, 2)) +
  labs(
    title = "Gonorrhoea notification rates by jurisdiction (excl. NT), 2010\u20132024",
    x = "Year",
    y = "Notifications per 100,000 population",
    colour = "Jurisdiction"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "right",
    plot.title = element_text(face = "bold", size = 13),
    panel.grid.minor = element_blank()
  )

# Combined figure with NT in upper panel
fig1_combined <- fig1 / fig1_no_nt +
  plot_annotation(tag_levels = "A") +
  plot_layout(guides = "collect") &
  theme(legend.position = "right")

ggsave("outputs/figures/fig01_notification_trends.png",
       fig1_combined, width = 10, height = 10, dpi = 300, bg = "white")
cat("  Saved: outputs/figures/fig01_notification_trends.png\n")

# =============================================================================
# 2. CEFTRIAXONE DS TRENDS
# =============================================================================

cat("=== Figure 2: Ceftriaxone DS trends ===\n")

# Annotate MIC threshold change
fig2 <- ggplot(panel, aes(x = year, y = ceftriaxone_ds_pct,
                           colour = jurisdiction)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.5) +
  geom_vline(xintercept = 2021.5, linetype = "dashed", colour = "grey40") +
  annotate("text", x = 2021.5, y = max(panel$ceftriaxone_ds_pct, na.rm = TRUE) * 0.95,
           label = "MIC threshold\nchange", hjust = 1.1, size = 3, colour = "grey40") +
  annotate("text", x = 2019, y = max(panel$ceftriaxone_ds_pct, na.rm = TRUE) * 0.85,
           label = "MIC \u2265 0.06 mg/L", size = 2.8, colour = "grey50") +
  annotate("text", x = 2023.5, y = max(panel$ceftriaxone_ds_pct, na.rm = TRUE) * 0.85,
           label = "MIC \u2265 0.125 mg/L\n(WHO)", size = 2.8, colour = "grey50") +
  scale_colour_manual(values = jur_colours) +
  scale_x_continuous(breaks = seq(2010, 2024, 2)) +
  labs(
    title = "Ceftriaxone decreased susceptibility by jurisdiction, 2010\u20132024",
    subtitle = "Note: MIC threshold changed from \u22650.06 to \u22650.125 mg/L in 2022",
    x = "Year",
    y = "Decreased susceptibility (%)",
    colour = "Jurisdiction"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "right",
    plot.title = element_text(face = "bold", size = 13),
    panel.grid.minor = element_blank()
  )

ggsave("outputs/figures/fig02_ceftriaxone_ds_trends.png",
       fig2, width = 10, height = 6, dpi = 300, bg = "white")
cat("  Saved: outputs/figures/fig02_ceftriaxone_ds_trends.png\n")

# National trend with both thresholds on same plot
fig2_national <- ggplot(agsp_national,
                        aes(x = year, y = ceftriaxone_ds_pct)) +
  geom_line(linewidth = 1, colour = "#377EB8") +
  geom_point(aes(shape = as.character(ceftriaxone_mic_threshold)), size = 3, colour = "#377EB8") +
  geom_vline(xintercept = 2021.5, linetype = "dashed", colour = "grey40") +
  geom_hline(yintercept = 5, linetype = "dotted", colour = "red", linewidth = 0.5) +
  annotate("text", x = 2011, y = 5.3,
           label = "5% WHO threshold", colour = "red", size = 3) +
  scale_x_continuous(breaks = seq(2010, 2024, 2)) +
  scale_shape_manual(values = c("0.06" = 16, "0.125" = 17),
                     labels = c("MIC \u2265 0.06", "MIC \u2265 0.125 (WHO)")) +
  labs(
    title = "National ceftriaxone decreased susceptibility trend, 2010\u20132024",
    x = "Year",
    y = "Decreased susceptibility (%)",
    shape = "MIC threshold"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 13),
    panel.grid.minor = element_blank()
  )

ggsave("outputs/figures/fig02b_ceftriaxone_national_trend.png",
       fig2_national, width = 9, height = 5, dpi = 300, bg = "white")
cat("  Saved: outputs/figures/fig02b_ceftriaxone_national_trend.png\n")

# =============================================================================
# 3. AZITHROMYCIN RESISTANCE TRENDS
# =============================================================================

cat("=== Figure 3: Azithromycin resistance trends ===\n")

fig3 <- ggplot(panel, aes(x = year, y = azithromycin_r_pct,
                           colour = jurisdiction)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.5) +
  scale_colour_manual(values = jur_colours) +
  scale_x_continuous(breaks = seq(2010, 2024, 2)) +
  labs(
    title = "Azithromycin resistance by jurisdiction, 2010\u20132024",
    x = "Year",
    y = "Resistance (%)",
    colour = "Jurisdiction"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "right",
    plot.title = element_text(face = "bold", size = 13),
    panel.grid.minor = element_blank()
  )

ggsave("outputs/figures/fig03_azithromycin_r_trends.png",
       fig3, width = 10, height = 6, dpi = 300, bg = "white")
cat("  Saved: outputs/figures/fig03_azithromycin_r_trends.png\n")

# =============================================================================
# 4. CHOROPLETH MAPS
# =============================================================================

cat("=== Figure 4: Choropleth maps ===\n")

if (!is.null(aus_states)) {
  # Merge panel data with spatial data for selected years
  years_to_map <- c(2015, 2019, 2024)

  map_data <- aus_states %>%
    left_join(
      panel %>%
        filter(year %in% years_to_map) %>%
        select(year, jurisdiction, ceftriaxone_ds_pct, azithromycin_r_pct,
               notification_rate),
      by = "jurisdiction"
    )

  # Ceftriaxone DS choropleth
  tmap_mode("plot")

  # Create maps for each year
  maps_ceftriaxone <- lapply(years_to_map, function(yr) {
    tm_shape(map_data %>% filter(year == yr)) +
      tm_polygons(
        fill = "ceftriaxone_ds_pct",
        fill.scale = tm_scale_continuous(values = "YlOrRd"),
        fill.legend = tm_legend(title = "DS (%)"),
        lwd = 0.5
      ) +
      tm_title(paste0("Ceftriaxone DS (", yr, ")"))
  })

  # Save choropleth
  tryCatch({
    map_combined <- tmap_arrange(maps_ceftriaxone, ncol = 3)
    tmap_save(map_combined, "outputs/figures/fig04_choropleth_ceftriaxone.png",
              width = 12, height = 5, dpi = 300)
    cat("  Saved: outputs/figures/fig04_choropleth_ceftriaxone.png\n")
  }, error = function(e) {
    cat("  tmap save failed:", e$message, "\n")
    cat("  Falling back to ggplot-based map\n")
  })

  # Notification rate choropleth
  maps_notification <- lapply(years_to_map, function(yr) {
    tm_shape(map_data %>% filter(year == yr)) +
      tm_polygons(
        fill = "notification_rate",
        fill.scale = tm_scale_continuous(values = "Blues"),
        fill.legend = tm_legend(title = "Rate\nper 100k"),
        lwd = 0.5
      ) +
      tm_title(paste0("Notification rate (", yr, ")"))
  })

  tryCatch({
    map_notif <- tmap_arrange(maps_notification, ncol = 3)
    tmap_save(map_notif, "outputs/figures/fig04b_choropleth_notifications.png",
              width = 12, height = 5, dpi = 300)
    cat("  Saved: outputs/figures/fig04b_choropleth_notifications.png\n")
  }, error = function(e) {
    cat("  tmap notification map failed:", e$message, "\n")
  })

} else {
  cat("  Skipping choropleth maps (shapefile not available)\n")
}

# =============================================================================
# 5. MORAN'S I SPATIAL AUTOCORRELATION
# =============================================================================

cat("\n=== Moran's I spatial autocorrelation ===\n")

# Create spatial weights from adjacency matrix
jurisdictions <- c("ACT", "NSW", "NT", "QLD", "SA", "TAS", "VIC", "WA")
adj_mat <- as.matrix(adj_matrix %>% select(-jurisdiction))
rownames(adj_mat) <- jurisdictions
colnames(adj_mat) <- jurisdictions

# Convert to listw object
nb_list <- mat2listw(adj_mat, style = "W")

# Test Moran's I for each year
morans_results <- map_dfr(unique(panel$year), function(yr) {
  year_data <- panel %>%
    filter(year == yr) %>%
    arrange(match(jurisdiction, jurisdictions))

  # Notification rate
  notif_moran <- tryCatch({
    mt <- moran.test(year_data$notification_rate, nb_list, alternative = "two.sided")
    tibble(
      year = yr,
      variable = "notification_rate",
      morans_i = mt$estimate["Moran I statistic"],
      expected = mt$estimate["Expectation"],
      variance = mt$estimate["Variance"],
      p_value = mt$p.value
    )
  }, error = function(e) {
    tibble(year = yr, variable = "notification_rate",
           morans_i = NA, expected = NA, variance = NA, p_value = NA)
  })

  # Ceftriaxone DS
  ceft_moran <- tryCatch({
    mt <- moran.test(year_data$ceftriaxone_ds_pct, nb_list, alternative = "two.sided")
    tibble(
      year = yr,
      variable = "ceftriaxone_ds_pct",
      morans_i = mt$estimate["Moran I statistic"],
      expected = mt$estimate["Expectation"],
      variance = mt$estimate["Variance"],
      p_value = mt$p.value
    )
  }, error = function(e) {
    tibble(year = yr, variable = "ceftriaxone_ds_pct",
           morans_i = NA, expected = NA, variance = NA, p_value = NA)
  })

  # Azithromycin R
  azith_moran <- tryCatch({
    mt <- moran.test(year_data$azithromycin_r_pct, nb_list, alternative = "two.sided")
    tibble(
      year = yr,
      variable = "azithromycin_r_pct",
      morans_i = mt$estimate["Moran I statistic"],
      expected = mt$estimate["Expectation"],
      variance = mt$estimate["Variance"],
      p_value = mt$p.value
    )
  }, error = function(e) {
    tibble(year = yr, variable = "azithromycin_r_pct",
           morans_i = NA, expected = NA, variance = NA, p_value = NA)
  })

  bind_rows(notif_moran, ceft_moran, azith_moran)
})

# Summary of significant spatial autocorrelation
cat("\nMoran's I results (p < 0.05 highlighted):\n")
morans_results %>%
  filter(!is.na(morans_i)) %>%
  mutate(
    significant = if_else(p_value < 0.05, "*", ""),
    morans_i = round(morans_i, 3),
    p_value = round(p_value, 3)
  ) %>%
  select(year, variable, morans_i, p_value, significant) %>%
  pivot_wider(
    names_from = variable,
    values_from = c(morans_i, p_value, significant),
    names_glue = "{variable}_{.value}"
  ) %>%
  print(n = 20)

write_csv(morans_results, "outputs/tables/morans_i_results.csv")
cat("  Saved: outputs/tables/morans_i_results.csv\n")

# =============================================================================
# 6. DESCRIPTIVE SUMMARY TABLE (TABLE 1)
# =============================================================================

cat("\n=== Table 1: Descriptive summary ===\n")

table1 <- panel %>%
  group_by(jurisdiction) %>%
  summarise(
    years = paste0(min(year), "\u2013", max(year)),
    mean_notifications = round(mean(nndss_notifications)),
    mean_rate = round(mean(notification_rate), 1),
    mean_isolates = round(mean(isolates_tested)),
    mean_testing_pct = round(mean(testing_proportion, na.rm = TRUE), 1),
    # Ceftriaxone (pre-2022 only, comparable series)
    mean_ceftriaxone_ds_pre2022 = round(
      mean(ceftriaxone_ds_pct[year <= 2021], na.rm = TRUE), 2),
    max_ceftriaxone_ds_pre2022 = round(
      max(ceftriaxone_ds_pct[year <= 2021], na.rm = TRUE), 2),
    # Ceftriaxone (2022-2024, WHO threshold)
    mean_ceftriaxone_ds_who = round(
      mean(ceftriaxone_ds_pct[year >= 2022], na.rm = TRUE), 2),
    # Azithromycin
    mean_azithromycin_r = round(mean(azithromycin_r_pct), 2),
    max_azithromycin_r = round(max(azithromycin_r_pct), 2),
    # Ciprofloxacin
    mean_ciprofloxacin_r = round(mean(ciprofloxacin_r_pct), 2),
    .groups = "drop"
  )

print(table1, width = Inf)
write_csv(table1, "outputs/tables/table01_descriptive_summary.csv")
cat("  Saved: outputs/tables/table01_descriptive_summary.csv\n")

# =============================================================================
# 7. XDR SUMMARY
# =============================================================================

cat("\n=== XDR isolate summary ===\n")
xdr %>%
  filter(n_xdr > 0) %>%
  group_by(year) %>%
  summarise(
    total_xdr = sum(n_xdr),
    jurisdictions = paste(jurisdiction, collapse = ", "),
    .groups = "drop"
  ) %>%
  print()

# =============================================================================
# 8. SUPPLEMENTARY: HEATMAP OF RESISTANCE BY JURISDICTION AND YEAR
# =============================================================================

cat("\n=== Supplementary: Resistance heatmap ===\n")

fig_heatmap <- panel %>%
  select(year, jurisdiction, ceftriaxone_ds_pct) %>%
  ggplot(aes(x = year, y = jurisdiction, fill = ceftriaxone_ds_pct)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.1f", ceftriaxone_ds_pct)),
            size = 2.5) +
  scale_fill_gradient(low = "white", high = "#E41A1C", na.value = "grey90") +
  scale_x_continuous(breaks = 2010:2024) +
  labs(
    title = "Ceftriaxone decreased susceptibility (%) by jurisdiction and year",
    subtitle = "Note: MIC threshold changed from \u22650.06 to \u22650.125 mg/L in 2022",
    x = "Year",
    y = "",
    fill = "DS (%)"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank()
  )

ggsave("outputs/figures/fig_supp_ceftriaxone_heatmap.png",
       fig_heatmap, width = 12, height = 5, dpi = 300, bg = "white")
cat("  Saved: outputs/figures/fig_supp_ceftriaxone_heatmap.png\n")

cat("\n=== Descriptive epidemiology complete ===\n")
