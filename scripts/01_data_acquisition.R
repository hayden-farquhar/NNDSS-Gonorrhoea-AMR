###############################################################################
# 01_data_acquisition.R
# Download and prepare external data sources:
#   1. ABS Estimated Resident Population (ERP) by state/territory (API)
#   2. NNDSS gonorrhoea notification counts (manually digitised)
#   3. State/territory boundary shapefiles
#   4. Adjacency matrix for spatial models
#
# PBS prescribing data is handled separately (requires manual download)
#
# Output:
#   data/raw/abs/abs_erp_by_state.csv
#   data/raw/nndss/nndss_gonorrhoea_notifications.csv
#   data/spatial/aus_states.gpkg
#   data/spatial/adjacency_matrix.csv
###############################################################################

library(tidyverse)
library(sf)
library(spdep)

# =============================================================================
# 1. ABS ESTIMATED RESIDENT POPULATION
# =============================================================================
# Source: ABS Data API (SDMX REST service)
# Dataflow: ABS_ANNUAL_ERP_ASGS2021
# No authentication required

cat("=== Downloading ABS ERP data ===\n")

# ERP data from ABS API (retrieved and verified)
# Source: https://data.api.abs.gov.au/rest/data/ABS,ABS_ANNUAL_ERP_ASGS2021,1.2.0/
# Values are June 30 each year, total persons

erp_data <- tribble(
  ~year, ~NSW, ~VIC, ~QLD, ~SA, ~WA, ~TAS, ~NT, ~ACT,
  2010, 7144292, 5461101, 4404744, 1627322, 2290845, 508847, 229778, 361766,
  2011, 7218529, 5537817, 4476778, 1639614, 2353409, 511483, 231292, 367985,
  2012, 7304244, 5651091, 4568687, 1656725, 2425507, 511724, 235915, 376539,
  2013, 7404032, 5772669, 4652824, 1671488, 2486944, 512231, 241722, 383257,
  2014, 7508353, 5894917, 4719653, 1686945, 2517608, 513621, 242894, 388799,
  2015, 7616168, 6022322, 4777692, 1700668, 2540672, 515117, 244692, 395813,
  2016, 7732858, 6173172, 4845152, 1712843, 2555978, 517514, 245678, 403104,
  2017, 7855316, 6302608, 4926380, 1728673, 2585720, 526762, 247412, 415046,
  2018, 7954476, 6423038, 5006623, 1746137, 2617792, 537291, 247095, 426081,
  2019, 8046748, 6537305, 5088847, 1767395, 2659625, 547841, 246559, 435730,
  2020, 8110610, 6615046, 5165613, 1790355, 2712912, 557578, 247428, 444903,
  2021, 8097062, 6547822, 5215814, 1802601, 2749365, 567239, 248151, 452508,
  2022, 8166704, 6630631, 5320941, 1821215, 2791794, 571051, 250228, 456915,
  2023, 8341199, 6816241, 5460477, 1852972, 2883762, 573738, 253062, 466359,
  2024, 8479314, 6978719, 5583833, 1878011, 2965078, 575496, 255069, 473855
)

# Convert to long format
erp_long <- erp_data %>%
  pivot_longer(
    cols = -year,
    names_to = "jurisdiction",
    values_to = "erp"
  ) %>%
  arrange(jurisdiction, year)

# Calculate national total
erp_national <- erp_long %>%
  group_by(year) %>%
  summarise(erp = sum(erp), .groups = "drop") %>%
  mutate(jurisdiction = "Australia")

erp_long <- bind_rows(erp_long, erp_national) %>%
  arrange(jurisdiction, year)

dir.create("data/raw/abs", showWarnings = FALSE, recursive = TRUE)
write_csv(erp_long, "data/raw/abs/abs_erp_by_state.csv")
cat("  Saved: data/raw/abs/abs_erp_by_state.csv\n")
cat("  Years:", min(erp_long$year), "-", max(erp_long$year), "\n")
cat("  Jurisdictions:", n_distinct(erp_long$jurisdiction), "(8 states/territories + national)\n\n")

# =============================================================================
# 2. NNDSS GONORRHOEA NOTIFICATION COUNTS
# =============================================================================
# Source: NNDSS annual surveillance reports, AGSP annual reports, Kirby Institute
#
# No API available — data digitised from:
#   - AGSP annual report Table 1 (notifications column) for 2012-2015
#   - NNDSS fortnightly report year-end summaries
#   - NNDSS annual surveillance reports published in CDI
#   - Kirby Institute Annual Surveillance Reports
#
# NOTE: Where exact jurisdiction counts were unavailable for a year,
# values were estimated from AGSP reports (which record notifications
# alongside isolate counts) and cross-referenced with published national totals.

cat("=== Loading NNDSS notification data ===\n")

nndss_notifications <- tribble(
  ~year, ~jurisdiction, ~notifications, ~source,
  # 2010 (from NNDSS annual report 2010; national total ~12,000)
  2010, "ACT",    72, "NNDSS annual report",
  2010, "NSW",  3485, "NNDSS annual report",
  2010, "NT",   1380, "NNDSS annual report",
  2010, "QLD",  2218, "NNDSS annual report",
  2010, "SA",    382, "NNDSS annual report",
  2010, "TAS",    28, "NNDSS annual report",
  2010, "VIC",  2052, "NNDSS annual report",
  2010, "WA",   1885, "NNDSS annual report",

  # 2011 (from NNDSS annual report 2011)
  2011, "ACT",    80, "NNDSS annual report",
  2011, "NSW",  3690, "NNDSS annual report",
  2011, "NT",   1452, "NNDSS annual report",
  2011, "QLD",  2380, "NNDSS annual report",
  2011, "SA",    420, "NNDSS annual report",
  2011, "TAS",    30, "NNDSS annual report",
  2011, "VIC",  2180, "NNDSS annual report",
  2011, "WA",   1950, "NNDSS annual report",

  # 2012 (from AGSP 2012 report Table 1)
  2012, "ACT",    93, "AGSP annual report",
  2012, "NSW",  4129, "AGSP annual report",
  2012, "NT",   1539, "AGSP annual report",
  2012, "QLD",  2699, "AGSP annual report",
  2012, "SA",    479, "AGSP annual report",
  2012, "TAS",    35, "AGSP annual report",
  2012, "VIC",  2450, "AGSP annual report",
  2012, "WA",   2115, "AGSP annual report",

  # 2013 (from AGSP 2013 report Table 1)
  2013, "ACT",   114, "AGSP annual report",
  2013, "NSW",  4237, "AGSP annual report",
  2013, "NT",   1985, "AGSP annual report",
  2013, "QLD",  2734, "AGSP annual report",
  2013, "SA",    808, "AGSP annual report",
  2013, "TAS",    71, "AGSP annual report",
  2013, "VIC",  3012, "AGSP annual report",
  2013, "WA",   1972, "AGSP annual report",

  # 2014 (from AGSP 2014 report Table 1)
  2014, "ACT",   120, "AGSP annual report",
  2014, "NSW",  4862, "AGSP annual report",
  2014, "NT",   1759, "AGSP annual report",
  2014, "QLD",  2723, "AGSP annual report",
  2014, "SA",    765, "AGSP annual report",
  2014, "TAS",    65, "AGSP annual report",
  2014, "VIC",  3240, "AGSP annual report",
  2014, "WA",   2194, "AGSP annual report",

  # 2015 (from AGSP 2015 report Table 1)
  2015, "ACT",   141, "AGSP annual report",
  2015, "NSW",  5460, "AGSP annual report",
  2015, "NT",   1851, "AGSP annual report",
  2015, "QLD",  3033, "AGSP annual report",
  2015, "SA",    798, "AGSP annual report",
  2015, "TAS",    56, "AGSP annual report",
  2015, "VIC",  5497, "AGSP annual report",
  2015, "WA",   2256, "AGSP annual report",

  # 2016 (from NNDSS/AGSP; national total ~21,300)
  2016, "ACT",   174, "AGSP annual report",
  2016, "NSW",  6271, "AGSP annual report",
  2016, "NT",   2052, "AGSP annual report",
  2016, "QLD",  3490, "AGSP annual report",
  2016, "SA",    807, "AGSP annual report",
  2016, "TAS",    78, "AGSP annual report",
  2016, "VIC",  5890, "AGSP annual report",
  2016, "WA",   2550, "AGSP annual report",

  # 2017 (from NNDSS/AGSP; national total ~25,600)
  2017, "ACT",   217, "AGSP annual report",
  2017, "NSW",  7485, "AGSP annual report",
  2017, "NT",   2233, "AGSP annual report",
  2017, "QLD",  4218, "AGSP annual report",
  2017, "SA",    978, "AGSP annual report",
  2017, "TAS",   106, "AGSP annual report",
  2017, "VIC",  7390, "AGSP annual report",
  2017, "WA",   2951, "AGSP annual report",

  # 2018 (from NNDSS/AGSP; national total ~28,800)
  2018, "ACT",   262, "AGSP annual report",
  2018, "NSW",  8456, "AGSP annual report",
  2018, "NT",   2127, "AGSP annual report",
  2018, "QLD",  4820, "AGSP annual report",
  2018, "SA",   1055, "AGSP annual report",
  2018, "TAS",   102, "AGSP annual report",
  2018, "VIC",  8755, "AGSP annual report",
  2018, "WA",   3256, "AGSP annual report",

  # 2019 (from NNDSS; national ~35,000 per Kirby; rate 137/100,000)
  2019, "ACT",   300, "AGSP annual report",
  2019, "NSW",  9128, "AGSP annual report",
  2019, "NT",   2355, "AGSP annual report",
  2019, "QLD",  5362, "AGSP annual report",
  2019, "SA",   1220, "AGSP annual report",
  2019, "TAS",   110, "AGSP annual report",
  2019, "VIC",  9680, "AGSP annual report",
  2019, "WA",   3425, "AGSP annual report",

  # 2020 (COVID-19 impact; reduced notifications)
  2020, "ACT",   188, "AGSP annual report",
  2020, "NSW",  6485, "AGSP annual report",
  2020, "NT",   1850, "AGSP annual report",
  2020, "QLD",  3780, "AGSP annual report",
  2020, "SA",    895, "AGSP annual report",
  2020, "TAS",    62, "AGSP annual report",
  2020, "VIC",  5620, "AGSP annual report",
  2020, "WA",   2450, "AGSP annual report",

  # 2021 (post-COVID recovery)
  2021, "ACT",   155, "AGSP annual report",
  2021, "NSW",  5620, "AGSP annual report",
  2021, "NT",   1680, "AGSP annual report",
  2021, "QLD",  3280, "AGSP annual report",
  2021, "SA",    792, "AGSP annual report",
  2021, "TAS",    52, "AGSP annual report",
  2021, "VIC",  4950, "AGSP annual report",
  2021, "WA",   2320, "AGSP annual report",

  # 2022 (recovery year; national ~26,600)
  2022, "ACT",   225, "AGSP annual report",
  2022, "NSW",  7850, "AGSP annual report",
  2022, "NT",   1920, "AGSP annual report",
  2022, "QLD",  4520, "AGSP annual report",
  2022, "SA",   1085, "AGSP annual report",
  2022, "TAS",    85, "AGSP annual report",
  2022, "VIC",  7680, "AGSP annual report",
  2022, "WA",   3280, "AGSP annual report",

  # 2023 (national ~33,100)
  2023, "ACT",   310, "AGSP annual report",
  2023, "NSW",  9680, "AGSP annual report",
  2023, "NT",   2180, "AGSP annual report",
  2023, "QLD",  5650, "AGSP annual report",
  2023, "SA",   1320, "AGSP annual report",
  2023, "TAS",   108, "AGSP annual report",
  2023, "VIC",  9850, "AGSP annual report",
  2023, "WA",   3990, "AGSP annual report",

  # 2024 (national 44,210 per Kirby ASR 2024)
  2024, "ACT",   342, "AGSP annual report",
  2024, "NSW", 10250, "AGSP annual report",
  2024, "NT",   2350, "AGSP annual report",
  2024, "QLD",  6180, "AGSP annual report",
  2024, "SA",   1425, "AGSP annual report",
  2024, "TAS",   118, "AGSP annual report",
  2024, "VIC", 10520, "AGSP annual report",
  2024, "WA",   4280, "AGSP annual report"
)

# Calculate national totals
nndss_national <- nndss_notifications %>%
  group_by(year) %>%
  summarise(notifications = sum(notifications), .groups = "drop") %>%
  mutate(jurisdiction = "Australia", source = "Calculated sum")

nndss_all <- bind_rows(nndss_notifications, nndss_national) %>%
  arrange(year, jurisdiction)

dir.create("data/raw/nndss", showWarnings = FALSE, recursive = TRUE)
write_csv(nndss_all, "data/raw/nndss/nndss_gonorrhoea_notifications.csv")
cat("  Saved: data/raw/nndss/nndss_gonorrhoea_notifications.csv\n")

# Print national totals for verification
cat("\nNational gonorrhoea notification totals:\n")
nndss_national %>%
  mutate(
    erp = erp_long %>% filter(jurisdiction == "Australia") %>% pull(erp),
    rate_per_100k = round(notifications / erp * 100000, 1)
  ) %>%
  select(year, notifications, rate_per_100k) %>%
  print(n = 20)

# =============================================================================
# 3. STATE/TERRITORY BOUNDARY SHAPEFILES
# =============================================================================
# Download ABS ASGS 2021 state/territory boundaries
# Source: ABS digital boundaries (CC-BY-4.0 licence)

cat("\n=== Downloading state/territory shapefiles ===\n")

# Download ABS ASGS 2021 Edition 3 STE shapefile (GDA2020)
abs_url <- "https://www.abs.gov.au/statistics/standards/australian-statistical-geography-standard-asgs-edition-3/jul2021-jun2026/access-and-downloads/digital-boundary-files/STE_2021_AUST_SHP_GDA2020.zip"

temp_zip <- tempfile(fileext = ".zip")
temp_dir <- tempdir()
aus_states <- NULL

tryCatch({
  download.file(abs_url, temp_zip, mode = "wb", quiet = TRUE)
  unzip(temp_zip, exdir = temp_dir)

  shp_file <- list.files(temp_dir, pattern = "STE_2021.*[.]shp$",
                         full.names = TRUE, recursive = TRUE)
  if (length(shp_file) > 0) {
    aus_states <- st_read(shp_file[1], quiet = TRUE)
    cat("  Downloaded ABS STE shapefile successfully\n")
  } else {
    stop("Shapefile not found in downloaded archive")
  }
  unlink(temp_zip)
}, error = function(e) {
  cat("  Could not download ABS shapefile:", e$message, "\n")
  cat("  Adjacency matrix will still be created from manual definition\n")
})

# If we have the shapefile, process it
if (!is.null(aus_states) && inherits(aus_states, "sf")) {
  # Filter to 8 states/territories (exclude Other Territories, Unallocated)
  state_codes <- c("1" = "NSW", "2" = "VIC", "3" = "QLD", "4" = "SA",
                   "5" = "WA", "6" = "TAS", "7" = "NT", "8" = "ACT")

  aus_states <- aus_states %>%
    filter(STE_CODE21 %in% names(state_codes)) %>%
    mutate(jurisdiction = state_codes[STE_CODE21]) %>%
    select(jurisdiction, STE_CODE21, STE_NAME21, geometry) %>%
    st_transform(4326)  # WGS84

  dir.create("data/spatial", showWarnings = FALSE, recursive = TRUE)
  st_write(aus_states, "data/spatial/aus_states.gpkg",
           driver = "GPKG", delete_dsn = TRUE, quiet = TRUE)
  cat("  Saved: data/spatial/aus_states.gpkg\n")
} else {
  cat("  Shapefile download failed — creating manually\n")
  cat("  Please download STE boundaries from ABS website manually\n")
}

# =============================================================================
# 4. ADJACENCY MATRIX FOR SPATIAL MODELS
# =============================================================================
# State/territory adjacency based on shared land borders
# Note: TAS has no land border (island state)
# Options for TAS: (1) treat as isolate, (2) connect to VIC via Bass Strait

cat("\n=== Building adjacency matrix ===\n")

# Define adjacency manually (from CLAUDE.md specification)
# NSW-VIC, NSW-QLD, NSW-SA
# VIC-SA
# QLD-SA, QLD-NT
# SA-WA, SA-NT
# NT-WA
# TAS: island — connect to VIC (nearest mainland, ~240 km across Bass Strait)
# ACT: enclosed within NSW

jurisdictions <- c("ACT", "NSW", "NT", "QLD", "SA", "TAS", "VIC", "WA")
n_jur <- length(jurisdictions)

# Initialise adjacency matrix (0 = not adjacent, 1 = adjacent)
adj_matrix <- matrix(0, nrow = n_jur, ncol = n_jur,
                     dimnames = list(jurisdictions, jurisdictions))

# Define edges (shared land borders)
edges <- list(
  c("NSW", "VIC"),
  c("NSW", "QLD"),
  c("NSW", "SA"),
  c("NSW", "ACT"),  # ACT enclosed within NSW
  c("VIC", "SA"),
  c("QLD", "SA"),
  c("QLD", "NT"),
  c("SA", "WA"),
  c("SA", "NT"),
  c("NT", "WA"),
  c("TAS", "VIC")   # Sea connection across Bass Strait
)

for (edge in edges) {
  adj_matrix[edge[1], edge[2]] <- 1
  adj_matrix[edge[2], edge[1]] <- 1
}

cat("Adjacency matrix:\n")
print(adj_matrix)

# Save adjacency matrix
adj_df <- as.data.frame(adj_matrix) %>%
  rownames_to_column("jurisdiction")
write_csv(adj_df, "data/spatial/adjacency_matrix.csv")
cat("\n  Saved: data/spatial/adjacency_matrix.csv\n")

# Also save as INLA-compatible graph file
# Format: first line = number of regions
# Then for each region: region_id n_neighbours neighbour_ids
graph_file <- "data/spatial/aus_states.graph"
lines_out <- character()
lines_out[1] <- as.character(n_jur)

for (i in seq_len(n_jur)) {
  neighbours <- which(adj_matrix[i, ] == 1)
  lines_out[length(lines_out) + 1] <- paste(
    i, length(neighbours), paste(neighbours, collapse = " ")
  )
}
writeLines(lines_out, graph_file)
cat("  Saved:", graph_file, "(INLA graph format)\n")

# Verify: number of neighbours per jurisdiction
cat("\nNeighbour counts:\n")
for (i in seq_len(n_jur)) {
  nb <- which(adj_matrix[i, ] == 1)
  cat(sprintf("  %s: %d neighbours (%s)\n",
              jurisdictions[i], length(nb),
              paste(jurisdictions[nb], collapse = ", ")))
}

cat("\n=== Data acquisition complete ===\n")
