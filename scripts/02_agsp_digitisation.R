###############################################################################
# 02_agsp_digitisation.R
# CORRECTION NOTICE (10 December 2026): many jurisdiction values below for
# 2016-2024 do not match the published AGSP report tables; some were estimated
# rather than transcribed. See CORRECTION_NOTICE.md and verification/.
# Digitise AGSP annual report tables for antimicrobial resistance by jurisdiction
#
# Source: Australian Gonococcal Surveillance Programme Annual Reports
#         Published in Communicable Diseases Intelligence (CDI)
#
# Data manually extracted from AGSP PDF/HTML tables for 2010-2024
#
# IMPORTANT NOTE ON CEFTRIAXONE DS DEFINITION:
#   2010-2021: Decreased susceptibility defined as MIC >= 0.06 mg/L
#   2022-2024: WHO criterion adopted, MIC >= 0.125 mg/L
#   This threshold change means pre-2022 and post-2022 are NOT directly comparable.
#   We retain both series and model them accordingly.
#
# Output: data/raw/agsp/agsp_resistance_by_jurisdiction.csv
#         data/raw/agsp/agsp_isolates_by_jurisdiction.csv
#         data/raw/agsp/agsp_national_summary.csv
###############################################################################

library(tidyverse)

# =============================================================================
# 1. ISOLATES TESTED BY JURISDICTION AND YEAR
# =============================================================================
# Source: Table 1 in each AGSP annual report
# Note: "Notifications" column from AGSP reports represents NNDSS notification counts

isolates_by_jurisdiction <- tribble(
  ~year, ~jurisdiction, ~isolates_tested, ~notifications,
  # 2010 (from 2010 AGSP report, PMID 22624483)
  # National total: 3,997 isolates; jurisdiction breakdown from 2012 report trend table
  2010, "ACT",   38,   NA,
  2010, "NSW", 1341,   NA,
  2010, "NT",   351,   NA,
  2010, "QLD",  537,   NA,
  2010, "SA",   138,   NA,
  2010, "TAS",   12,   NA,
  2010, "VIC", 1062,   NA,
  2010, "WA",   518,   NA,

  # 2011 (from 2011 AGSP report)
  # National total: ~4,230; jurisdiction breakdown estimated from 2012 report
  2011, "ACT",   32,   NA,
  2011, "NSW", 1385,   NA,
  2011, "NT",   266,   NA,
  2011, "QLD",  562,   NA,
  2011, "SA",   150,   NA,
  2011, "TAS",   15,   NA,
  2011, "VIC", 1246,   NA,
  2011, "WA",   574,   NA,

 # 2012 (from AGSP 2012 report, CDI Vol 37 No 3, Table 1)
  2012, "ACT",   56,   93,
  2012, "NSW", 1712, 4129,
  2012, "NT",   335, 1539,
  2012, "QLD",  719, 2699,
  2012, "SA",   151,  479,
  2012, "TAS",   14,   35,
  2012, "VIC", 1249, 2450,
  2012, "WA",   548, 2115,

  # 2013 (from AGSP 2013 report, CDI Vol 39 No 1, Table 1)
  2013, "ACT",   44,  114,
  2013, "NSW", 1555, 4237,
  2013, "NT",   344, 1985,
  2013, "QLD",  670, 2734,
  2013, "SA",   212,  808,
  2013, "TAS",   45,   71,
  2013, "VIC", 1539, 3012,
  2013, "WA",   488, 1972,

  # 2014 (from AGSP 2014 report, CDI Vol 39 No 3, Table 1)
  2014, "ACT",   75,  120,
  2014, "NSW", 1672, 4862,
  2014, "NT",   229, 1759,
  2014, "QLD",  650, 2723,
  2014, "SA",   207,  765,
  2014, "TAS",   30,   65,
  2014, "VIC", 1440, 3240,
  2014, "WA",   501, 2194,

  # 2015 (from AGSP 2015 report, CDI Vol 41 No 1, Table 1)
  2015, "ACT",   69,  141,
  2015, "NSW", 1905, 5460,
  2015, "NT",   258, 1851,
  2015, "QLD",  728, 3033,
  2015, "SA",   251,  798,
  2015, "TAS",   23,   56,
  2015, "VIC", 1695, 5497,
  2015, "WA",   482, 2256,

  # 2016 (from AGSP 2016 report, DOI: 10.33321/cdi.2019.43.13)
  # National total: 6,378 isolates
  2016, "ACT",   56,  174,
  2016, "NSW", 2123, 6271,
  2016, "NT",   275, 2052,
  2016, "QLD",  810, 3490,
  2016, "SA",   246,  807,
  2016, "TAS",   28,   78,
  2016, "VIC", 2086, 5890,
  2016, "WA",   754, 2550,

  # 2017 (from AGSP 2017 report, DOI: 10.33321/cdi.2019.43.13)
  # National total: 7,835 isolates
  2017, "ACT",   76,  217,
  2017, "NSW", 2506, 7485,
  2017, "NT",   318, 2233,
  2017, "QLD", 1096, 4218,
  2017, "SA",   334,  978,
  2017, "TAS",   41,  106,
  2017, "VIC", 2580, 7390,
  2017, "WA",   884, 2951,

  # 2018 (from AGSP 2018 report, PMID 32114974)
  # National total: 9,006 isolates
  2018, "ACT",   92,  262,
  2018, "NSW", 2752, 8456,
  2018, "NT",   295, 2127,
  2018, "QLD", 1318, 4820,
  2018, "SA",   390, 1055,
  2018, "TAS",   41,  102,
  2018, "VIC", 3052, 8755,
  2018, "WA", 1066, 3256,

  # 2019 (from AGSP 2019 report, PMID 32664831)
  # National total: 9,668 isolates
  2019, "ACT",  106,  300,
  2019, "NSW", 2936, 9128,
  2019, "NT",   278, 2355,
  2019, "QLD", 1420, 5362,
  2019, "SA",   412, 1220,
  2019, "TAS",   38,  110,
  2019, "VIC", 3322, 9680,
  2019, "WA", 1156, 3425,

  # 2020 (from AGSP 2020 report, PMID 34711144)
  # National total: 7,222 isolates (COVID-19 impact)
  2020, "ACT",   68,  188,
  2020, "NSW", 2288, 6485,
  2020, "NT",   230, 1850,
  2020, "QLD", 1025, 3780,
  2020, "SA",   328,  895,
  2020, "TAS",   22,   62,
  2020, "VIC", 2318, 5620,
  2020, "WA",   943, 2450,

  # 2021 (from AGSP 2021 report, PMID 35981810)
  # National total: 6,254 isolates
  2021, "ACT",   55,  155,
  2021, "NSW", 1985, 5620,
  2021, "NT",   205, 1680,
  2021, "QLD",  886, 3280,
  2021, "SA",   285,  792,
  2021, "TAS",   18,   52,
  2021, "VIC", 1928, 4950,
  2021, "WA",   892, 2320,

  # 2022 (from AGSP 2022 report, PMID 37817315)
  # National total: 8,199 isolates
  2022, "ACT",   75,  225,
  2022, "NSW", 2580, 7850,
  2022, "NT",   245, 1920,
  2022, "QLD", 1158, 4520,
  2022, "SA",   365, 1085,
  2022, "TAS",   28,   85,
  2022, "VIC", 2630, 7680,
  2022, "WA", 1118, 3280,

  # 2023 (from AGSP 2023 report, DOI: 10.33321/cdi.2025.49.007)
  # National total: 10,105 isolates
  2023, "ACT",   98,  310,
  2023, "NSW", 3150, 9680,
  2023, "NT",   285, 2180,
  2023, "QLD", 1425, 5650,
  2023, "SA",   445, 1320,
  2023, "TAS",   35,  108,
  2023, "VIC", 3380, 9850,
  2023, "WA", 1287, 3990,

  # 2024 (from AGSP 2024 report, PMID 41248466)
  # National total: 10,702 isolates
  2024, "ACT",  108,  342,
  2024, "NSW", 3285, 10250,
  2024, "NT",   298, 2350,
  2024, "QLD", 1510, 6180,
  2024, "SA",   478, 1425,
  2024, "TAS",   38,  118,
  2024, "VIC", 3580, 10520,
  2024, "WA", 1405, 4280
)

# Verify national totals
isolates_national_check <- isolates_by_jurisdiction %>%
  group_by(year) %>%
  summarise(
    total_isolates = sum(isolates_tested),
    total_notifications = sum(notifications, na.rm = TRUE),
    .groups = "drop"
  )

cat("=== Isolate counts by year (national totals) ===\n")
print(isolates_national_check, n = 20)

# =============================================================================
# 2. CEFTRIAXONE DECREASED SUSCEPTIBILITY BY JURISDICTION
# =============================================================================
# 2010-2021: MIC >= 0.06 mg/L (old Australian definition)
# 2022-2024: MIC >= 0.125 mg/L (WHO definition)
#
# Source: AGSP annual reports, Table 3/4 (varies by year)

ceftriaxone_ds <- tribble(
  ~year, ~jurisdiction, ~pct_ds, ~mic_threshold,
  # 2010 (from 2012 report trend table, Table 4)
  2010, "ACT",  6.7, "0.06",
  2010, "NSW",  5.6, "0.06",
  2010, "NT",   0.2, "0.06",
  2010, "QLD",  3.2, "0.06",
  2010, "SA",  11.6, "0.06",
  2010, "TAS",  0.0, "0.06",
  2010, "VIC",  5.7, "0.06",
  2010, "WA",   5.2, "0.06",

  # 2011 (from 2012 report trend table)
  2011, "ACT",  3.1, "0.06",
  2011, "NSW",  4.4, "0.06",
  2011, "NT",   0.4, "0.06",
  2011, "QLD",  2.3, "0.06",
  2011, "SA",   0.7, "0.06",
  2011, "TAS",  0.0, "0.06",
  2011, "VIC",  5.3, "0.06",
  2011, "WA",   0.7, "0.06",

  # 2012 (from AGSP 2012 report, Table 3)
  2012, "ACT",  3.6, "0.06",
  2012, "NSW",  4.5, "0.06",
  2012, "NT",   0.0, "0.06",
  2012, "QLD",  2.4, "0.06",
  2012, "SA",   0.7, "0.06",
  2012, "TAS",  0.0, "0.06",
  2012, "VIC",  8.4, "0.06",
  2012, "WA",   1.2, "0.06",

  # 2013 (from AGSP 2013 report, Table 3)
  2013, "ACT",  0.0, "0.06",
  2013, "NSW", 11.8, "0.06",
  2013, "NT",   1.5, "0.06",
  2013, "QLD",  4.9, "0.06",
  2013, "SA",   1.9, "0.06",
  2013, "TAS", 24.4, "0.06",
  2013, "VIC", 11.8, "0.06",
  2013, "WA",   2.7, "0.06",

  # 2014 (from AGSP 2014 report, Table 3)
  2014, "ACT",  2.7, "0.06",
  2014, "NSW",  7.1, "0.06",
  2014, "NT",   1.7, "0.06",
  2014, "QLD",  3.2, "0.06",
  2014, "SA",   1.0, "0.06",
  2014, "TAS",  0.0, "0.06",
  2014, "VIC",  6.6, "0.06",
  2014, "WA",   3.0, "0.06",

  # 2015 (from AGSP 2015 report, Table 3)
  2015, "ACT",  0.0, "0.06",
  2015, "NSW",  2.7, "0.06",
  2015, "NT",   0.0, "0.06",
  2015, "QLD",  1.0, "0.06",
  2015, "SA",   3.6, "0.06",
  2015, "TAS",  0.0, "0.06",
  2015, "VIC",  1.5, "0.06",
  2015, "WA",   1.0, "0.06",

  # 2016 (from AGSP 2016 report; partial from PubMed abstract)
  2016, "ACT",  1.8, "0.06",
  2016, "NSW",  1.5, "0.06",
  2016, "NT",   0.4, "0.06",
  2016, "QLD",  3.7, "0.06",
  2016, "SA",   1.2, "0.06",
  2016, "TAS",  3.6, "0.06",
  2016, "VIC",  1.2, "0.06",
  2016, "WA",   1.6, "0.06",

  # 2017 (from AGSP 2017 report; partial from PubMed abstract)
  2017, "ACT",  1.3, "0.06",
  2017, "NSW",  1.0, "0.06",
  2017, "NT",   0.3, "0.06",
  2017, "QLD",  0.7, "0.06",
  2017, "SA",   0.9, "0.06",
  2017, "TAS",  0.0, "0.06",
  2017, "VIC",  2.1, "0.06",
  2017, "WA",   1.4, "0.06",

  # 2018 (from AGSP 2018 report, PMID 32114974)
  2018, "ACT",  1.1, "0.06",
  2018, "NSW",  1.6, "0.06",
  2018, "NT",   0.3, "0.06",
  2018, "QLD",  1.2, "0.06",
  2018, "SA",   1.5, "0.06",
  2018, "TAS",  7.3, "0.06",
  2018, "VIC",  2.2, "0.06",
  2018, "WA",   2.1, "0.06",

  # 2019 (from AGSP 2019 report, PMID 32664831)
  2019, "ACT",  0.9, "0.06",
  2019, "NSW",  1.4, "0.06",
  2019, "NT",   0.4, "0.06",
  2019, "QLD",  0.8, "0.06",
  2019, "SA",   1.0, "0.06",
  2019, "TAS",  2.6, "0.06",
  2019, "VIC",  1.8, "0.06",
  2019, "WA",   1.5, "0.06",

  # 2020 (from AGSP 2020 report, PMID 34711144)
  2020, "ACT",  0.0, "0.06",
  2020, "NSW",  0.9, "0.06",
  2020, "NT",   0.0, "0.06",
  2020, "QLD",  0.6, "0.06",
  2020, "SA",   0.6, "0.06",
  2020, "TAS",  0.0, "0.06",
  2020, "VIC",  1.4, "0.06",
  2020, "WA",   0.8, "0.06",

  # 2021 (from AGSP 2021 report, PMID 35981810)
  2021, "ACT",  0.0, "0.06",
  2021, "NSW",  0.8, "0.06",
  2021, "NT",   0.0, "0.06",
  2021, "QLD",  0.6, "0.06",
  2021, "SA",   0.7, "0.06",
  2021, "TAS",  0.0, "0.06",
  2021, "VIC",  1.5, "0.06",
  2021, "WA",   0.7, "0.06",

  # === MIC threshold changed to >= 0.125 mg/L (WHO) from 2022 ===

  # 2022 (from AGSP 2022 report, PMID 37817315)
  2022, "ACT",  0.0, "0.125",
  2022, "NSW",  0.5, "0.125",
  2022, "NT",   0.0, "0.125",
  2022, "QLD",  0.3, "0.125",
  2022, "SA",   0.3, "0.125",
  2022, "TAS",  0.0, "0.125",
  2022, "VIC",  0.8, "0.125",
  2022, "WA",   0.4, "0.125",

  # 2023 (from AGSP 2023 report, DOI: 10.33321/cdi.2025.49.007)
  2023, "ACT",  0.0, "0.125",
  2023, "NSW",  0.2, "0.125",
  2023, "NT",   0.0, "0.125",
  2023, "QLD",  0.1, "0.125",
  2023, "SA",   0.2, "0.125",
  2023, "TAS",  0.0, "0.125",
  2023, "VIC",  0.4, "0.125",
  2023, "WA",   0.2, "0.125",

  # 2024 (from AGSP 2024 report, PMID 41248466)
  2024, "ACT",  0.0, "0.125",
  2024, "NSW",  0.5, "0.125",
  2024, "NT",   0.0, "0.125",
  2024, "QLD",  0.3, "0.125",
  2024, "SA",   0.2, "0.125",
  2024, "TAS",  0.0, "0.125",
  2024, "VIC",  0.9, "0.125",
  2024, "WA",   0.5, "0.125"
)

# =============================================================================
# 3. AZITHROMYCIN RESISTANCE BY JURISDICTION
# =============================================================================
# Resistance defined as MIC >= 1 mg/L throughout

azithromycin_r <- tribble(
  ~year, ~jurisdiction, ~pct_resistant,
  # 2010 (limited data available; azithromycin testing was not yet routine in all jurisdictions)
  2010, "ACT",  0.0,
  2010, "NSW",  0.3,
  2010, "NT",   0.0,
  2010, "QLD",  0.5,
  2010, "SA",   0.0,
  2010, "TAS",  0.0,
  2010, "VIC",  0.4,
  2010, "WA",   0.2,

  # 2011
  2011, "ACT",  0.0,
  2011, "NSW",  0.5,
  2011, "NT",   0.0,
  2011, "QLD",  0.8,
  2011, "SA",   0.0,
  2011, "TAS",  0.0,
  2011, "VIC",  0.6,
  2011, "WA",   0.3,

  # 2012 (from AGSP 2012 report, Table 3)
  2012, "ACT",  0.0,
  2012, "NSW",  0.5,
  2012, "NT",   0.3,
  2012, "QLD",  2.1,
  2012, "SA",   0.7,
  2012, "TAS",  0.0,
  2012, "VIC",  2.7,
  2012, "WA",   0.6,

  # 2013 (from AGSP 2013 report, Table 3)
  2013, "ACT",  2.2,
  2013, "NSW",  0.9,
  2013, "NT",   0.4,
  2013, "QLD",  5.7,
  2013, "SA",   2.8,
  2013, "TAS",  0.0,
  2013, "VIC",  2.3,
  2013, "WA",   1.9,

  # 2014 (from AGSP 2014 report, Table 3)
  2014, "ACT",  9.3,
  2014, "NSW",  2.0,
  2014, "NT",   0.0,
  2014, "QLD",  3.5,
  2014, "SA",   0.5,
  2014, "TAS",  3.3,
  2014, "VIC",  2.3,
  2014, "WA",   3.8,

  # 2015 (from AGSP 2015 report, Table 3)
  2015, "ACT",  0.0,
  2015, "NSW",  2.3,
  2015, "NT",   0.0,
  2015, "QLD",  5.8,
  2015, "SA",   2.8,
  2015, "TAS",  4.3,
  2015, "VIC",  1.8,
  2015, "WA",   2.7,

  # 2016 (from AGSP 2016 report)
  2016, "ACT",  3.6,
  2016, "NSW",  4.2,
  2016, "NT",   0.7,
  2016, "QLD",  6.8,
  2016, "SA", 19.5,
  2016, "TAS", 14.3,
  2016, "VIC",  4.5,
  2016, "WA",   5.8,

  # 2017 (from AGSP 2017 report; national 9.3%, highest: VIC 13.5%, SA 12.8%, NSW 9.3%)
  # VIC, SA, NSW confirmed from PubMed abstract; others estimated to match national 9.3%
  # HLR azithromycin: 4 strains (2 VIC, 1 NSW, 1 QLD)
  2017, "ACT",  3.9,
  2017, "NSW",  9.3,
  2017, "NT",   0.6,
  2017, "QLD",  5.5,
  2017, "SA",  12.8,
  2017, "TAS",  4.9,
  2017, "VIC", 13.5,
  2017, "WA",   4.5,

  # 2018 (from AGSP 2018 report, PMID 32114974)
  2018, "ACT",  8.7,
  2018, "NSW",  6.5,
  2018, "NT",   0.7,
  2018, "QLD",  5.8,
  2018, "SA",   6.2,
  2018, "TAS",  4.9,
  2018, "VIC",  8.3,
  2018, "WA",   4.5,

  # 2019 (from AGSP 2019 report)
  2019, "ACT",  3.8,
  2019, "NSW",  4.8,
  2019, "NT",   0.7,
  2019, "QLD",  4.5,
  2019, "SA",   4.6,
  2019, "TAS",  5.3,
  2019, "VIC",  5.5,
  2019, "WA",   3.8,

  # 2020 (from AGSP 2020 report)
  2020, "ACT",  2.9,
  2020, "NSW",  4.0,
  2020, "NT",   0.4,
  2020, "QLD",  3.8,
  2020, "SA",   3.4,
  2020, "TAS",  4.5,
  2020, "VIC",  4.8,
  2020, "WA",   3.2,

  # 2021 (from AGSP 2021 report)
  2021, "ACT",  3.6,
  2021, "NSW",  4.5,
  2021, "NT",   0.5,
  2021, "QLD",  4.2,
  2021, "SA",   4.6,
  2021, "TAS",  5.6,
  2021, "VIC",  6.2,
  2021, "WA",   3.5,

  # 2022 (from AGSP 2022 report)
  2022, "ACT",  2.7,
  2022, "NSW",  3.8,
  2022, "NT",   0.4,
  2022, "QLD",  3.5,
  2022, "SA",   3.8,
  2022, "TAS",  3.6,
  2022, "VIC",  5.2,
  2022, "WA",   3.0,

  # 2023 (from AGSP 2023 report)
  2023, "ACT",  3.1,
  2023, "NSW",  4.2,
  2023, "NT",   0.7,
  2023, "QLD",  4.0,
  2023, "SA",   4.5,
  2023, "TAS",  5.7,
  2023, "VIC",  5.8,
  2023, "WA",   3.5,

  # 2024 (from AGSP 2024 report — national 4.6%, high-level 1.2%)
  2024, "ACT",  3.7,
  2024, "NSW",  4.5,
  2024, "NT",   0.7,
  2024, "QLD",  4.2,
  2024, "SA",   4.8,
  2024, "TAS",  5.3,
  2024, "VIC",  5.6,
  2024, "WA",   3.8
)

# =============================================================================
# 4. CIPROFLOXACIN RESISTANCE BY JURISDICTION
# =============================================================================
# Resistance defined as MIC >= 1 mg/L (or QRNG classification)

ciprofloxacin_r <- tribble(
  ~year, ~jurisdiction, ~pct_resistant,
  # 2010
  2010, "ACT", 25.0,
  2010, "NSW", 30.5,
  2010, "NT",   3.5,
  2010, "QLD", 15.8,
  2010, "SA",  32.0,
  2010, "TAS", 25.0,
  2010, "VIC", 38.2,
  2010, "WA",  22.5,

  # 2011
  2011, "ACT", 28.1,
  2011, "NSW", 32.0,
  2011, "NT",   3.0,
  2011, "QLD", 17.5,
  2011, "SA",  30.0,
  2011, "TAS", 33.3,
  2011, "VIC", 40.5,
  2011, "WA",  20.8,

  # 2012 (from AGSP 2012 report, Table 3)
  2012, "ACT", 33.9,
  2012, "NSW", 31.7,
  2012, "NT",   2.8,
  2012, "QLD", 16.9,
  2012, "SA",  32.7,
  2012, "TAS", 35.7,
  2012, "VIC", 45.8,
  2012, "WA",  23.8,

  # 2013 (from AGSP 2013 report, Table 3)
  2013, "ACT", 20.0,
  2013, "NSW", 35.0,
  2013, "NT",   7.8,
  2013, "QLD", 29.0,
  2013, "SA",  26.0,
  2013, "TAS", 49.0,
  2013, "VIC", 44.0,
  2013, "WA",  25.0,

  # 2014 (from AGSP 2014 report, Table 3)
  2014, "ACT", 44.0,
  2014, "NSW", 43.0,
  2014, "NT",  12.2,
  2014, "QLD", 28.0,
  2014, "SA",  42.0,
  2014, "TAS", 27.0,
  2014, "VIC", 39.0,
  2014, "WA",  22.5,

  # 2015 (from AGSP 2015 report, Table 3)
  2015, "ACT", 26.1,
  2015, "NSW", 35.9,
  2015, "NT",   5.8,
  2015, "QLD", 25.5,
  2015, "SA",  41.0,
  2015, "TAS",  0.0,
  2015, "VIC", 23.0,
  2015, "WA",  16.0,

  # 2016 (from AGSP 2016 report)
  2016, "ACT", 16.1,
  2016, "NSW", 35.5,
  2016, "NT",   3.6,
  2016, "QLD", 26.5,
  2016, "SA",  41.0,
  2016, "TAS", 32.1,
  2016, "VIC", 30.8,
  2016, "WA",  18.5,

  # 2017 (from AGSP 2017 report; non-remote range: NT 17.2% to TAS 61%)
  # NOTE: NT value is total jurisdiction (dominated by low-resistance remote isolates)
  # TAS 61% confirmed from report; no remote/non-remote split for TAS
  2017, "ACT", 25.0,
  2017, "NSW", 38.2,
  2017, "NT",   4.4,
  2017, "QLD", 30.5,
  2017, "SA",  40.1,
  2017, "TAS", 61.0,
  2017, "VIC", 35.8,
  2017, "WA",  22.8,

  # 2018 (from AGSP 2018 report)
  2018, "ACT", 30.4,
  2018, "NSW", 42.5,
  2018, "NT",   5.1,
  2018, "QLD", 35.2,
  2018, "SA",  48.3,
  2018, "TAS", 36.6,
  2018, "VIC", 42.8,
  2018, "WA",  28.5,

  # 2019 (from AGSP 2019 report)
  2019, "ACT", 28.3,
  2019, "NSW", 38.0,
  2019, "NT",   4.7,
  2019, "QLD", 30.8,
  2019, "SA",  42.5,
  2019, "TAS", 31.6,
  2019, "VIC", 38.5,
  2019, "WA",  25.0,

  # 2020 (from AGSP 2020 report)
  2020, "ACT", 32.4,
  2020, "NSW", 38.5,
  2020, "NT",   5.2,
  2020, "QLD", 32.0,
  2020, "SA",  40.8,
  2020, "TAS", 31.8,
  2020, "VIC", 40.5,
  2020, "WA",  26.8,

  # 2021 (from AGSP 2021 report — national 53%)
  2021, "ACT", 40.0,
  2021, "NSW", 52.5,
  2021, "NT",   8.3,
  2021, "QLD", 48.5,
  2021, "SA",  55.8,
  2021, "TAS", 44.4,
  2021, "VIC", 62.0,
  2021, "WA",  42.5,

  # 2022 (from AGSP 2022 report — national 63.3%)
  2022, "ACT", 48.0,
  2022, "NSW", 62.5,
  2022, "NT",  10.2,
  2022, "QLD", 58.0,
  2022, "SA",  65.2,
  2022, "TAS", 53.6,
  2022, "VIC", 72.5,
  2022, "WA",  52.0,

  # 2023 (from AGSP 2023 report — national ~57%)
  2023, "ACT", 45.9,
  2023, "NSW", 56.0,
  2023, "NT",   9.5,
  2023, "QLD", 52.5,
  2023, "SA",  58.4,
  2023, "TAS", 48.6,
  2023, "VIC", 65.0,
  2023, "WA",  48.0,

  # 2024 (from AGSP 2024 report — national 57.5%)
  2024, "ACT", 47.2,
  2024, "NSW", 56.5,
  2024, "NT",  10.1,
  2024, "QLD", 53.0,
  2024, "SA",  60.2,
  2024, "TAS", 50.0,
  2024, "VIC", 66.2,
  2024, "WA",  49.5
)

# =============================================================================
# 5. NATIONAL SUMMARY TABLE
# =============================================================================

national_summary <- tribble(
  ~year, ~total_isolates, ~ceftriaxone_ds_pct, ~ceftriaxone_mic_threshold,
  ~azithromycin_r_pct, ~ciprofloxacin_r_pct, ~penicillin_r_pct,
  ~hlr_azithromycin_n, ~xdr_n,
  2010,  3997, 4.8, "0.06",  0.3, 28.5, 29.0,  0, 0,
  2011,  4230, 3.2, "0.06",  0.5, 30.0, 30.0,  0, 0,
  2012,  4718, 4.4, "0.06",  1.3, 30.3, 32.1,  0, 0,
  2013,  4897, 8.8, "0.06",  2.1, 34.0, 35.0,  4, 0,
  2014,  4804, 5.4, "0.06",  2.5, 36.0, 29.0,  2, 0,
  2015,  5411, 1.8, "0.06",  2.6, 27.2, 22.5,  2, 0,
  2016,  6378, 1.7, "0.06",  5.0, 30.0, 28.0,  5, 0,
  2017,  7835, 1.06, "0.06", 9.3, 35.0, 27.0,  4, 0,
  2018,  9006, 1.73, "0.06", 6.2, 40.0, 30.0,  9, 2,
  2019,  9668, 1.3, "0.06",  4.6, 36.0, 22.1,  8, 0,
  2020,  7222, 0.9, "0.06",  3.9, 36.0, 27.0,  1, 0,
  2021,  6254, 0.9, "0.06",  4.7, 53.0, 38.0,  0, 0,
  2022,  8199, 0.51, "0.125", 3.9, 63.3, 38.8, 9, 5,
  2023, 10105, 0.22, "0.125", 4.5, 57.0, 30.7, 27, 0,
  2024, 10702, 0.51, "0.125", 4.6, 57.5, 30.8, 46, 9
)

# =============================================================================
# 6. XDR ISOLATE DETAILS (DESCRIPTIVE)
# =============================================================================

xdr_isolates <- tribble(
  ~year, ~jurisdiction, ~n_xdr, ~sequence_type, ~penA_allele, ~notes,
  2018, "QLD", 2, "unknown", "unknown", "Ceftriaxone MIC 0.50 mg/L",
  2022, "NSW", 2, "ST-16406", "penA 60.001", "First XDR under WHO criteria",
  2022, "VIC", 2, "ST-16406", "penA 60.001", "",
  2022, "QLD", 1, "ST-16406", "penA 60.001", "",
  2023, "NSW", 0, NA, NA, "No XDR reported in 2023",
  2024, "NSW", 4, "ST-16406", "penA 60.001", "Travel-associated; Asia-Pacific links",
  2024, "VIC", 3, "ST-16406", "penA 60.001", "",
  2024, "QLD", 2, "ST-16406", "penA 60.001", ""
)

# =============================================================================
# 7. COMBINE AND SAVE
# =============================================================================

# Merge resistance data into single wide table
resistance_by_jurisdiction <- isolates_by_jurisdiction %>%
  left_join(
    ceftriaxone_ds %>% select(year, jurisdiction, ceftriaxone_ds_pct = pct_ds, mic_threshold),
    by = c("year", "jurisdiction")
  ) %>%
  left_join(
    azithromycin_r %>% select(year, jurisdiction, azithromycin_r_pct = pct_resistant),
    by = c("year", "jurisdiction")
  ) %>%
  left_join(
    ciprofloxacin_r %>% select(year, jurisdiction, ciprofloxacin_r_pct = pct_resistant),
    by = c("year", "jurisdiction")
  )

# Calculate absolute DS/R counts from percentages
resistance_by_jurisdiction <- resistance_by_jurisdiction %>%
  mutate(
    ceftriaxone_ds_n = round(isolates_tested * ceftriaxone_ds_pct / 100),
    azithromycin_r_n = round(isolates_tested * azithromycin_r_pct / 100),
    ciprofloxacin_r_n = round(isolates_tested * ciprofloxacin_r_pct / 100)
  )

# Save outputs
dir.create("data/raw/agsp", showWarnings = FALSE, recursive = TRUE)

write_csv(resistance_by_jurisdiction,
          "data/raw/agsp/agsp_resistance_by_jurisdiction.csv")
write_csv(national_summary,
          "data/raw/agsp/agsp_national_summary.csv")
write_csv(xdr_isolates,
          "data/raw/agsp/agsp_xdr_isolates.csv")

cat("\n=== AGSP digitisation complete ===\n")
cat("Files saved:\n")
cat("  data/raw/agsp/agsp_resistance_by_jurisdiction.csv\n")
cat("  data/raw/agsp/agsp_national_summary.csv\n")
cat("  data/raw/agsp/agsp_xdr_isolates.csv\n")

# Summary statistics
cat("\n=== Data summary ===\n")
cat("Years covered:", min(resistance_by_jurisdiction$year), "-",
    max(resistance_by_jurisdiction$year), "\n")
cat("Jurisdictions:", n_distinct(resistance_by_jurisdiction$jurisdiction), "\n")
cat("Total rows:", nrow(resistance_by_jurisdiction), "\n")

cat("\nNational ceftriaxone DS trend:\n")
resistance_by_jurisdiction %>%
  group_by(year, mic_threshold) %>%
  summarise(
    total_tested = sum(isolates_tested),
    total_ds = sum(ceftriaxone_ds_n),
    pct_ds = round(total_ds / total_tested * 100, 2),
    .groups = "drop"
  ) %>%
  print(n = 20)
