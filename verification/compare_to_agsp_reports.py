"""Compare the repository's AGSP jurisdiction data with the published AGSP annual report tables.

Source values below are transcribed verbatim from:
  [R2023] Lahra MM, van Hal S, Hogan TR. Australian Gonococcal Surveillance Programme Annual Report, 2023.
          Commun Dis Intell (2018) 2025;49. doi:10.33321/cdi.2025.49.007
  [R2024] Australian Gonococcal Surveillance Programme Annual Report, 2024.
          Commun Dis Intell (2018) 2025;49. doi:10.33321/cdi.2025.49.056

Only jurisdictions reported as a single row in the source tables are compared
(ACT, NSW, QLD, SA, TAS, VIC). NT and WA are reported split into remote and
non-remote strata and are compared only where the source gives a whole-jurisdiction value.

Run from the repository root:  python3 verification/compare_to_agsp_reports.py
Writes verification/comparison_to_agsp_reports.csv and prints a summary.
"""
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
YEARS = list(range(2014, 2025))
J6 = ["ACT", "NSW", "QLD", "SA", "TAS", "VIC"]

# [R2024] Table 4: % of isolates with ceftriaxone MIC >= 0.064 mg/L, 2014-2024
CEF064 = {
    "ACT": [2.7, 0, 0.9, 0, 1.9, 0.5, 0, 0.5, 2.8, 0.4, 4.0],
    "NSW": [7.1, 2.7, 2.0, 0.5, 0.8, 1.2, 1.2, 0.9, 12, 6.6, 3.6],
    "QLD": [3.2, 1.0, 3.7, 0.9, 1.3, 1.0, 1.1, 0.4, 0.6, 2.1, 1.7],
    "SA": [1.0, 3.6, 0.6, 0.6, 1.3, 1.6, 0, 1.4, 3.9, 1.4, 1.5],
    "TAS": [0, 0, 3.6, 0, 7.3, 2.1, 0, 1.4, 0, 0, 1.1],
    "VIC": [6.6, 1.5, 1.1, 2.1, 3.2, 1.6, 1.1, 1.3, 3.3, 2.4, 3.3],
}
# [R2024] Table 6: % of isolates resistant to azithromycin, 2014-2024
AZI = {
    "ACT": [9.3, 0, 7.1, 2.1, 8.7, 7.1, 6.1, 3.2, 3.2, 1.9, 2.8],
    "NSW": [2.0, 2.3, 3.6, 9.3, 6.5, 6.0, 7.0, 9.9, 4.0, 4.6, 3.5],
    "QLD": [3.5, 5.8, 1.2, 4.9, 4.9, 1.9, 2.9, 1.2, 2.3, 2.7, 3.5],
    "SA": [0.5, 2.8, 19.5, 12.8, 3.0, 2.0, 0.3, 1.0, 0.7, 2.9, 4.6],
    "TAS": [3.3, 4.3, 14.3, 9.0, 6.0, 2.0, 0, 5.8, 5.2, 5.9, 4.5],
    "VIC": [2.3, 1.8, 5.4, 13.5, 8.3, 6.2, 1.7, 3.1, 5.8, 5.8, 6.2],
}
# [R2023] Table 1 / [R2024] Table 1: isolates tested and NNDSS notifications (whole jurisdictions)
ISO = {
    2023: {"ACT": 270, "NSW": 3588, "NT": 205, "QLD": 1534, "SA": 589, "TAS": 136, "VIC": 2745, "WA": 1038},
    2024: {"ACT": 248, "NSW": 3684, "NT": 175, "QLD": 1456, "SA": 658, "TAS": 88, "VIC": 3247, "WA": 1146},
}
NOTIF = {
    2023: {"ACT": 484, "NSW": 12457, "NT": 2482, "QLD": 7549, "SA": 2267, "TAS": 367, "VIC": 10090, "WA": 4733},
    2024: {"ACT": 473, "NSW": 14048, "NT": 2314, "QLD": 8374, "SA": 2474, "TAS": 330, "VIC": 11297, "WA": 5244},
}
# [R2023] and [R2024] Ceftriaxone section text: isolates with ceftriaxone MIC >= 0.125 mg/L by jurisdiction
# (jurisdictions not listed in the text had none; WA figures are non-remote WA)
DS125 = {
    2023: {"ACT": 0, "NSW": 8, "NT": 0, "QLD": 3, "SA": 1, "TAS": 0, "VIC": 8, "WA": 2},
    2024: {"ACT": 0, "NSW": 23, "NT": 0, "QLD": 4, "SA": 3, "TAS": 1, "VIC": 18, "WA": 6},
}

TOL_PCT = 0.15  # tolerance for rounding of percentages


def main() -> None:
    proj = pd.read_csv(ROOT / "data/raw/agsp/agsp_resistance_by_jurisdiction.csv")
    proj = proj.set_index(["year", "jurisdiction"])
    rows = []

    def add(measure, year, j, source_value, project_value, source_ref, tol):
        match = None
        if pd.notna(project_value):
            match = abs(float(project_value) - float(source_value)) <= tol
        rows.append(dict(measure=measure, year=year, jurisdiction=j, source_value=source_value,
                         repository_value=project_value, match=match, source=source_ref))

    for j in J6:
        for i, y in enumerate(YEARS):
            r = proj.loc[(y, j)]
            add("azithromycin_resistant_pct", y, j, AZI[j][i], r.azithromycin_r_pct, "R2024 Table 6", TOL_PCT)
            # Repository threshold is MIC >= 0.06 to 2021, so only those years are comparable with Table 4
            if y <= 2021:
                add("ceftriaxone_mic_ge_0.064_pct", y, j, CEF064[j][i], r.ceftriaxone_ds_pct, "R2024 Table 4", TOL_PCT)
    for y in (2023, 2024):
        ref = "R2023" if y == 2023 else "R2024"
        for j in ISO[y]:
            r = proj.loc[(y, j)]
            add("isolates_tested", y, j, ISO[y][j], r.isolates_tested, f"{ref} Table 1", 0)
            add("nndss_notifications", y, j, NOTIF[y][j], r.notifications, f"{ref} Table 1", 0)
            add("ceftriaxone_mic_ge_0.125_n", y, j, DS125[y][j], r.ceftriaxone_ds_n, f"{ref} Ceftriaxone text", 0)

    out = pd.DataFrame(rows)
    out.to_csv(ROOT / "verification/comparison_to_agsp_reports.csv", index=False)

    summ = (out.dropna(subset=["match"]).assign(match=lambda d: d["match"].astype(bool))
            .groupby(["measure", "year"])["match"].agg(["sum", "count"]))
    print(summ.to_string())
    for y in (2023, 2024):
        s = out[(out.year == y) & (out.measure == "nndss_notifications")]
        print(y, "notifications total: source", int(s.source_value.sum()), "repository", int(s.repository_value.sum()))
        s = out[(out.year == y) & (out.measure == "ceftriaxone_mic_ge_0.125_n")]
        print(y, "ceftriaxone MIC>=0.125 total: source", int(s.source_value.sum()), "repository", int(s.repository_value.sum()))


if __name__ == "__main__":
    main()
