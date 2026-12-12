# Data sources and provenance

Everything the app reads is under `data/` and is built by `scripts/build_*.py` from the files below. The app itself
never touches the network or the source folders. Source folders are read, never modified.

| Built file | Built by | Source | Origin and access |
|---|---|---|---|
| `data/atlas/atlas_county_panel.parquet`, `atlas_manifest.csv` | `build_atlas_panel.py --raw` | HW5 `data/raw/AP *.csv` (CDC NCHHSTP AtlasPlus county exports: HIV diagnoses and prevalence 2008-2024; chlamydia, gonorrhea, primary & secondary syphilis 2000-2023; 50 states + DC + PR) | Exported from https://www.cdc.gov/nchhstp/atlas/ for HW5 (files dated 2026-10-29). Puerto Rico is dropped (D-02). 334,434 county-year-measure rows |
| `data/geo/counties.geojson`, `county_info.parquet` | `build_reference.py` | HW5 `data/shapes/cb_2023_us_county_500k.zip`; ehe-dashboard `data/cb_2021_us_county_500k.zip` (the eight legacy Connecticut counties) | Census cartographic boundary files, https://www.census.gov/geographies/mapping-files/time-series/geo/cartographic-boundary.html |
| `data/geo/states.geojson` | `build_reference.py` | HW5 `data/shapes/cb_2021_us_state_500k.zip` | as above |
| `data/geo/adjacency.parquet`, `data/reference/county_adjacency2025.txt` | `build_reference.py --adjacency` | Census county adjacency file, 2025 (`county_adjacency2025.txt`) | https://www.census.gov/geographies/reference-files/time-series/geo/county-adjacency.html; downloaded by Seth 2026-11-11 for TDA-EHE (`Data/reference/`), copied here as a data file. Legacy-CT edges are added from the 2021 polygons (D-07) |
| `data/ehe/ehe_counties.parquet`, `ehe_cbos.parquet`, `ehe_state_tiers.parquet` | `build_reference.py` | ehe-dashboard `data/ehe_counties.parquet`, `ehe_cbos.parquet`, `ehe_counties_2020census_1.xlsx` (sheet `_Tiers`) | Extracts of the PS21-2102 workbook: public data assembled by Seth. Published in the data release (D-62, replacing D-19); never committed to git |
| `data/population/county_population.parquet`, `state_population.parquet` | `build_population.py` | AtlasPlus panel (implied denominators); ehe-dashboard 2020 Census counts (workbook); ACS 5-year B01003 cache (`data/cache/acs/acs5_population_2023.parquet` in ehe-dashboard) | ACS: https://api.census.gov/data/<year>/acs/acs5, 2010-2024, fetched 2026-11-18 into this project's `data/cache/acs/` (D-05, D-26) |
| `data/reference/default_regions.json` | `build_reference.py` | Paper STI Index v2 California regions (R1 Superior, R2 Bay Area, R3 Central, R4 South) | Paper STI Index `R/STI_index_v2.r` region definitions |
| `www/topojson/usa_110m.json` | `build_reference.py` | ehe-dashboard `www/topojson/usa_110m.json` | us-atlas 110m (national state outline for the population tab) |

## Test fixtures (`tests/fixtures/`)

| File | Source |
|---|---|
| `hw5_wi_backtest.parquet` | Output of HW5 `cs715-db-shiny.py` `run_backtest` for Wisconsin (HIV diagnoses Ridge; gonorrhea LASSO), generated 2026-11-18 |
| `r_ca_sti_index.parquet` | Paper STI Index `atlas_pipeline/data/ca_sti_index.parquet` (columns fips, disease, year, rate, w, w_state) |
| `results_cr2.csv`, `results_robustness.csv`, `results_2024_crosssection.csv`, `tableA1_forecast_backtest.csv` | Paper STI Index `tables/sti_index/` (R outputs, v2) |

## Notes and known gaps

* ACS 5-year B01003 county totals 2010-2024 were fetched by Seth on his Mac on 2026-11-18
  (`--fetch-acs 2010-2024`; Claude's shells cannot reach api.census.gov) into `data/cache/acs/`.
  Retired codes are recoded in the parquet (D-28): 46113 Shannon SD → 46102 Oglala Lakota and 02270 Wade Hampton AK →
  02158 Kusilvak (renamed 2015, same boundaries); 51515 Bedford city VA added into 51019 Bedford County for 2010-2013
  (merged 2013). 02261 Valdez-Cordova AK (split 2019) keeps its code: apportioning it would invent data.
* AtlasPlus suppresses every county HIV value in Alaska; the app says so instead of fitting.
* AtlasPlus itself still uses three pre-2008 Alaska codes (02201, 02232, 02280) and 02261 Valdez-Cordova, which the
  2023 county map cannot draw; they appear in tables but not on maps (Alaska only).

## Rebuilding `data/` from the original source folders (maintainer only)

Moved here from the README on 2026-12-12; for anyone else, `Data Reconstruction Kit/README.md` rebuilds the data
release from the public sources.

Only needed if a source changes. The build scripts need the `build` dependency group (`uv sync --group build`). The
source folders as they were on 2026-11-18 (OneDrive must have the files downloaded):

```bash
OD="$HOME/Library/CloudStorage/OneDrive-UWM/PhD Files"
HW5="$OD/_Files by Semester/_Fall 2026/COMPSCI 715/Assignments/HW5"
#   data/raw/AP *.csv; data/shapes/cb_2023_us_county_500k.zip, cb_2021_us_state_500k.zip
EHE="$OD/_Dissertation Files/Paper 1 - PS21-2102 and HIV Outcomes/ehe-dashboard-shiny"
#   data/ehe_counties*.{parquet,xlsx}, ehe_cbos.parquet, cb_2021_us_county_500k.zip, data/cache/acs/,
#   www/topojson/usa_110m.json
ADJ=data/reference/county_adjacency2025.txt        # Census county adjacency file (kept in data/reference)

uv run python scripts/build_atlas_panel.py --raw "$HW5/data/raw"
uv run python scripts/build_reference.py  --hw5 "$HW5" --ehe-dashboard "$EHE" --adjacency "$ADJ"
uv run python scripts/build_population.py --ehe-dashboard "$EHE"
# ACS 5-year county totals (2010-2024 already cached in data/cache/acs/). Newer releases need the network and a Census
# API key in CENSUS_API_KEY or "$EHE/secrets.toml"; the key is never printed or written anywhere. Run in macOS Terminal.
uv run python scripts/build_population.py --ehe-dashboard "$EHE" --fetch-acs 2025
uv run python scripts/export_methods.py           # refresh docs/METHODS.md after editing stif/methods.py
```

A rebuild from the same sources reproduces every file in `data/` exactly (checked 2026-11-18).
Provenance of each source is in the tables above.
