# Data dictionary

All files are under `data/` (git-ignored; rebuilt by `scripts/build_*.py`, see README). FIPS codes are 5-character
strings; states are USPS codes. Rates are per 100,000.

## `atlas/atlas_county_panel.parquet` — one row per county × measure × year (334,434 rows)

| Column | Type | Meaning |
|---|---|---|
| `state` | str | USPS code (50 states + DC) |
| `fips` | str | county FIPS (Connecticut: legacy counties 09001-09015 and planning regions 09110-09190, by year) |
| `county` | str | county name as AtlasPlus writes it |
| `disease` | str | `hiv_diagnoses`, `hiv_prevalence` (2008-2024; denominator 13+), `chlamydia`, `gonorrhea`, `syphilis` (primary & secondary; 2000-2023; total population) |
| `year` | int16 | calendar year |
| `cases` | float | published count; NaN when suppressed or not available (never zero-filled) |
| `rate` | float | published rate per 100,000; NaN as above |
| `cases_flag`, `rate_flag` | str | AtlasPlus text: `Data suppressed`, `Data not available`, or empty |
| `obs_status` | category | **unit-level status**: `positive` (count > 0), `zero`, `suppressed`, `not_available` |
| `cases_lo`, `cases_hi` | Float64 | count interval: [1, 4] for suppressed HIV; equal to `cases` when published; NA for STI suppression and not-available |
| `prev_status` | category | the same county-measure's status the year before (NA in the first year) |
| `status_changed` | bool | `obs_status` differs from `prev_status` |
| `run_length` | int | consecutive years (including this one) with the current status |
| `source_file` | str | raw CSV the row came from |

`atlas_manifest.csv`: per state × measure, rows, counties, first/last year and the share of each status.

Derived in memory (`stif/data.py`, `suppression.apply_mode`): `pop_total`, `pop13` (AtlasPlus-implied denominators),
`population` (the measure's own denominator), `rate_used` (the rate after the suppression toggle) and `is_bound`
(True where `rate_used` is a bound, not data).

## `population/county_population.parquet` — long: one row per county × year × source

| Column | Meaning |
|---|---|
| `fips`, `state`, `year` | keys |
| `source` | `atlas_total` (2000-2024), `atlas_13plus` (2008-2024), `census2020` (2020), `acs5` (2010-2024, 5-year period estimates labelled by their last year; legacy CT counties through 2021, planning regions from 2022) |
| `population` | persons |
| `method` | `recoded` (ACS value of a renamed county under its current code: 46113 → 46102, 02270 → 02158), `merged` (ACS Bedford County 51019 plus Bedford city 51515, 2010-2013), `implied` (10^5 × cases / rate, median over the STIs for totals, prevalence then diagnoses for 13+), `interpolated` (log-linear within the county), `carried` (held flat beyond the observed span, e.g. totals in 2024), `state_share` (total × the state's median 13+ share where HIV is never published), `published` (Census, ACS) |

Alaska has no `atlas_13plus` rows at all: every county HIV value is suppressed, so there is neither an implied 13+ denominator nor a state share to borrow.

## `population/state_population.parquet` — one row per state × source × year

`population` and `counties` are sums/counts of the county table; `ehe_status`, `n_ehe_counties`,
`largest_non_ehe_county`, `largest_non_ehe_pop` come from the PS21-2102 workbook's `_Tiers` sheet (not used by the app since 2.0.0, D-87).

## `geo/`

| File | Content |
|---|---|
| `counties.geojson` | 2023 cartographic-boundary counties (simplified 0.005°) plus the eight legacy CT counties from 2021; property `vintage` |
| `states.geojson` | state outlines (2021) |
| `county_info.parquet` | `fips, state, county, vintage, lon, lat` (polygon centroid), `area_km2` |
| `adjacency.parquet` | `fips, nbr, length_m` (shared boundary length), `source` (`census_2025` or `polygon_2021` for legacy CT); both directions |

## `ehe/` (in data release v1.0.0; not read by the app since 2.0.0, D-87)

| File | Columns |
|---|---|
| `ehe_counties.parquet` | `GEOID, state, county_name, population_2020, ehe` (1 = EHE Phase I county), `rural` (1 = rural-burden state county), `cbo_count`, `high_pop` |
| `ehe_cbos.parquet` | `cbo_name, county, state, jurisdiction, GEOID, population_2020` (the PS21-2102 awardees) |
| `ehe_state_tiers.parquet` | `state, state_name, ehe_status, n_counties, n_ehe_counties, population_2020_census, largest_non_ehe_county, largest_non_ehe_pop` |

## `reference/`

`default_regions.json` (California's four default regions and their names; Mono County in R3, which the app's
preset moves to R4, D-71), `county_adjacency2025.txt` (the Census file the
adjacency is built from).

## `reports/` (git-ignored)

`<timestamp>_<kind>_<state>_<hash>.pdf` and `.json` (the full configuration record), and `report_log.jsonl` (one JSON
record per line, newest last). Record fields: `report_type, state, counties_summary, counties, regional_assignments,
excluded_counties, regional_assignments_used, index_base_year, weighting, suppression_mode, model_specifications,
evaluation_period, app_version, hash_version, data_versions, config_hash, generated, pdf`, and for forecast reports
`report_sections`. The hash covers the configuration and the data-file versions, not `generated` or `pdf`, so the same configuration on the same data always
hashes the same. `app_version` is the release that built the report; inside the hash it is replaced by the frozen
stamp `hash_version`, so a new release does not change a configuration's hash (D-56). Records from before
D-56 have no `hash_version` and are hashed with their own `app_version`; `reports.record_hash(rec)` verifies either.
`data_versions` (D-59): since v1.6.0 (stamp 1.6.0) each data file's `"sha256:<64 hex>"`, the SHA-256 of its bytes, or
`"missing"`; before, its modification time in the computer's local time zone (stamp 1.4.0 and earlier). Index records
since v1.6.0 also carry `model_specifications.regression_twfe`, the two-way fixed-effects model reported with every run
(D-60).
