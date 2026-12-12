# Shiny-HIV Data Reconstruction Kit

Everything needed to rebuild, from the public sources, the data files the Shiny-HIV app reads (data release
`shiny-hiv/v1.0.0`): the CDC AtlasPlus county panel, county and state population, county geography and adjacency,
the EHE / PS21-2102 extracts and the default California regions. The kit holds code and instructions only; no data.

**If you only want the data**, you do not need this kit: the published release is at
`https://pub-d10927e51f394326bd9e45b781816306.r2.dev/shiny-hiv/v1.0.0/<path>` (file list and SHA-256 sums in
`release_manifest_v1.0.0.json`), and the app fetches it itself (`DATA_MODE=remote`).

## What gets built

| File (under `data/`) | Built by | From |
|---|---|---|
| `atlas/atlas_county_panel.parquet`, `atlas/atlas_manifest.csv` | `build_atlas_panel.py` | AtlasPlus exports (step 1) |
| `geo/counties.geojson`, `geo/states.geojson`, `geo/county_info.parquet` | `build_reference.py` | Census cartographic boundary files (step 2) |
| `geo/adjacency.parquet`, `reference/county_adjacency2025.txt` | `build_reference.py` | Census county adjacency file 2025 (step 2) |
| `ehe/ehe_counties.parquet`, `ehe/ehe_cbos.parquet`, `ehe/ehe_state_tiers.parquet` | `build_reference.py` | PS21-2102 workbook, or its published extracts (step 3) |
| `reference/default_regions.json` | `build_reference.py` | the AtlasPlus panel + Paper STI Index v2 regions (in the code) |
| `population/county_population.parquet`, `population/state_population.parquet` | `build_population.py` | AtlasPlus panel (implied denominators), 2020 Census counts (workbook), ACS 5-year B01003 (step 4) |

## Steps

### 0. Python environment

Python 3.12 or newer. From the kit folder:

```bash
python -m venv .venv && source .venv/bin/activate        # Windows: .venv\Scripts\activate
pip install -r requirements.txt                          # pinned to the versions the release was built with
```

(With uv: `uv venv && uv pip install -r requirements.txt`, then `uv run python ...` in place of `python ...`.)

### 1. AtlasPlus exports (browser only: no API)

CDC AtlasPlus has no API or bulk download for county data, so the 204 exports (51 jurisdictions × HIV, chlamydia,
gonorrhea, P&S syphilis) are made in the web interface. **`LLM_ATLASPLUS_EXPORT.md` is written for an LLM agent with
browser control** (it also works as a checklist for a person): where to go, what to select, what to name each file,
what a correct file looks like. The files go in `inputs/atlasplus/`. Then:

```bash
python scripts/check_atlasplus_exports.py      # must end "204 of 204 required ... present" and "files with errors: 0"
```

### 2. Census boundary and adjacency files (no key)

```bash
python scripts/download_census_files.py --list   # what will be downloaded: 4 files, 27.9 MB, from www2.census.gov
python scripts/download_census_files.py          # into inputs/census/
```

`cb_2023_us_county_500k.zip`, `cb_2021_us_county_500k.zip` (Connecticut's eight legacy counties only),
`cb_2021_us_state_500k.zip` and `county_adjacency2025.txt`. All four were still served unchanged on 2026-12-12 (same
sizes as the copies the release was built from). These are not in the GitHub repository (it never holds data).

### 3. EHE / PS21-2102 data (workbook, or the published extracts)

The EHE county typology, CBO directory, state EHE tiers and 2020 Census county counts come from
`ehe_counties_2020census_1.xlsx`, a workbook Seth Meyer assembled from public sources. It cannot be downloaded from
CDC or the Census Bureau.

* **If you have the workbook**, put it in `inputs/ehe/`. `rebuild_all.py` parses it (`build_ehe_from_workbook.py`,
  the parser of the original dashboard) and the build reads its `_Tiers` sheet.
* **Otherwise**, fetch its three published extracts (about 80 KB, checked against the manifest's SHA-256):

  ```bash
  python scripts/fetch_ehe_extracts.py --list
  python scripts/fetch_ehe_extracts.py           # into inputs/ehe/
  ```

Both routes give the same files (tested 2026-12-12, below).

### 4. ACS population (needs a free Census API key)

Get a key and give it to the kit as described in **`CENSUS_API_KEY.md`** (environment variable `CENSUS_API_KEY`, or
`secrets.toml` copied from `secrets.toml.example`; both git-ignored, never printed). Then:

```bash
python scripts/fetch_acs_population.py 2010-2024     # 15 requests to api.census.gov -> data/cache/acs/
```

`rebuild_all.py` runs this itself for any missing year unless given `--no-fetch`.

### 5. Build

```bash
python scripts/rebuild_all.py                    # about 10 seconds; writes data/
```

It runs the three build scripts in the original order (AtlasPlus panel, then reference files, then population).

### 6. Verify

```bash
python scripts/verify_rebuild.py                 # SHA-256 of each file against release_manifest_v1.0.0.json
python scripts/verify_rebuild.py --content       # files whose bytes differ: compare the tables themselves
```

## How close a rebuild gets (tested 2026-12-12)

Rebuilt in a fresh environment from `requirements.txt`, with the original inputs (the 2026-10-29 AtlasPlus exports,
the same Census files, the ACS 2010-2024 cache), once by each EHE route:

* 7 of the 11 published files byte-identical: the AtlasPlus panel, all geography files, adjacency, state tiers,
  default regions (plus `atlas_manifest.csv`, which is not published).
* `ehe_counties.parquet`, `ehe_cbos.parquet` (workbook route): the same tables exactly; the bytes differ only because
  the published copies were written by an older pyarrow. (Byte-identical by the extract route, which copies them.)
* `county_population.parquet`, `state_population.parquet`: the same tables to floating-point rounding (largest
  relative difference 1.9e-15, in 6,099 of 182,230 values). The AtlasPlus-implied populations pass through
  `exp(log(x))` in the interpolation, whose last bit depends on the platform's maths library.

For analysis the rebuilt files are the published ones. They are not bit-identical, though, so the app's data
fingerprints, and with them its configuration hashes (Shiny-HIV DECISIONS D-56, D-59), differ from those of the
published release. To reproduce a cited hash, use the published release itself.

### Scope: 2024 STI data and later releases are not handled

The kit rebuilds release v1.0.0: HIV 2008-2024 and STIs 2000-2023. **It does not account for 2024 STI data.** They
were not available when the app was built, and neither the app nor this rebuild was written with them in mind (on
2026-12-12 AtlasPlus already offered provisional 2024 STI data). Export the STIs for 2000-2023 only. AtlasPlus revises
past years, so later exports of the same years can still differ slightly from the 2026-10-29 ones.

Incorporating 2024 STI data, or any later data release, needs further changes to the build and the app. For example,
the build's year ranges are fixed (the implied total population covers 2000-2024 and the implied 13+ population
2008-2024, `build_population.py`), and the app fixes the STI years at 2000-2023 (`STI_YEARS` in `stif/config.py`). Such changes should be made
with care, with a high-capability LLM if one is used, checked against the app's tests (`uv run pytest`) and the
published release, and published as a new data release (never a changed v1.0.0).

## What is in the kit

| Path | What | Origin |
|---|---|---|
| `scripts/build_atlas_panel.py`, `scripts/build_reference.py`, `scripts/build_population.py` | the build scripts | **unchanged copies** of `Shiny-HIV/scripts/` (2026-12-12) |
| `stif/__init__.py`, `stif/config.py`, `stif/suppression.py` | constants and the suppression rules the build uses | **unchanged copies** of `Shiny-HIV/stif/` |
| `scripts/build_ehe_from_workbook.py` | workbook -> `ehe_counties`, `ehe_cbos` | parsing rules copied from `ehe-dashboard-shiny/data_loader.py` |
| `scripts/fetch_acs_population.py` | ACS download | wraps `build_population.fetch_acs` (unchanged) with a key check |
| `scripts/rebuild_all.py` | runs the whole build | new; stages the inputs in the folder layout the copied scripts expect |
| `scripts/download_census_files.py`, `scripts/fetch_ehe_extracts.py`, `scripts/check_atlasplus_exports.py`, `scripts/verify_rebuild.py`, `scripts/kit_common.py` | downloads and checks | new |
| `LLM_ATLASPLUS_EXPORT.md` | AtlasPlus export instructions for an LLM agent | new |
| `CENSUS_API_KEY.md`, `secrets.toml.example` | Census API key | new |
| `release_manifest_v1.0.0.json` | the published release manifest (file list, sizes, SHA-256, schema) | copy of the release's `manifest.json` |
| `requirements.txt` | pinned Python packages | from Shiny-HIV `uv.lock` |

Folders created when you run it, all git-ignored: `inputs/` (sources), `data/` (results and the ACS cache).

Not included, because the build does not need them: `www/topojson/usa_110m.json` (the population tab's national
outline; it is in the Shiny-HIV repository), and the Population Estimates Program pull scripts in the Paper 1
"Nationwide Analyses" folder (PEP data are not used by Shiny-HIV).

**Keeping the copies current:** if a build script or `stif/config.py` / `stif/suppression.py` changes in Shiny-HIV,
copy it here again and rerun steps 5-6; `cmp` against the originals shows whether they still agree.

## Sources

* CDC NCHHSTP AtlasPlus, https://www.cdc.gov/nchhstp/about/atlasplus.html (Tables tool:
  https://gis.cdc.gov/grasp/nchhstpatlas/tables.html). Public; cite as CDC asks (see `LLM_ATLASPLUS_EXPORT.md`).
* U.S. Census Bureau, Cartographic Boundary Files,
  https://www.census.gov/geographies/mapping-files/time-series/geo/cartographic-boundary.html; County Adjacency File,
  https://www.census.gov/geographies/reference-files/time-series/geo/county-adjacency.html; American Community Survey
  5-year estimates through the Census Data API, https://api.census.gov/data/.
* PS21-2102 workbook extracts: public data assembled by Seth Meyer (Shiny-HIV DECISIONS D-62).

Code: MIT licence (Shiny-HIV `LICENSE`). The data keep their sources' terms.
