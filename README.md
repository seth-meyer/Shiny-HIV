# Shiny-HIV (`shiny-hiv-app.py`)

**Live app:** https://01a2296c-ee52-0c0f-8c15-771fedda149a.share.connect.posit.cloud/ · **User manual:** https://01a2413a-a7b3-ea15-1ba2-c448fbbb2f87.share.connect.posit.cloud/ · project page and citation: https://seth-meyer.github.io/projects/shiny-hiv.html

One Shiny for Python app that combines three earlier projects:

| Tab | What it does | Came from |
|---|---|---|
| **Forecasts** | One-year-ahead county forecasts of HIV diagnoses, chlamydia, gonorrhea or syphilis with Ridge, LASSO and elastic net; chosen STI covariates, STI interactions, neighbouring-county (space-time lag) covariates, three neighbour definitions, three training pools; rolling-origin back-test, intervals, model comparison, Moran's I and LISA, a specification comparison, and a PDF report with selectable sections | HW5 `cs715-db-shiny.py` (generalised) |
| **STI Index** | Four hand-painted regions for any state (any counties, all allowed), base year (default 2019), population-weighting toggle (source and base year from the population parquet); **first** the 2024 STI values are forecast region by region (Ridge, LASSO, elastic net; the back-test winner per region and STI, shown on screen with its 95% bands; the paper's pooled OLS is a setting); then the 24 HIV-on-STI regressions with CR2 (default, D-55) / WCB / placebo-chosen inference, each also with county and year fixed effects (two-way, reported by default beside the year-effects model, D-60), robustness, the index-performance check, a county scatter with a year slider and, under it, pooled OLS by region (county-years pooled over the slider's years, one STI at a time, the region's intercept, CR2 by county; tables exportable as Markdown / LaTeX / PNG), **Index OLS** (on demand: each region's HIV index on regional STI indexes, one observation per year; primary own-index models (optionally with the region's HIV prevalence index in t−1 in the diagnoses model), ad hoc cross-region tests, AR(1) supplemental equations; stacked region figures, tables exportable as Markdown / LaTeX / PNG or copied, and a report of its own), and the PDF workup, whole or section by section (a la carte) | Paper STI Index v2 (R), generalised |
| **Population Dashboard** | State and county population for every year in the population parquet, EHE county typology, PS21-2102 CBOs, county table with CSV download, and Moran's I (global by year and LISA) for the whole state or within the regions of an imported STI Index run | ehe-dashboard-shiny |
| **Data & suppression** | Observation status as a unit-level variable (positive / zero / suppressed / not available), transitions, county profiles, and what the suppression toggle changes (default: multiple imputation in the STI Index, D-44) | TDA-EHE convention (style only) |
| **Methods** | Models, assumptions, weightings and formulas (the same text as every PDF appendix) | |
| **Report log** | Every PDF built, with its full configuration record | |

TDA-EHE is a style guide for this project only. Nothing from it is imported, and this app does not touch it.

## Run it (macOS, Linux, Windows)

Rebuild from scratch: a clone of this repository holds code only (data never go into git), so fetch the data release
once before the first run. You need git and [uv](https://docs.astral.sh/uv/); uv installs Python 3.13 itself if it
is missing.

```bash
# once: install uv, then open a new terminal
brew install uv                                       # macOS; or, macOS / Linux without Homebrew:
# curl -LsSf https://astral.sh/uv/install.sh | sh

git clone https://github.com/seth-meyer/Shiny-HIV.git && cd Shiny-HIV
uv sync                                           # builds .venv from uv.lock (Python 3.13)

# once: the data, release shiny-hiv/v1.0.0 (11 files, 7.2 MB) from Cloudflare R2 into data/
uv run python scripts/data_release.py fetch --release v1.0.0 \
  --base-url https://pub-d10927e51f394326bd9e45b781816306.r2.dev

uv run shiny run shiny-hiv-app.py --launch-browser     # http://127.0.0.1:8000 # can specify --port
```

On Windows (PowerShell) the same steps, each command on one line:

```powershell
powershell -ExecutionPolicy ByPass -c "irm https://astral.sh/uv/install.ps1 | iex"   # once: install uv
git clone https://github.com/seth-meyer/Shiny-HIV.git; cd Shiny-HIV
uv sync
uv run python scripts/data_release.py fetch --release v1.0.0 --base-url https://pub-d10927e51f394326bd9e45b781816306.r2.dev
uv run shiny run shiny-hiv-app.py --launch-browser
```

`fetch` checks every file's SHA-256 against the release manifest (`verify` with the same arguments checks them again);
after it, the app runs without the network. To read the release straight from R2 instead (no `data/` folder; slower
start), skip the fetch and set two variables:

```bash
DATA_MODE=remote DATA_BASE_URL=https://pub-d10927e51f394326bd9e45b781816306.r2.dev uv run shiny run shiny-hiv-app.py
```

```powershell
$env:DATA_MODE="remote"; $env:DATA_BASE_URL="https://pub-d10927e51f394326bd9e45b781816306.r2.dev"; uv run shiny run shiny-hiv-app.py
```

Fetch the data before `uv run pytest` too: without `data/`, the tests that need it are skipped, not failed. To rebuild
the data from their public sources (CDC AtlasPlus, Census), see
[`Data Reconstruction Kit/README.md`](Data%20Reconstruction%20Kit/README.md).

If a run or a report build makes no progress for 30 seconds, the app shows **Error: Check terminal for any error
codes**, and the terminal running `shiny run` gets the job, its last step and the stack of the stuck thread (or, if
the whole server is blocked, every thread's stack). A long run that is still moving (multiple imputation takes
minutes) never triggers it; the status line under each Run button shows the current step.
`uv run pytest` runs the checks (about 190 tests, several minutes): the HW5 parity, the R reproduction of the STI Index,
the closed-form wild bootstrap against brute force, sign conventions, report smoke tests, and the reproduction scripts
against the app (the R ones run when `Rscript` is on the PATH).

### Reports from the command line

The app's Report buttons and this script run the same code (`stif/pipeline.py`), so the PDFs are identical for the same
configuration:

```bash
uv run python scripts/make_report.py index --state TX --base-year 2019 --weighted
uv run python scripts/make_report.py index --state CA --sections forecast trends     # a la carte
uv run python scripts/make_report.py index --state CA --sti-forecast ols             # the paper's 2024 OLS
uv run python scripts/make_report.py index_ols --state CA --ols-years 2008 2024 \
    --ols-cross gonorrhea --ols-dynamic ar1 syphilis                                  # the Index OLS report (D-50)
uv run python scripts/make_report.py index --state CA --sections summary index_ols   # Index OLS in the main report
uv run python scripts/make_report.py index_ols --state CA --ols-prev-lag             # diagnoses(t) + prevalence(t-1) (D-52)
uv run python scripts/make_report.py index --state CA --sections summary pooled_ols index_ols \
    --pooled-years 2016 2024                                                         # pooled OLS by region in the report (D-54)
uv run python scripts/make_report.py forecast --state CA --interactions own_x_cov --spatial own \
    --models Ridge LASSO "Elastic net" --county 06037
```

Every PDF (from the app or the script) is archived in `reports/` with a JSON record of its configuration and a line in
`reports/report_log.jsonl`; the configuration hash is printed in each page footer and in the PDF metadata. Since
v1.6.0 (D-59) the hash fingerprints every data file by its content (SHA-256 of the bytes), so the same settings on the
same files give the same hash on any computer and in any time zone; hashes cited before v1.6.0 still identify their
archived reports, but a new run of those settings gets a new hash (the restore field says when every setting matches).

### Restore a run from its configuration hash

At the bottom of the left sidebar, paste a configuration hash (from a PDF footer, a file name in `reports/` or the
Report log; surrounding text is fine) into **Restore a run from its configuration hash**. A full hash fills in at once;
**Fill in settings** applies it again. The app finds the newest archived record with that hash (the JSON beside each
PDF, `report_log.jsonl`, or the record inside a code or Report Assets bundle), sets the state and suppression mode,
and fills in every control of the run: regions and their names, base year, weighting (source and year), 2024 STI
forecasts, inference and draws, the predictive-check years, report sections and appendix, Index OLS and pooled OLS
settings; for a forecast record the target, models, covariates, interactions, neighbours, training pool, selected
counties, comparison county and data-through year, plus the Index tab's regions and weighting the record carries. It
then opens the run's tab; nothing is computed until you press **Compute index** (or **Run forecasts**). After the next
STI Index run the field says whether the run reproduces the hash, and if not, which recorded fields differ. A record
from before Shiny-HIV 1.4.0, data files changed since, or a setting the controls cannot change (the number of
imputations, the placebo's bootstrap draws) is listed under the field.

### Report Assets: rebuild a report by hand in Quarto

Next to **Build PDF report**, **Report Assets (.zip)** gives the same report as `report.qmd` (Typst) with every figure
(`figures/*.png`, the PDF's own images, maps included) and the numbers behind every table (`tables/*.csv`, full
precision, one column per quantity). Each table's R chunk prints the cells with the PDF's own rules
(`tables/_stif_tables.R`) and draws them with `tinytable`; `tables/*.md` are Markdown fallbacks for rendering without
R. Figures and tables are cross-referenced, so the text can be edited freely. `quarto render report.qmd` (Typst ships
with Quarto, so no LaTeX is needed; `--to html` also works); needs R with knitr, rmarkdown and tinytable. The checkbox **Include the
mathematical appendix** applies to both the PDF and the assets; leaving it out does not change the configuration hash.
CLI: `make_report.py index --state MN --weighted --assets ~/Desktop/mn --no-appendix`.

### Reproduction code: send a report someone can rerun

Each Report tab has **Download reproduction code** (Python, R or both) and **Download parquet_data.zip**. The code
bundle holds standalone scripts, written from the report's configuration record (same hash as the PDF), plus
`config.json` and a README; the scripts import nothing from this app and rebuild the report's tables (CSV), figures
(PNG) and results from the parquet files. To send a reproducible report: the PDF, the code zip and `parquet_data.zip`.
The recipient unzips both side by side and runs `python reproduce_index_CA.py` or `Rscript reproduce_index_CA.R`.

```bash
uv run python scripts/make_report.py index --state CA --code python r --code-out ~/PATH
uv run python scripts/make_data_zip.py --out ~/PATH/parquet_data.zip   # --exclude-restricted
```

The Python scripts reproduce the app exactly. The R scripts agree to rounding on every deterministic number; LASSO and
elastic net (glmnet) agree to the solvers' tolerance, and bootstrap and permutation p-values use R's own random numbers
(details in each bundle's README and D-29). `parquet_data.zip` includes the `data/ehe` extracts of the PS21-2102
workbook by default (public data, D-62; `--exclude-restricted` still leaves them out); no script reads them.

<!-- Relevant only to Seth Meyer

## Rebuild `data/` from the sources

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
Provenance of each source is in [`docs/SOURCES.md`](docs/SOURCES.md).
--> 

## Layout

```
shiny-hiv-app.py         the app: global sidebar (state, suppression mode, report author) + six tabs; also
                         the deployment entry point (Posit Connect Cloud's primary file)
requirements.txt         deployment dependencies, exported from uv.lock (docs/DEPLOYMENT.md)
data_release.json        what goes into a data release (scripts/data_release.py)
stif/
  config.py              paths, labels, colours, model constants
  data.py                every file read, cached (lru_cache), through data_access.STORE
  data_access.py         local data/ (default) or the public data release over HTTPS (DATA_MODE=remote; DuckDB)
  suppression.py         obs_status, censoring bounds, the suppression toggle (apply_mode)
  imputation.py          multiple imputation of suppressed HIV counts (NB2, data augmentation) + Rubin's rules
  sti_forecast.py        2024 STI values: Ridge / LASSO / elastic net per region, the back-test winner and its bands
  moran.py               Moran's I and LISA for the whole state or within the regions of an STI Index run
  watchdog.py            hang detection: progress beats, the 30-second rule, terminal diagnostics, browser banner
  spatial.py             neighbour edges (contiguity / k-nearest / inverse distance), W, Moran's I, LISA
  forecast.py            design matrix, Ridge/LASSO/elastic net, back-test, intervals, model choice
  sti_index.py           index, weighting, regressions, robustness, predictive check, tables
  inference.py           OLS/WLS with year FE, CR2 + Satterthwaite, closed-form wild cluster bootstrap, placebo
  pipeline.py            headless runs shared by the app, scripts/make_report.py and the tests
  codegen.py, repro/     reproduction scripts (Python and R templates filled with a report's configuration) and
                         parquet_data.zip
  assets.py, tables.py   Report Assets: report.qmd (Typst) + figures + numeric tables with their display rules
  records.py             configuration records (what every report must state)
  reports.py, pdf_figures.py   PDF reports (reportlab) and their figures (matplotlib)
  methods.py             the single source of the Methods tab, the PDF appendix and docs/METHODS.md
  figures.py, plotly_output.py, ui_helpers.py   app charts, maps and widgets
  tabs/                  one Shiny module per tab
scripts/                 build_atlas_panel, build_reference, build_population, make_report, make_data_zip,
                         export_methods, data_release (build / publish / verify / fetch a data release)
tests/                   pytest; fixtures/ holds the HW5 and R outputs the reproduction tests compare against
docs/                    DECISIONS, DATA_DICTIONARY, METHODS, SOURCES, R_PYTHON_ROSETTA, PROGRESS, DEPLOYMENT
data/                    built inputs (git-ignored)      reports/   archived PDFs + JSON (git-ignored)
www/                     static assets
```

## Public deployment and the data release

The hosted app (Posit Connect Cloud, from this repository) reads its data from an immutable public release in
Cloudflare R2, `shiny-hiv/v1.0.0`, instead of `data/`: `DATA_MODE=remote` and `DATA_BASE_URL` switch it, and every
result, fingerprint and configuration hash is the same as with the local folder (D-62). A fresh clone can fetch the
release into `data/` and work offline:

```bash
uv run python scripts/data_release.py fetch --release v1.0.0 \
  --base-url https://pub-d10927e51f394326bd9e45b781816306.r2.dev
```

Settings, the release process and the audit are in [`docs/DEPLOYMENT.md`](docs/DEPLOYMENT.md).

## Data handling rules

* `data/ehe/` holds extracts of the PS21-2102 workbook used by ehe-dashboard-shiny: public data assembled by Seth,
  published with every other data file in the app's data release (D-62, replacing D-19). Data never goes into git
  (`.gitignore` excludes all of `data/` and `reports/`); it is published only through `scripts/data_release.py`.
* `secrets.toml` (Census API key) is git-ignored and read only by `scripts/build_population.py --fetch-acs`.
* Raw sources are read, never modified. Every judgment call is dated in [`docs/DECISIONS.md`](docs/DECISIONS.md).

## Requirements

Python ≥ 3.12 (pinned 3.13 in `.python-version`), with versions locked in `uv.lock`: shiny 1.9, plotly 6 (< 7: maps use
MapLibre `choroplethmap` with the tile-free `white-bg` style), pandas, numpy, scipy, scikit-learn, pyarrow, matplotlib,
reportlab, pillow. Build group: geopandas, pyogrio, shapely, openpyxl. Dev group: pytest, playwright, pyflakes, ipykernel, nbformat.
The app needs no R installation; `docs/R_PYTHON_ROSETTA.md` maps each Python step to its R equivalent. R (`Rscript` on
the PATH, with jsonlite, ggplot2, glmnet and arrow or nanoparquet) is needed only for the tests that run the generated
R reproduction scripts; without it they are skipped. One end-to-end test drives a headless browser (Playwright's Chromium,
from `uv run playwright install chromium`, or Google Chrome on Linux) and is skipped without one.

## License

The code is released under the [MIT License](LICENSE) (D-61). It covers what is tracked in this repository. It does
not cover `data/` (git-ignored; published separately as the data release, see *Data handling rules*) or the
third-party map file `www/topojson/usa_110m.json`, which keeps its own terms (`docs/SOURCES.md`).
