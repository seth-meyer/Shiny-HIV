# Shiny-HIV

**County-level HIV and STI analytics for any U.S. state, in one Shiny for Python app.** Forecast next year's HIV
diagnoses, chlamydia, gonorrhea or syphilis county by county; draw four regions on the map and ask whether a region's
HIV burden moves with its STI rates; find spatial clusters; see how many people live
there; and take every result away as a PDF report whose configuration hash identifies the run that made it.

[**Open the live app**](https://01a2296c-ee52-0c0f-8c15-771fedda149a.share.connect.posit.cloud/) ·
[**User manual**](https://01a2413a-a7b3-ea15-1ba2-c448fbbb2f87.share.connect.posit.cloud/) ·
[Project page and citation](https://seth-meyer.github.io/projects/shiny-hiv.html)

Designed and directed by Seth Meyer; built with AI assistance under a documented audit. Who did what, and what the audit
did not cover: [AI assistance and audit](#ai-assistance-and-audit).

![Python 3.13](https://img.shields.io/badge/python-3.13-3776AB?logo=python&logoColor=white)
![Shiny for Python](https://img.shields.io/badge/Shiny_for_Python-1.9-447099)
![Tests](https://img.shields.io/badge/tests-~540-2a78d6)
![License: MIT](https://img.shields.io/badge/license-MIT-green)

![Shiny-HIV's Forecasts tab for California: the state and suppression settings at left, the model controls, and a county map of HIV diagnosis rates with the counties selected for the forecast charts outlined](docs/images/hero.png)

<sub>The Forecasts tab for California, after a run: pick the state and how suppressed counts are handled (left), the
infection, models and covariates (middle), and click counties on the map to choose what the charts and the report
show.</sub>

## What it answers

| Question | Where in the app |
|---|---|
| Where are HIV diagnoses (or chlamydia, gonorrhea, syphilis) headed next year, county by county, and how sure can we be? | **Forecasts** |
| When a region's STI rates rise, does its HIV burden rise with them? | **STI Index** |
| Do high-rate counties cluster, across the state or within a region? | **Forecasts › Spatial diagnostics**, **Population Dashboard › Moran's I** |
| How many people live in each county, and how much does the answer depend on the source? | **Population Dashboard** |
| How much of the county record is suppressed, and how much does that change the answers? | **Data & suppression** and the sidebar's suppression setting |

Everything works for any of the 50 states and DC, from CDC AtlasPlus county surveillance data (HIV diagnoses and
prevalence 2008-2024; chlamydia, gonorrhea and primary & secondary syphilis 2000-2023).

## A tour

### Forecasts: one year ahead, county by county

![Rolling one-year-ahead HIV diagnosis forecasts for eight California counties, 2016-2024: the published series, the Ridge forecast, the naive last-value forecast and the 95% interval band, with the 2024 forecast and its interval at the right edge](docs/images/forecasts.png)

<sub>Rolling one-year-ahead forecasts for eight California counties: every point uses only the years before it, so
the band shows how far off the model has actually been; the diamond is the 2024 forecast.</sub>

Ridge, LASSO and elastic net on each county's own lags, the other infections at t-1, optional interactions and
neighbouring-county (space-time lag) terms, with three neighbour definitions (Census contiguity, k nearest, inverse
distance within a band; neighbours may cross state lines) and three training pools. Each model is back-tested by rolling
origin against a naive last-value forecast, with 95% intervals from out-of-fold errors, a model comparison, the
coefficients, Moran's I of rates and of forecast errors, a local Moran (LISA) map, and a side-by-side comparison of two
specifications. Click counties on the map to choose what the charts and the report show.

### STI Index: regional indexes and what links them

<table>
<tr>
<td width="50%"><img src="docs/images/sti-index-regions.png" alt="California's 58 counties painted into four regions: R1 Superior (19 counties), R2 Bay Area (18), R3 Central (15), R4 South (6)"></td>
<td width="50%"><img src="docs/images/sti-index-levels-map.png" alt="California counties coloured by their HIV prevalence index in 2023, each region on its own colour scale against its base year"></td>
</tr>
<tr>
<td><sub><b>Regions.</b> Click counties to paint them into up to four regions, or start from four clusters, quadrants
or, for California, a preset (shown).</sub></td>
<td><sub><b>Levels & map.</b> Each county's index against its region's base or a statewide base, any measure and
year; the play button animates the years.</sub></td>
</tr>
<tr>
<td><img src="docs/images/sti-index-trends.png" alt="Regional index trends for California's four regions, 2008-2024, for chlamydia, gonorrhea, syphilis, HIV diagnoses and HIV prevalence, with the 2024 STI forecasts and their 95% bands"></td>
<td><img src="docs/images/sti-index-scatter.png" alt="County scatter of the HIV prevalence index against each STI index within each region, demeaned by year, with the fitted slope; imputed county-years ringed in dark, 2024 STI forecasts hollow"></td>
</tr>
<tr>
<td><sub><b>Trends.</b> Each region's STI and HIV indexes against the base year. Solid lines join reported years and
dashed lines bridge the years between; the 2024 STI values are forecast, with 95% bands.</sub></td>
<td><sub><b>County scatter.</b> Each county-year's HIV index against its STI index, both demeaned within region and year, so the
line is the regression slope exactly; dark-ringed points are imputed, hollow points are 2024 (STI value forecast); a
slider picks the years shown.</sub></td>
</tr>
</table>

Paint the regions, choose the base year and whether to population-weight, and compute. The app first forecasts each
region's 2024 STI values (the back-test winner among Ridge, LASSO and elastic net, region by region), then fits 24
regressions of the HIV index on each STI index (4 regions × HIV diagnoses and prevalence × 3 STIs) with year fixed
effects and, beside them, county and year (two-way) fixed effects. Inference is CR2 with Satterthwaite degrees of
freedom by default, or a wild cluster restricted bootstrap-t (Webb weights), or whichever of the two a placebo test
shows has the truer 5% size. Also: robustness checks (between vs within, leave one county out, single-year
cross-sections), pooled OLS by region, and **Index LASSO**, which selects the lags that predict each regional
index and tests whether the STI lags predict the HIV index, with tables you can export as Markdown, LaTeX or PNG.

**Suggested regions.** The Regions tab can also propose a starting set: neighbouring counties with similar rates of
chlamydia (the default), gonorrhea, syphilis or HIV over a selection window, joined into at most four contiguous regions of
at least five counties (three where five leaves a single region, and the app says so). The proposal appears on a preview map and replaces nothing until you press **Use these regions**.
Suggested regions are exploratory, and say so on screen and in every export. Regions drawn on HIV rates carry a second
warning, because HIV is the outcome of the regressions: in simulated data with a true slope of 0.50 they gave an average
year-effects slope of 0.34, and the 95% intervals contained 0.50 in 76% (Georgia) and 82% (Wisconsin) of data sets. The
two-way slopes are not affected and are shown first. Regions drawn on STI rates do not have this bias, but their intervals are
wider: the slope is learned from STI differences between counties of the same region, and these regions even them out. For
inference, use regions set by your research question.

**Index LASSO** works in two steps. Section 1 takes the regions and series you tick (HIV, gonorrhea, chlamydia, P&S
syphilis) and lets LASSO choose among each index's values one, two and three years earlier; it also plots the ACF and
PACF. Section 2 unlocks once HIV and at least one STI have been checked. It predicts the HIV index from the selected
lags and compares LASSO with the last value observed and with a regression benchmark (OLS on all of those lags). Every
test year is forecast from earlier years only.

Index LASSO replaces Index OLS (releases 1.5.0 to 1.7.6), whose code is kept in
[`stif/archive/index_ols`](stif/archive/index_ols/README.md):

> The usefulness of Index OLS was not realized, as it needed additional refinement in methodology design to be useful.
> It has been replaced by Index LASSO.

<p align="center"><img src="docs/images/sti-index-performance.png" width="640" alt="Index performance for California: skill of an index-based HIV forecast over a naive persistence forecast for each region, HIV measure and STI, unweighted (hollow) and population-weighted (filled)"></p>

<p align="center"><sub><b>Index performance.</b> Does last year's STI index improve on a naive HIV forecast? Skill
over persistence (1 − RMSE ratio, out of sample) for each region, HIV measure and STI, unweighted (hollow) and
population-weighted (filled).</sub></p>

### Maps

<table>
<tr>
<td width="33%"><img src="docs/images/map-rate.png" alt="Georgia counties coloured by HIV diagnosis rate per 100,000 in 2023; grey counties have no published value; the four Atlanta-area counties selected for the charts are outlined"></td>
<td width="33%"><img src="docs/images/map-lisa.png" alt="Local Moran cluster map of Georgia's counties for HIV diagnoses: a high-high hot spot in the Atlanta area and scattered high-low outliers"></td>
<td width="33%"><img src="docs/images/map-regions-lisa.png" alt="Local Moran clusters of HIV prevalence computed within each of California's four STI Index regions"></td>
</tr>
<tr>
<td><sub><b>Rates:</b> Georgia's HIV diagnosis rate by county, any year (grey: no published value).</sub></td>
<td><sub><b>Local Moran clusters</b> (LISA): hot spots (HH), cold spots (LL) and spatial outliers, by conditional
permutation; here the Atlanta-area hot spot.</sub></td>
<td><sub><b>Moran's I within regions:</b> import an STI Index run and test for clustering inside each region
rather than across the state.</sub></td>
</tr>
<tr>
<td><img src="docs/images/map-population.png" alt="California county populations, ACS 5-year estimates, 2024"></td>
<td><img src="docs/images/map-national.png" alt="National map of state populations, ACS 5-year estimates, 2024"></td>
</tr>
<tr>
<td><sub><b>Counties of the state:</b> population from ACS 5-year estimates, the 2020 Census or the AtlasPlus
denominators, for any year, with a CSV county table.</sub></td>
<td><sub><b>States (national):</b> the same sources for every state; the play button animates the years.</sub></td>
</tr>
</table>

### Data & suppression: missing data is data

![Data & suppression tab for Georgia: a map of each county's HIV diagnosis status in 2023 (60 published, 30 zero, 69 suppressed), the share of county-years in each status by year, and the year-to-year transition table](docs/images/data-suppression.png)

<sub>Georgia, 2023: 69 of 159 counties have a suppressed HIV diagnosis count, and suppression persists: 65% of
suppressed county-years are suppressed again the next year (transition table).</sub>

AtlasPlus publishes county HIV counts as 0 or at least 5, so 1-4 cases appear only as "suppressed". Shiny-HIV treats
each county-year's status (published, zero, suppressed, not available) as a variable in its own right: mapped by year,
tracked through year-to-year transitions and summarised as county profiles. By default, suppressed HIV counts are
**multiply imputed** (a negative binomial model censored to 1-4, 50 completed data sets, combined by Rubin's rules);
excluding them, or entering them at 1, 2.5 or 4 cases, is one click in the sidebar and applies to every tab.

### Reports you can trace and rerun

![Four pages of a Georgia HIV diagnoses forecast report: the configuration summary, the county forecast charts, the local Moran cluster map and a page of the mathematical appendix](docs/images/report-pages.png)

The Forecasts and STI Index tabs build **PDF reports**, section by section if you like, with
the full mathematical appendix. Every report records its state, counties, regional assignments, base year, weighting, model specification,
evaluation period and suppression setting. A 12-character **configuration hash**, printed in each page footer,
fingerprints the settings and the content of every data file. The hash identifies a configuration record; it is
not a reproduction package. Rebuilding a report needs the inputs and artifacts the hash points to: the data release
(`parquet_data.zip`) and, in the default multiple-imputation mode, the imputations that come with the report.

* paste a hash into the sidebar and the app **restores** that run's settings;
* **Report Assets (.zip)** is the same report as Quarto source (`report.qmd`, rendered with Typst), every figure as PNG
  and the numbers behind every table as CSV;
* **Reproduction code (.zip)** writes standalone Python and R scripts from the report's configuration. They import
  nothing from this app and rebuild its tables and figures from `parquet_data.zip`. The Python scripts reproduce every
  run exactly, in the default mode by pooling the imputations that come with the report (`imputations.csv`) rather
  than drawing new ones. The R scripts reproduce forecast runs, and STI Index runs that exclude suppressed counts or
  set them to 1, 2.5 or 4 cases, to rounding; their imputation path is deferred, so in the default mode they stop and
  say so.

## How it works

For measure *j* (an STI or an HIV measure), county *i* in region *R*, year *t* and base year *b*, the regional index is
the mean of county rates relative to the region's base-year mean, over the counties with an observed rate:

$$
w_{ijtR}=\frac{y_{ijt}}{\bar{y}_{jR,b}},\qquad \bar{w}_{jtR}=\frac{1}{|O_{jtR}|}\sum_{i\in O_{jtR}}w_{ijtR}
$$

With the weighting switch on, both means use fixed base-year county populations (a Laspeyres-type index, so the index
moves with rates rather than with population shifts), and the same weights enter the regressions as analytic weights.
The link between HIV and STIs is estimated within region, with year fixed effects:

$$
w^{HIV}_{itR}=\alpha_{tR}+\beta_R\,w^{STI}_{itR}+\varepsilon_{itR}
$$

Every model, assumption and formula, with derivations, is in [`docs/METHODS.md`](docs/METHODS.md); the app's
**Methods** tab and every PDF appendix carry the same text. Each judgment call is dated in
[`docs/DECISIONS.md`](docs/DECISIONS.md), and [`docs/R_PYTHON_ROSETTA.md`](docs/R_PYTHON_ROSETTA.md) maps each Python
step to its R equivalent.

## AI assistance and audit

Seth Meyer sets the research questions, decides the methods and releases, and is responsible for the content. The AI
systems are tools, not authors.

| Who | Role |
|---|---|
| Seth Meyer | Directs the work; decided every audit finding by its ID |
| Claude Code (Anthropic) | Writes and tests code and drafts documentation to his instructions; checked the audit's findings and made the approved changes |
| ChatGPT (OpenAI) | Audited the public user manual in December 2026, in a role kept separate from implementation |

The audit ran under one rule: *no citation, no implementation; no owner approval, no implementation.* It raised 22
findings and six follow-up notes, all settled in releases 1.7.1 to 1.7.6. One finding led to a defect in the imputation
model: some fits never converged, and Minnesota's default run crashed. It was fixed in 1.7.4 and checked on every state's
default regions.

**What the audit does not cover.** It reviewed the manual and its worked California examples. It did not independently
reproduce the numerical results, it is not a human peer review, and it predates Index LASSO (1.8.0), suggested
regions (1.9.0) and questions in plain English (2.1.0). Those rest on the [tests](#tests) and on the decisions recorded in
[`docs/DECISIONS.md`](docs/DECISIONS.md).

The full record is in [`audits/`](audits/) and in the technical report, *Governing AI-assisted development of a research
instrument* ([doi:10.5281/zenodo.25364020](https://doi.org/10.5281/zenodo.25364020)).

## Data

All inputs are public. They are published as one immutable data release (`shiny-hiv/v1.0.0`: 11 files, 7.2 MB, each
checked by SHA-256) and never committed to git.

| Data | Source |
|---|---|
| County HIV diagnoses and prevalence (2008-2024, aged 13+); chlamydia, gonorrhea, primary & secondary syphilis (2000-2023) | CDC NCHHSTP AtlasPlus |
| County and state boundaries; county adjacency | U.S. Census Bureau cartographic boundary files; county adjacency file (2025) |
| County population, 2010-2024 | ACS 5-year estimates (B01003), the 2020 Census, and the AtlasPlus rate denominators |

Provenance of every file is in [`docs/SOURCES.md`](docs/SOURCES.md), the variables in
[`docs/DATA_DICTIONARY.md`](docs/DATA_DICTIONARY.md). To rebuild the release from its public sources, see the
[Data Reconstruction Kit](Data%20Reconstruction%20Kit/README.md).

## Run it locally (macOS, Linux, Windows)

You need git and [uv](https://docs.astral.sh/uv/); uv installs Python 3.13 itself if it is missing. A clone holds code
only, so fetch the data release once before the first run.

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

Long runs (multiple imputation takes minutes for a large state) run in the background with a status line under each
Run button. If a run or a report build makes no progress for 30 seconds, the app shows **Error: Check terminal for any
error codes**, and the terminal running `shiny run` gets the job, its last step and the stack of the stuck thread.

### Tests

```bash
uv run pytest            # about 540 tests, several minutes
```

They cover the forecaster against archived reference outputs, the STI Index against an independent R implementation,
the closed-form wild cluster bootstrap against brute force, sign conventions and invariants, report smoke tests, a
headless-browser test of the app, and the generated reproduction scripts against the app (the R ones when `Rscript` is
on the PATH). Fetch the data first: without `data/`, the tests that need it are skipped, not failed.

### Reports from the command line

The app's Report buttons and this script run the same code (`stif/pipeline.py`), so the PDFs are identical for the same
configuration:

```bash
uv run python scripts/make_report.py index --state TX --base-year 2019 --weighted
uv run python scripts/make_report.py index --state CA --sections forecast trends     # a la carte
uv run python scripts/make_report.py index --state CA --sti-forecast ols             # 2024 STIs by pooled OLS on the prior year
uv run python scripts/make_report.py index --state CA --sections summary index_lasso \
    --lasso-regions R1 R2 --lasso-series hiv gonorrhea --lasso-section2              # Index LASSO, Sections 1 and 2
uv run python scripts/make_report.py index --state WI --suggest chlamydia --suggest-window 2008 2023   # suggested regions
uv run python scripts/make_report.py index --state CA --sections summary pooled_ols --pooled-years 2016 2024    # pooled OLS
uv run python scripts/make_report.py forecast --state CA --interactions own_x_cov --spatial own \
    --models Ridge LASSO "Elastic net" --county 06037
uv run python scripts/make_report.py index --state MN --weighted --assets ~/Desktop/mn --no-appendix   # Report Assets
uv run python scripts/make_report.py index --state CA --code python r --code-out ~/PATH                # reproduction code
uv run python scripts/make_data_zip.py --out ~/PATH/parquet_data.zip                                   # the data it reads
```

Every PDF, from the app or the script, is archived in `reports/` with a JSON record of its configuration and a line in
`reports/report_log.jsonl` (the app's **Report log** tab lists them). Because the hash fingerprints every data file by
its content, the same settings on the same files give the same hash on any computer and in any time zone. To send a
reproducible report: the PDF, the code zip (which carries `imputations.csv` in the default mode) and
`parquet_data.zip`; the recipient unzips both side by side and runs `python reproduce_index_CA.py`, or
`Rscript reproduce_index_CA.R` outside the default imputation mode.

### Ask in plain English (local only; needs Ollama and Qwen 3.5)

From a terminal you can type a question instead of settings. This is **not in the live app**: it needs a language model
running beside the code, and Posit Connect Cloud would have to call a model hosted somewhere else. The code is here for
anyone who runs Shiny-HIV on their own computer.

**Requirements:** the local installation above with its data, [Ollama](https://ollama.com) running, and the `qwen3.5` model
(about 7.6 GB). The question and the model stay on your computer.

```bash
ollama pull qwen3.5                                   # once

uv run python scripts/plan_analysis.py "Which Wisconsin counties had the highest HIV diagnosis rates in 2018?"
uv run python scripts/plan_analysis.py "What is the HIV index OLS coefficient in California, for Region 2?"
uv run python scripts/plan_analysis.py "Map HIV diagnoses in Minnesota from 2014 to 2017, base year 2015"
```

* **Questions about the published numbers** (rankings, trends, changes, how many counties are suppressed) are answered at once
  from the data with DuckDB. Suppressed counts are shown as the range they can take.
* **Questions that need an analysis** get the settings, where each one came from, and the `make_report.py` command. Nothing runs
  until you say so.
* **A slope, a base-year rate, a map or a county forecast:** the script asks `y/n/c`. `y` builds the report and prints only what you
  asked for, `n` stops, `c` goes through the settings first. Maps of several years are saved as one image in `reports/`.

The model only reads the question. It never writes SQL and never supplies a number: code checks every setting against the
question's own words, and every figure comes from the data or from the report. It can still misread a question, so check the
settings before you run anything. Other Ollama models work with `--model`, but only `qwen3.5` has been scored
([`docs/DECISIONS.md`](docs/DECISIONS.md), D-88 to D-92).

The script prints commands that start with `queryextract`. To use that name, and `queryshiny` for questions, add these to
`~/.zshrc` or `~/.bashrc` and call them from the project folder:

```bash
queryshiny()   { uv run python scripts/plan_analysis.py "$*"; }
queryextract() { uv run python scripts/extract_report.py "$@"; }
```

## Project layout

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
  forecast.py            design matrix, Ridge/LASSO/elastic net, back-test, intervals, model choice
  sti_forecast.py        2024 STI values: Ridge / LASSO / elastic net per region, the back-test winner and its bands
  sti_index.py           index, weighting, regressions, robustness, predictive check, tables
  region_suggest.py      suggested regions: contiguous Ward merging of counties with similar rates, and the warnings
  inference.py           OLS/WLS with year FE, CR2 + Satterthwaite, closed-form wild cluster bootstrap, placebo
  spatial.py, moran.py   neighbour edges (contiguity / k-nearest / inverse distance), W, Moran's I, LISA
  pipeline.py            headless runs shared by the app, scripts/make_report.py and the tests
  planner.py, query.py, extract.py   questions in plain English: settings, DuckDB answers, figures from a report (local
                         only; needs Ollama; the app does not import them)
  records.py, restore.py configuration records and hashes; restoring a run from its hash
  reports.py, pdf_figures.py   PDF reports (reportlab) and their figures (matplotlib)
  assets.py, tables.py   Report Assets: report.qmd (Typst) + figures + numeric tables with their display rules
  codegen.py, repro/     reproduction scripts (Python and R templates filled with a report's configuration)
  methods.py             the single source of the Methods tab, the PDF appendix and docs/METHODS.md
  watchdog.py            hang detection: progress beats, the 30-second rule, terminal diagnostics
  figures.py, plotly_output.py, ui_helpers.py   app charts, maps and widgets
  tabs/                  one Shiny module per tab
scripts/                 data builds, make_report, plan_analysis, extract_report, make_data_zip, export_methods, data_release, deployment
tests/                   pytest; fixtures/ holds the reference outputs the reproduction tests compare against
docs/                    METHODS, DECISIONS, DATA_DICTIONARY, SOURCES, R_PYTHON_ROSETTA, DEPLOYMENT, PROGRESS;
                         images/ holds the screenshots in this README
Data Reconstruction Kit/ rebuild the data release from its public sources
data/                    the data release (git-ignored)      reports/   archived PDFs + JSON (git-ignored)
www/                     static assets
```

## Deployment

The hosted app runs on Posit Connect Cloud from this repository and reads its data from the public release in
Cloudflare R2 (`DATA_MODE=remote`); every result, fingerprint and configuration hash is the same as with a local
`data/` folder. Settings, the release process and the audit are in [`docs/DEPLOYMENT.md`](docs/DEPLOYMENT.md). Data
never go into git (`.gitignore` excludes `data/` and `reports/`); they are published only through
`scripts/data_release.py`. The Census API key used to refresh ACS data (`secrets.toml`) is git-ignored and never part of
a release.

## Requirements

Python ≥ 3.12 (pinned 3.13 in `.python-version`), with versions locked in `uv.lock`: shiny 1.9, plotly 6 (< 7: maps use
MapLibre `choroplethmap` with the tile-free `white-bg` style), pandas, numpy, scipy, scikit-learn, pyarrow, duckdb,
matplotlib, reportlab, pillow. Build group: geopandas, pyogrio, shapely, openpyxl. Dev group: pytest, playwright,
pyflakes, ipykernel, nbformat. Questions in plain English also need [Ollama](https://ollama.com) with the `qwen3.5`
model; nothing else does. The app needs no R. R (`Rscript` on the PATH, with jsonlite, ggplot2, glmnet and arrow
or nanoparquet) is needed only to run the generated R reproduction scripts and their tests; one end-to-end test drives a
headless browser (Playwright's Chromium, from `uv run playwright install chromium`, or Google Chrome on Linux). Both
are skipped when absent.

## License and citation

The code is released under the [MIT License](LICENSE). It covers what is tracked in this repository; it does not cover
the data release (see *Data*) or the third-party map file `www/topojson/usa_110m.json`, which keeps its own terms
(`docs/SOURCES.md`). To cite Shiny-HIV, see the [project page](https://seth-meyer.github.io/projects/shiny-hiv.html).

Created with Posit™ and Shiny®. Posit, RStudio, and Shiny are trademarks of Posit Software, PBC, all rights reserved, and may be registered in the United States Patent and Trademark Office and in other countries.
