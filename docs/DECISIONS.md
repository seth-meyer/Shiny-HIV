# Decisions

Dated, numbered judgment calls. A change to any of them gets a new dated entry with its reason; old entries are not
rewritten. Seth's instructions are quoted where they settled the question.

## Architecture

**D-01 (2026-11-18) One package behind a thin app.** `stif-app.py` only lays out the tabs; every computation lives in
`stif/` (pure functions, cached) and every tab is a Shiny Core module in `stif/tabs/`. Reason: the instruction to create
helper files so the app "runs smoothly", testability without a browser, and the HW5 file had grown to one 2,000-line
script. Long fits run in `ExtendedTask` threads so the rest of the app stays usable.

**D-02 (2026-11-18) Puerto Rico dropped.** The AtlasPlus exports include PR, but the request is "any state", the
ehe-dashboard excludes PR and the Virgin Islands, and PR has no county adjacency to the states. 50 states + DC remain.

**D-03 (2026-11-18) Observation status is a unit-level variable (Seth's correction; TDA-EHE G0-8 convention).** Every
county-year-measure carries `obs_status` in {positive, zero, suppressed, not_available}, plus `cases_lo/cases_hi`,
`prev_status`, `status_changed` and `run_length`; it is shown in the maps, the Data & suppression tab, the PDF reports
and the tooltips. The sidebar toggle applies to every tab: **exclude** (default; reproduces HW5 and the paper) or
**include** at the lower bound (1 case), midpoint (2.5) or upper bound (4), always flagged (`is_bound`). Back-tests and
the predictive check score only published values in every mode.

**D-04 (2026-11-18) STI suppression gets no bounds.** In these exports STI "Data suppressed" is whole-jurisdiction
non-reporting (Maryland 2021, Connecticut 2022, Kalawao HI), not small counts: there is no interval to impute from, so
suppressed STI cells stay missing in every mode. The HIV [1, 4] interval comes from AtlasPlus publishing HIV counts as 0
or ≥ 5.

**D-05 (2026-11-18) Population parquet.** One long table (`fips, state, year, source, population, method`) with four
sources: AtlasPlus-implied total (2000-2024; default), AtlasPlus-implied 13+ (2008-2024), 2020 Census (PS21-2102
workbook) and ACS 5-year (2023 only). The implied denominators are the rates' own denominators, so weights and rates
are consistent by construction; their 2020 totals match the Census to within 0.1% for the median county (tested). ACS
covers 2023 only because api.census.gov refused the build environment; `--fetch-acs` adds years on the Mac. Methods are
recorded per row (implied / interpolated / carried / state_share / published).

**D-06 (2026-11-18) Interactions on centred log rates, inside the model pipeline.** Products are formed after median
imputation and centring at the training means (so a main effect is the effect at the other variable's mean, and the
products are not collinear with the main effects), then standardised with everything else. Families: own t-1 ×
each covariate t-1 (HIV × chlamydia / gonorrhea / syphilis when the target is HIV), covariate × covariate t-1, and own
t-1 × neighbours' own t-1. Only covariates that are included interact, as the request ties the interaction to "whether
chlamydia, gonorrhea or syphilis is included".

**D-07 (2026-11-18) Connecticut vintage.** CT's 2020+ data are on the nine planning regions (HIV from 2020, STIs from
2023 in these exports) and earlier STI data on the eight legacy counties. Maps draw whichever geography carries data in
the selected year; the adjacency file has no legacy counties, so their edges come from the 2021 polygons with a 50 m
tolerance. No crosswalk between the two geographies is attempted (it would fabricate a series). Consequence: no CT
planning region has a pre-2020 base year; the app says so and suggests base year 2023.

**D-08 (2026-11-18) Space-time lags only.** Neighbour covariates enter as W·y(t-k) and W·x(t-1), never W·y(t). Every
regressor is then known at forecast time and there is no simultaneity (a penalised STARX/SLX forecaster, not a SAR
model). W is row-standardised over the neighbours observed that year, so a suppressed neighbour drops out instead of
counting as zero; neighbours may lie in other states by default (toggle).

**D-09 (2026-11-18) Neighbour definitions.** Contiguity from the Census adjacency file (shared boundary, not centroid
distance), k-nearest by great-circle centroid distance (default k = 5), inverse distance within a band (default
100 km). Global Moran's I uses a permutation p-value (499 draws) and the normal z; LISA uses conditional permutation.

**D-10 (2026-11-18) Training pools.** State (HW5 default), state + out-of-state neighbours (buffer ring, as TDA-EHE D11
does for topology), or the selected counties only. The pool is recorded in every report.

**D-11 (2026-11-18) Inference defaults.** WCB with 9,999 Webb draws (the paper's setting; 999-4,999 selectable); the
placebo test that chooses between WCB and CR2 defaults to 200 shuffles × 199 draws per design (the paper used 1,000 ×
399; that takes minutes per state in an interactive app and can be set in `config.py`). WCB is the default method
because the regions have few clusters (5-19 counties in California).

**D-12 (2026-11-18) Statewide base over all the state's counties.** `w_state` divides by the base-year mean over every
county in the state, not only the assigned ones, so the statewide index does not change when the regions are redrawn.
Unassigned counties are left out of every regional statistic.

**D-13 (2026-11-18) Population weighting uses fixed base-year populations.** When the toggle is on, P_i from one
chosen source and year (default: the index base year) weights the regional base mean, the regional mean, the
regressions (WLS) and the predictive check. Fixed weights (Laspeyres-type) keep the weights from moving with the
outcome. The predictive check always computes both configurations, so every index report answers "does weighting
improve prediction?" whatever the toggle shows.

**D-14 (2026-11-18) Starting regions.** California starts from the paper's v2 regions (a button restores them).
Every other state starts from four k-means clusters of county centroids ordered north to south; the user repaints any
county by clicking. Region names are remembered per state for the session.

**D-15 (2026-11-18) What every report records (Seth's instruction).** State, counties, regional assignments, index
base year, weighting configuration, model specifications and evaluation period, plus suppression mode, data-file
times and a configuration hash (SHA-256 of the record, 12 characters) printed in every page footer and the PDF
metadata. The forecast report records the STI Index's current regional assignment too, marked "recorded for
completeness; this report does not use it", because the instruction covers every report.

**D-16 (2026-11-18) One source for the methods.** `stif/methods.py` feeds the Methods tab (SVG equations), the
mathematical appendix of every PDF (PNG equations) and `docs/METHODS.md`, so the three cannot disagree. Equations
render with matplotlib mathtext, so no LaTeX installation is needed.

**D-17 (2026-11-18) Reports with reportlab.** PDFs are built in Python (reportlab + matplotlib figures, DejaVu fonts
shipped with matplotlib) rather than Quarto/LaTeX, so a report builds in seconds on any machine with only `uv sync`.
Each PDF is archived under `reports/` with its JSON record and a line in `report_log.jsonl`; the Report log tab lists
them. Headings travel with the figure that follows them; long county lists split across continuation rows.

**D-18 (2026-11-18) Maps without tiles.** Plotly `choroplethmap` with the `white-bg` style (no tile server, works
offline); plotly is pinned below 7. Zoom is computed from the state's bounds for MapLibre's 512-pixel tiles.

**D-19 (2026-11-18) Restricted EHE data.** The PS21-2102 workbook extracts are local-only: `data/` is git-ignored, the
app footer says "local use only", and nothing is deployed.

**D-20 (2026-11-18) Data limits are explained, not crashed on.** A configuration that cannot be fitted raises
`pipeline.RunError` with a plain explanation shown in the app: Alaska (every county HIV value suppressed and no 13+
denominator to bound it), DC (one county: use the buffer-ring pool), Connecticut (geography change; base year).

**D-21 (2026-11-18) Headless pipeline.** `stif/pipeline.py` holds the run and report functions the app's buttons call;
`scripts/make_report.py` and the tests call the same functions, so a command-line PDF equals the app's PDF for the same
configuration (same hash).

**D-22 (2026-11-18) TDA-EHE is a style guide only (Seth's instruction).** Borrowed: `# R:` equivalents in docstrings,
the Rosetta file, dated decisions, PROGRESS with exactly one next action, obs_status as data, the buffer-ring idea.
Not borrowed: any code, data path or import. The Census adjacency file was copied from TDA-EHE's reference folder as a
data file (it is a public Census file).

**D-23 (2026-11-18) ACS downloads go to this project's cache.** `build_population.py --fetch-acs` writes to
`data/cache/acs/` here and only reads the ehe-dashboard cache, so no source folder is modified.

**D-24 (2026-11-18) Model choice and intervals as HW5.** Intervals are out-of-fold residual quantiles within county
size quartiles (log 13+ or total population at t-1); the preferred model is HW5's rule (lowest county RMSE, ties within
2% broken by fewer non-zero coefficients). CV folds hold out whole years. With `Spec.hw5()` the forecasts equal HW5's to
1e-8 (tested).

**D-25 (2026-11-18) 2024 STI values.** As in the paper: STI rates for 2024 (not yet published) are forecast by OLS of
the rate on its lag, pooled over the state's counties, fitted 2015-2023, and flagged; the toggle "Include forecast
2024 STI values" removes them.

**D-11a (2026-11-18) Placebo default confirmed by Seth.** 200 shuffles × 199 draws stays the default. D-15 (the
forecast report recording the index regions) remains open pending Seth's review.

**D-26 (2026-11-18) ACS years to be fetched on the Mac (Seth: "this should be done").** api.census.gov is refused by
the egress allowlist of both the cloud workspace and the VM on Seth's Mac (HTTP 000, connection rejected), so the key is
not the obstacle. The fetch runs in macOS Terminal with the key already kept in the ehe-dashboard `secrets.toml`;
downloads go to `data/cache/acs/` here (D-23).

**D-27 (2026-11-18) ACS 2010-2024 in the population parquet.** Seth ran the fetch on macOS: 47,142 county-years,
no duplicates or non-positive values. Checks: ACS "2019" is within 1.1% of the AtlasPlus-implied 2019 total for the
median county (95th percentile 5%); ACS "2020" differs from the 2020 Census by 2.2% at the median, as expected of a
2016-2020 period estimate. The full test suite passed on macOS (32 tests). Open: the four retired FIPS codes listed in
docs/SOURCES.md are not yet recoded, so ACS weights for base years 2010-2014 miss Oglala Lakota SD and Kusilvak AK,
and Bedford County VA omits Bedford city before 2013. The AtlasPlus default weights are unaffected.

**D-28 (2026-11-18) Retired ACS county codes recoded (Seth's instruction).** In `build_population.py` (`ACS_RECODE`):
46113 → 46102 and 02270 → 02158 carry their values unchanged (`method = recoded`; renames with the same boundaries);
51515 is added into 51019 for 2010-2013 (`method = merged`; the 2013 merger). A rename that meets its new code in the
same year stops the build rather than double count. 02261 Valdez-Cordova stays as published. Correction to D-27: before
the recode, missing ACS counties were weighted by AtlasPlus totals with a note, not dropped. After it, ACS weights need
that fallback only in Alaska and Connecticut (code changes); the note now names the assigned counties affected, e.g.
Connecticut's planning regions with an ACS year before 2022. Result: 47,138 ACS county-years, 2010-2024; every ACS code
except 02261 is on the map. Tests: `test_acs_codes_match_the_map`, `test_acs_weights_need_no_fallback_outside_ak_ct`,
`test_read_acs_recodes_and_merges`.


**D-29 (2026-11-19) Reproduction code and parquet_data.zip (Seth's request).** Each report can be shipped with
standalone code that rebuilds its tables, figures and results outside the app, natively in Python and in R:
`stif/codegen.py` fills a template (`stif/repro/{index,forecast}_template.{py,R}`) with the report's configuration
record, so a script carries the PDF's configuration hash, and archives the bundle beside the PDF under `reports/`. The
scripts import nothing from the app; they read `parquet_data/` (or `STIF_DATA_DIR`), check each file's md5 against the
report's, and write CSV tables and PNG figures. Why templates rather than translating the app's code automatically:
a translation of pandas/scikit-learn into R is not reliable enough to sign a report with; hand-written equivalents are,
once a test compares them with the app. Every script opens with a note to convert it with an LLM if another language
is wanted, and to check the converted output against the CSV files. Agreement, by test: the Python scripts reproduce the
app exactly (index for CA, WI, NH; forecasts for WI, DE, NM in several specifications). The R index script agrees to
about 1e-14 on every deterministic quantity; bootstrap p-values and placebo rates use R's random numbers. The R forecast
script reproduces Ridge (closed form, SVD cross-validation), the naive benchmark, intervals, Moran's I and LISA to
rounding; LASSO and elastic net use glmnet with the penalty mapped to scikit-learn's objective (y standardised,
λ′ = α(r/σ_y + 1 − r), α′ = (r/σ_y)/(r/σ_y + 1 − r), β = σ_y γ) and agree to scikit-learn's convergence tolerance
(about 1e-4 in log forecasts). Where two grid penalties tie in cross-validation within that tolerance the languages
can choose different penalties: Wisconsin 2020 (CV MSE 0.095652 vs 0.095657) and Delaware 2016. A tightly converged
scikit-learn (tol 1e-10) makes R's choice there; the app keeps scikit-learn's default tolerance so its numbers do not
move. `parquet_data.zip` (`scripts/make_data_zip.py`, or the button in either Report tab) holds every data file the app
reads, with a manifest of bytes and md5; it includes the three `data/ehe` PS21-2102 extracts because Seth asked for all
of them, and its README marks them local-use only (`--exclude-restricted` leaves them out; no script reads them).

**D-30 (2026-11-19) A zero base leaves the index undefined.** Found while testing D-29 on Vermont: where every county
with a published base-year rate had 0 (VT HIV diagnoses in all four regions, 2019), the base is 0 and w = rate/0 was
infinite, which crashed CR2 (`SVD did not converge`). The index is now missing there (`w` and `w_state` divide only by a
positive base), the measure keeps its column in the wide table, and the report and Table 1 name the affected cells
(`sti_index.zero_base_note`). A later base year, or bounds for suppressed cells, may define it. The templates follow.

**D-31 (2026-11-19) Cluster-robust inference needs three counties.** Also found on testing (New Hampshire's default R3
has two counties): with two clusters and year effects one county's year-demeaned data mirror the other's, so
the two cluster scores are equal; the normal equations make them sum to zero; so both are zero and the cluster-robust
variance is identically zero (with fixed county weights too) and CR2 reported SE ≈ 1e-16 and p ≈ 1e-24, noise that R and Python
resolved differently. CR2 and the wild bootstrap now return blanks with fewer than three counties (the slope and R² are
kept), and the report says so. The bootstrap still takes that cell's Webb draws, so the random stream, and every other
cell's p-value and interval, is unchanged; the CA parity tests confirm it. Placebo already required three counties.

**D-32 (2026-11-19) Report Assets (Seth's request).** Each Report tab has **Report Assets (.zip)** beside the PDF button
(CLI: `make_report.py --assets DIR`): `report.qmd` plus every figure (PNG, the PDF's own bytes) and table of the report,
to rebuild it by hand in Quarto from the results. The report Builder logs each element it places, and `stif/assets.py`
writes that log out, so the .qmd cannot drift from the PDF. Tables come three ways: Markdown pipe tables are what the
.qmd includes, because they render to PDF, HTML and Word alike (the better format for Quarto); `.tex` (booktabs,
longtable past 28 rows) for LaTeX documents, as asked; `.csv` for the values. Figures and tables are cross-referenced
(`@fig-03`, `@tbl-02`). Checked by rendering the Minnesota and Delaware outputs with Quarto 1.11 to HTML.

**D-33 (2026-11-19) The mathematical appendix is optional.** A checkbox on both Report tabs (default on; CLI
`--no-appendix`). The record carries `math_appendix` and the summary table says whether it was included, but the
configuration hash ignores it (with `generated` and `pdf`, it is presentation, not configuration), so a report and its
reproduction code keep one hash either way.

**D-34 (2026-11-19) Gaps and missing designs are drawn, not dropped.** Seth's Minnesota run (his regions are the
default four clusters) showed (a) trend lines falling vertically where a regional index is 0 (log 0 = −∞) and (b)
regression panels with R1 and R2 missing for HIV diagnoses. Now (a) trend lines break at a year with no index or an
index of 0 and a dotted segment bridges the gap (`sti_index.gap_bridges`; app, PDF and both templates), and a panel
names regions with nothing to draw; (b) every regression panel lists the assigned regions in order R1 to R4, a design
with no estimate is an empty grey circle at 0, Table 2 keeps its rows ("no estimate"), and the figure captions, table
notes and the app say why (`sti_index.missing_cells`: here, the HIV-diagnoses index is undefined in R1 and R2 because
every published 2019 rate there was 0; R1 has no positive HIV-diagnosis rate in any year). The county scatter drops
the empty region columns and widens the rest, and its caption names them. Index performance joins the unweighted and
weighted dots with a grey bar, as in the paper.

**D-35 (2026-11-19) Map zoom capped at 3×; year sliders play.** Maps may zoom in at most log₂3 levels past the
figure's own view (MapLibre `setMaxZoom` after every draw, in the Plotly binding), so they cannot blow up. Every year
slider that drives a map or a year view (Data & suppression, Forecasts, STI Index › Levels & map, Population, the last
now a slider) has a play button that steps one year every 5 seconds and loops.

**D-36 (2026-11-19) No demographic detail (Methods M1).** AtlasPlus county data by sex, race/ethnicity or age band, and
above all their interactions, are mostly suppressed, so the app uses all-ages, both-sexes, all-races county totals and
does not distinguish by sex, race or age. Stratified analyses are for a later version.

**D-37 (2026-11-19) Report Assets: numeric tables, tinytable, Typst (Seth's choice; replaces D-32's table formats).**
`.tex` tables only work in LaTeX documents and freeze the formatting, so the assets now carry the numbers instead:
each table is a `tables.NumTable` (or `LongTable` for the forecast report's model comparison), i.e. the numbers at
full precision with one column per quantity (Table 2's slope, interval bounds and R² are four columns, not one
string) plus a display rule. Python prints the PDF's table with the rule; the assets write the numbers to CSV and the
same rule as R (`tables/_stif_tables.R`), and each table's chunk in `report.qmd` rebuilds the printed cells and draws
them with `tinytable::tt()`. A test checks that R prints every table of a report character for character as the PDF
does (28 tables across the Minnesota index and Delaware forecast reports). `report.qmd` renders with Typst (built into
Quarto; no LaTeX), and `--to html` still works. The `.md` files stay as a fallback for rendering without R; the `.tex`
files are gone (`tinytable::save_tt()` writes LaTeX if ever needed). Fixed on the way: the model-comparison table
marked the naive forecast's coefficient "1 (fixed)" on every row ending in "t-1", interactions included; it now marks
only the own lag. Checked here: the Typst build (Markdown fallback, 20 pages with the appendix, math and
cross-references correct) and the R cell parity. Not checked here: the tinytable chunks themselves, because the cloud
R (4.3) cannot load current tinytable (it needs newer knitr/xfun than were installable); that is the next action.

**D-38 (2026-11-19) A run belongs to the state it was launched in.** Seth asked whether switching state clears what
the app holds. It did not: the Forecasts and STI Index tabs kept their last run after a state switch and showed only
a "settings changed" warning. Reproduced in the browser: after a Delaware run, switching to Minnesota left Delaware's 15
trend lines on the STI Index tab and Delaware's forecasts on the Forecasts tab, and the Report buttons would have built
Delaware's report under a Minnesota file name. Now every run is stamped with a counter that the state switch
increments, so a switch clears both tabs' results and the specification comparison, a run still computing when the
state changes is dropped when it finishes, and switching back does not bring an old run back. Within one state, a
changed setting still keeps the last run on screen with the warning, as before. Browser sessions never shared results
(each session has its own reactive state); what is shared across sessions is by design: the reports/ archive and
Report log, and the in-process computation caches (functools.lru_cache), which are keyed by the full configuration,
so they make reruns faster and never show one configuration's results for another. Painted regions and selected
counties are remembered per state within a session, so leaving a state and coming back keeps them.
`tests/test_app_state.py` checks this end to end in a headless browser (skipped without Playwright and Chrome).

**D-39 (2026-11-19) Maps: 1:1 minimum zoom, 3× maximum, panning near the state (Seth's request; extends D-35).** Every
map figure carries its state's bounding box in `layout.meta.stif_map` (the national map: the lower 48 to fit, a wider
box so Alaska and Hawaii stay reachable). The Plotly binding computes, from the map window's real size, the zoom at
which the box fits the window (1:1, the same formula as `figures.view`), and sets MapLibre's minimum zoom to it, its
maximum to that plus log₂3, and its pan bounds to the 1:1 view widened by a quarter of the window on each side. A new
view (another state, another figure) opens at the 1:1 frame; until the user moves the map, a window resize re-fits
it; after that, a resize only recomputes the limits. Checked in the browser: California opens at 1:1 and cannot zoom
out past it, stops at 3× in, and a far pan stops at the margin; Rhode Island opens fitted to a 238-pixel-wide window.

**D-40 (2026-11-19) Index performance reads by region (Seth's request).** The chart and its appendix table now run top
down R1 to R4, and within each region HIV diagnoses on chlamydia, gonorrhea and syphilis, then HIV prevalence on the
same three (`sti_index.performance_rows`, shared by the app, the PDF and both reproduction templates). Every design of
an assigned region has a row; one with no estimate is an empty grey circle at 0, as in the regression panels. The bar
joining a design's unweighted and weighted skills is in its region's colour (R1 green, R2 yellow, R3 blue, R4
red-purple, as in the region map). Because colour now means region, weighting is shown by shape: hollow dot
unweighted, filled dot population-weighted (the old grey/blue dots would have vanished against R3's blue bar). A thin
rule separates the regions.

**D-41 (2026-11-19) The county scatter is in the app, behind a toggle on the Regressions tab (Seth's request).** The
scatter had only ever been in the PDF (Figures 4 and 5). The Regressions sub-tab now has a switch, "Slopes and
intervals" (the coefficient panels) or "County scatter", and in the scatter view a second switch for HIV prevalence or
HIV diagnoses; the table and notes below stay in both views. Rows are chlamydia, gonorrhea, syphilis; columns the
regions with data, R1 first; hover names the county and year. On the way, the points were made to be exactly what the
regression sees: the main sample's years, and both indexes demeaned within region-year with the run's population
weights when the run is weighted (before, the PDF demeaned unweighted and drew the weighted slope over the points). So
sum(w x y) / sum(w x^2) over the plotted points equals the reported slope (Frisch-Waugh-Lovell; tested to 1e-10 in
both modes), and in a weighted run point size shows the county's weight, which is what makes large counties pull the
line. `sti_index.scatter_points` and `main_slope` are shared by the app and the PDF.

**D-42 (2026-11-20) Trend lines: solid through reported years, dashed across the years between (Seth's request;
extends D-34).** Seth: instead of sharp jumps where data are suppressed, join reported data with a solid line in the
series' own colour, and bridge the missing years with a dashed line between solid dots, so the trend is less noisy
and the gaps in reporting are visible as gaps. Before, the Forecasts county panels broke the actual line at every
suppressed year with nothing across the gap (isolated years were stray dots), and the STI Index trends bridged gaps
with a faint dotted segment. Now one rule (`sti_index.gap_bridges`, given `positive=False` for linear axes so that a
published 0 counts as reported) draws both:
- **Reported years** are filled dots in the series' colour joined by a solid line.
- **Years not reported** (suppressed or not available; for the regional index, no index or an index of 0, which a
  log axis cannot show) are a gap that a dashed segment in the same colour bridges, from the last dot before it to
  the first after it. Leading and trailing gaps are not bridged (nothing to join).
- **Bounds stay off the line.** In an include mode the bound used for a suppressed HIV year is still the pink cross;
  the actual line no longer runs anywhere near it. The bridge is drawing only: no value is interpolated, and every
  estimate, forecast input and score is unchanged.
- **Line styles keep one meaning each.** Dashed now means "years not reported", so the naive forecast (the same grey
  as the actual line) is dash-dot, model forecasts stay dotted, and the 2024 STI forecast on the index trends is a
  hollow circle reached by a dotted segment (the PDF drew that segment dashed). Legends carry "Not published
  (bridged)" / "Missing years (bridged)" and "2024 STI forecast" keys when they occur; captions and notes say so.
- Applied in the app (`figures.forecast_grid`, `figures.trends_fig`), the PDF (`pdf_figures.forecast_panels`,
  `pdf_figures.trends`) and all four reproduction templates (the R forecast script used to drop unpublished years
  and join the rest with an unbroken solid line, which hid the gaps). On the way: the Forecasts grid legend moved
  into the top margin (it overlapped the first row's county names), and the PDF forecast panels label whole years
  (they read 2007.5, 2010.0, ...).

**D-43 (2026-11-21) The county scatter labels its y-axis (Seth: "Install axes on the output regressions. There's no
reason that needs to wait.").** The scatter (D-41) named only the x quantity, so the HIV quantity on the y-axis had
to be read from the title. Both versions now carry "<HIV measure> index, difference from the region's mean that
year" on the y-axis: `pdf_figures.scatter` with `fig.supylabel` (the STI row labels stay on each row), and
`figures.scatter_fig` with a rotated annotation in a 70-pixel left margin (the row titles are on the right). Drawing
only: no number, test or template changes; the reproduction templates do not draw this figure. Layout checked by
rendering mock-ups of both figures in the cloud (matplotlib 3.11, plotly 6); not yet rendered from the app on the Mac.

**D-44 (2026-11-21) Suppressed HIV counts are multiply imputed by default (Seth: "Update the app to include imputation
with Rubin's rules including STI covariates into all calculations ... This is the new default, instead of simply
excluding these observations. However, leave an option to exclude suppressed observations").** Why: a suppressed HIV
count is interval-censored (1-4; AtlasPlus publishes 0 or >= 5). Treated as missing it is missing not at random:
excluding it drops exactly the county-years with a few cases and keeps the zeros, so a small county enters only in
its zero years. Treated as censored it is coarsened at random (Heitjan and Rubin 1991), ignorable given the interval.
Found on California R3 (config 6b3303d839c8): Mariposa (0 positive, 9 zero, 8 suppressed) had the highest county
slope in R3 (1.64 x the regional slope) purely from the zero floor; bounds at 1 and 4 cases moved it from 1.31 to
0.03. Rules considered in a cloud session and dropped: a fixed 2.5 cases; Seth's neighbour-based expected-value
rule (replaced by a recognised method at his request); a constant-rate Poisson per county (uncongenial: it omitted
the analysis variables, Meng 1994).
What the app does now (`stif/imputation.py`, `sti_index.compute_mi`; Methods M2):
- **Imputation model**, one per region and HIV measure over all its county-years 2008-2024: NB2 with the 13+
  population as offset, county effects, year effects and the region's chlamydia, gonorrhea and P&S syphilis indexes
  (every variable of the 24 regressions, so congenial); suppressed counts censored to 1-4. Negative binomial because
  the large counties are overdispersed under these terms (CA R3 diagnoses: Pearson dispersion 2.9, Kern 7.6).
  Counties with only published zeros are left out of the fit (nothing to impute; a_i would go to -infinity). Small
  designs (under three rows per parameter) take a linear year trend instead of year effects; a partly missing STI
  index is mean-filled with an indicator, a wholly missing one (D-30) dropped.
- **Draws**: data augmentation with flat priors and normal-approximation steps (dispersion from its profile
  likelihood, refreshed every 10 iterations; coefficients from N(beta_hat, (Z'WZ)^-1) at the drawn dispersion; each
  suppressed count from the NB truncated to 1-4); burn-in 200, thin 4, M = 50 (config `MI_*`), seed SEED + 44.
- **Analysis**: the whole published-data pipeline on each completed panel: index, bases, regional means, the 48
  regressions with CR2, robustness, cross-sections; the predictive check on the first 10 panels, fitted on the
  completed panel and scored on published rates only (D-03).
- **Pooling**: slopes and CR2 by Rubin's rules with Barnard-Rubin df, nu_obs = nu_com (1 - lambda), nu_com the
  Satterthwaite df (constant across imputations). Barnard and Rubin's small-sample factor (nu+1)/(nu+3) is left out:
  it was derived for residual df and cut Satterthwaite df of 1.7-6 by a third to a half even with nothing imputed
  (California R2 intervals widened 2-5 fold with lambda = 0). Without it a design with nothing imputed keeps its
  published-data interval exactly (tested). Indexes, bases, R², robustness slopes and cross-sections are averaged
  (exact for anything linear in the counts). Single imputed county-years, if ever reported, use the mixture interval
  (`imputation.mixture_interval`): their lambda is 0.6-0.97 and the Barnard-Rubin t has under one df.
- **Inference** under imputation is CR2 + Rubin: the wild bootstrap and the placebo test have no standard pooling
  rule, so they apply in exclude mode only (bears on open question 2 for Adams).
- **Options kept**: exclude (the published-data analysis, unchanged and tested against the 6b3303d839c8 report) and
  the three bound modes. The Forecasts tab uses published values under imputation (forecasts were not changed).
- **Figures and reports**: imputed county-years are dark-ringed in both scatters at their mean imputed value (pink, the suppressed colour, is also R4's region colour); maps
  show mean imputed indexes; the report gains an imputation-model table (imputed county-years, mean count,
  dispersion, STI coefficients, the largest share of a slope's variance due to imputation) and MI wording throughout.
- **Reproduction code**: the Python template reproduces the pooled report exactly from `imputations.csv`, which the
  bundle now carries (the draws are an input, like the data: R cannot reproduce numpy's stream, D-29). The R template
  has no imputation path yet and stops with a message; R parity is still tested in exclude mode. Open item.
- **Effect on California (config 6b3303d839c8, exclude -> impute)**: R1 HIV-diagnosis slopes fall from 1.97 to 0.54
  (chlamydia), 0.34 to 0.04 (gonorrhea, interval now spans 0) and 0.05 to 0.01 (syphilis): R1 had 154 of 323
  diagnosis county-years suppressed, and excluding them had inflated its slopes. R3 is stable (gonorrhea 0.294 ->
  0.299). Designs with nothing imputed are unchanged.
- **Regions with no positive published count** (Vermont R2-R4 HIV diagnoses: only zeros and suppressed cells): in
  exclude mode the base is 0 and the index undefined (D-30). Under imputation a suppressed base-year cell means the
  true base is positive, so the index is defined; its slope is identified only by which county-years are zero and
  which are 1-4, and the pooled intervals say so (df 0.6-2, half-widths 3-43). D-30 now binds under imputation only
  when every base-year county-year is a published zero. Tested (test_imputation.py); the D-30 rendering tests run
  the Vermont fixture in exclude mode.

**D-45 (2026-11-23) 2024 STI values come from the forecaster, fitted region by region, first (Seth: "Configure the
app so that, when the STI Index is run, FIRST the machine learning forecasts (ridge, lasso, elastic net) are run for
the relative regions as selected, and the forecast selection from that report is used in STI Index. Report the CI
bands in STI Index from the forecast model that won. Report the models that won for each region R1, ..., R4 on the STI
Index app screen."); amends D-25.** `stif/sti_forecast.py`; `IndexConfig.sti_forecast` ("ml", the new default, or
"ols", the paper's pooled OLS of D-25). `pipeline.run_index` runs the forecasts before anything else; `si.index_rates`
puts them into every rate panel the run uses (published, exclude-mode panel under imputation, predictive check).
- **One winner per region and STI** (12 at most), because the forecaster forecasts one target at a time; the screen
  shows them as a region x STI grid ("for each region R1-R4"). Pool: the region's counties with a published rate.
  Choice: the Forecasts tab's own rule (D-24: lowest rolling back-test RMSE on log(1 + rate), ties within 2% to the
  sparser fit), scored on the region's published county-years through 2023. 2024 value and band: the winner's
  forecast and 95% interval (out-of-fold residual quantiles within county-size quartiles) for every county with a
  published 2023 rate, the same county-years the OLS fills, so the method change moves values, not coverage.
- **No HIV covariate.** The Forecasts tab's default for an STI target includes HIV diagnoses at t-1. Here that would
  build each 2024 STI value partly from 2023 HIV and manufacture part of the 2024 HIV-on-STI association the
  regressions then measure, so the specification is own lags t-1..t-5 plus the other two STIs at t-1, no
  interactions, no neighbour lags, published values (STI suppression has no bounds, D-04, so the suppression mode
  does not matter and the forecasts depend only on the state and the regions; cached on those).
- **Fallback:** a region with fewer than two counties with data, or no back-test year, keeps the pooled OLS for that
  STI and says so (screen, report, record).
- **Bands:** the regional 2024 band averages the county bounds over the region's base with the index's weights
  (`sti_forecast.bands`), the comonotone rule of the Forecasts tab's basket total: conservative. Shown as error bars
  on the 2024 points of the trends figure (app and PDF; the regions' 2024 points are nudged apart, the axis follows
  the trend to 1.35 times beyond it and a band cut by it ends in an arrowhead), in a table under the trends, in the
  Levels & map hover (county bands) and in the report's forecast section. As before, the regressions' standard errors
  ignore forecast error.
- **Records and reproduction:** the record carries `sti_2024_forecast_method` and `sti_2024_forecast_models` (settings,
  and per region x STI the model, the back-test span and every model's RMSE); records without the method key (all
  reports before today) rebuild as "ols" (`pipeline.index_config_from_record`). The reproduction bundle carries
  `sti_forecasts_2024.csv` and both templates read it in place of refitting, the D-44 precedent: the forecaster has
  its own reproduction code. Tests pin the paper-parity fixtures (California v2 vs the R outputs) to "ols"; the NH
  codegen parity now runs the "ml" path, and a new test covers the "ols" path.
- **California v2 (exclude, CR2) under "ml":** winners R1 Ridge/EN/LASSO, R2 EN/Ridge/LASSO, R3 EN/Ridge/LASSO,
  R4 EN/LASSO/EN (chlamydia/gonorrhea/syphilis). The winner beats the naive last-value forecast in 10 of 12 designs
  (not R2 or R4 gonorrhea). 2008-2024 slopes move by at most 0.044 (R1 HIV diagnoses on syphilis, 0.523 -> 0.567);
  no 5% verdict changes. The ML syphilis forecasts revert toward the 2019-2022 level (R4 index 0.79 in 2023 -> 1.04
  in 2024; the OLS gave 0.93), where the OLS mostly restates 2023.

**D-46 (2026-11-23) A-la-carte STI Index reports (Seth: "Add a set of boxes to generate 'a la carte' reports, so that
if a specific section is all that is wanted, the entire report is not generated at the end.").** The STI Index Report
tab gets section checkboxes (`reports.INDEX_SECTION_LABELS`: summary, definitions, 2024 forecasts, trends,
regressions, county scatter, levels, 2024 cross-section, index performance, suppression, limits, map, appendix tables;
"All sections" / "None" buttons). A section left out is neither computed nor drawn (a one-section CA report builds in
0.3 s instead of 6 s); the configuration summary and the full configuration record are always in (D-15), the
mathematical appendix keeps its own checkbox (D-33). The Forecasts report already had sections. `report_sections`
joins `NOT_HASHED`: like the appendix, sections are presentation, so a PDF, its Report Assets and its reproduction
code keep one hash whichever sections are ticked; this applies to the forecast report too (its hash previously
changed with the sections; every hash changes with the 1.4.0 version anyway). CLI: `make_report.py index
--sections forecast trends`. File names carry the section when one is chosen (`..._forecast.pdf`).

**D-47 (2026-11-23) Population Dashboard with Moran's I by region (Seth: "Build and integrate a panel to visualize
Moran's I in the Population & EHE tab. Rename that tab to Population Dashboard. Include an option to import STI Index
results (if one was run), linking the user directly to the state that the index result was run in. Then, within the
regions the user defined, visualize Moran's I within the state of choice, using the same report as before.").**
`stif/moran.py`, tab "Moran's I". The import holds the last finished STI Index run of the session (kept in
`ctx.last_index`, so a state switch that clears the STI Index tab, D-38, does not lose it); "Import STI Index
results" switches the global state selector to the run's state and sets the scope to its regions. Read "the same
report" as the same run: its state, regions and names. Statistics are the Forecasts tab's (D-09: global I with 499
permutations seeded by year and the normal z; LISA by conditional permutation), on log(1 + published rate) of any of
the five measures or log population of the chosen source; per region, W keeps only pairs inside the region
(row-standardised there), five counties per group-year. Published values only: 2024 STI forecasts and imputed HIV
counts are not data. Within a region the index is the rate over a constant and I is scale-invariant, so the panel's
I holds for the index too (tested). Outputs: I by year per region (outlined points p < 0.05), the selected year's
table (I, E[I], z, p, counties), a LISA map computed within regions, a cluster count table and a CSV with the
configuration in every row. Without an import the panel works for the whole state.

**D-48 (2026-11-23) Hang watchdog (Seth: "In the case that a process is hung (for 30 seconds), throw a message
'Error: Check terminal for any error codes'.").** `stif/watchdog.py`, `HANG_SECONDS = 30`. Hung means no progress,
not long: a multiply imputed run takes minutes and is healthy. Every long computation calls `watchdog.beat()`
(imputation draws, each completed panel, each regression design, placebo shuffles, each forecast year of each model,
Moran's I years, LISA counties, report pages), a no-op outside a job. Three layers: (1) the STI Index, Forecasts,
specification-comparison and Moran's I runs and every report download are watched jobs; the app polls every 2 s and a
job with no beat for 30 s puts the message on screen and writes the job, its last step and the worker thread's stack
to the terminal (withdrawn if it moves again); an exception prints its traceback; (2) a pulse on the event loop with a
daemon thread dumps every thread's stack if the loop itself is blocked for 30 s; (3) the browser shows the message if
the session stays busy for 30 s or the connection drops. To make (1) possible, report downloads became async: the PDF,
Assets and code bundles build in a worker thread (`watchdog.run_in_job`; one build at a time, `pipeline.BUILD_LOCK`,
because pyplot is not thread-safe). Before, a 10-30 s build ran on the event loop and froze the whole app, which is
the likely "hang" behind error-11-23-26 (the RuntimeWarning logged there is harmless; see PROGRESS). The STI Index and
Forecasts status lines now show the current step of a running job.

**D-49 (2026-11-23) County scatter year slider (Seth: "Under the County Scatter regressions tab, add a slider for all
the years that it displays ... so that only 2020 - 2024 might be displayed ... This will cut down the visual
noise.").** A range slider over the run's main-sample years (`figures.scatter_fig(res, hiv, years)`); app only, the
PDF scatter is unchanged. Each point is demeaned within its own region-year, so hiding years does not move the
others; the black line stays the slope estimated on all years, and the panel ("slope 0.83 (all years)") and caption
say so. Not drawn: a slope fitted to the shown years only, which would be a different estimator (open question).

**D-50 (2026-11-24) Index OLS: regional time-series regressions on demand (Seth: "go under STI Index and add a new
tab in between Regressions and Levels & Map ... titled 'Index OLS' ... HIV_index_R1 = β0_R1 + β1 G_index_R1 + β2
C_index_R1 + β3 S_index_R1 + ε_R1 ... calculated on-demand ... include OLS regression options for HIV_index_R1 = β1
G_index_R1 + ... + β4 G_index_R4 ... Output four graphs ... stacked vertically of the form Y = X'β + ε ... Generate a
separate report from this page ... and incorporate this report into the main parent report. Include tick boxes to
determine whether to include ad hoc tests"; later: "Add, in supplemental equations section: primary regression +
HIV_index_t-1 * 1,G,S,C options, reporting AR(1) behavior").** `stif/index_ols.py`; Methods M9. Seth confirmed the
readings below on 2026-11-24 except where noted.
- **Unit:** the regional index series w̄_{jRt} of the run (one observation per region-year; the run's weighting
  decides the mean), not the county panel. OLS over the years, unweighted across years.
- **Primary (own):** HIV_{R,t} on the region's G, C and S indexes, per region and HIV measure. β0,R, the "region fixed
  effect", is each regression's intercept (separate regressions per region make them the same thing).
- **Ad hoc (cross):** HIV_{k,t} on every assigned region's index of one STI, per dependent region k. The request's
  equation has no intercept; it is kept by default (without one R² is uncentred and F only rejects "the index is
  zero", which an index near 1 never is) and a switch drops it.
- **Supplemental (dynamic):** the primary model plus ρ HIV_{R,t-1} (AR(1)), alone or with one cross interaction
  (HIV_{t-1} − mean)(STI_j − mean). Both factors centred at the sample means (the D-06 convention), so ρ is the
  persistence at the mean STI index and β_j the effect at the mean lagged HIV index; fit, γ and F do not move (tested).
  The lag comes from the full series. An own interaction (HIV_{t-1}²) was proposed and declined by Seth.
- **Years:** a slider over 2008-2024, default the full range (Seth: 2008-2015 in the request was an example only).
  2024 STI values are the run's forecasts and are flagged in every table note.
- **Inference:** classical OLS (t on n − p df), stars at 0.10 / 0.05 / 0.01, F of the slopes, Durbin-Watson and the
  largest centred VIF. Under multiple imputation (D-44) each model is fitted to every completed panel's regional HIV
  index (`res["mi"]["region_hiv"]`, now stored by `compute_mi`), coefficients pooled by Rubin's rules with the D-44
  Barnard-Rubin df (ν_com = n − p) and F by D1 (Li, Raghunathan and Rubin 1991) with its denominator df capped at
  n − p, so a model with nothing imputed keeps its classical test exactly (tested; HIV prevalence in NH shows it).
- **Figures:** four panels stacked R1 to R4 in the region colours; x the fitted X'β̂, y the observed HIV index, the
  y = x line; point diameter proportional to the region's population that year (the run's population source,
  nearest year where it has none; one scale across panels); year labels as subscripts. Ad hoc: the same, one figure
  per STI. Supplemental: tables only (the request asked for its AR(1) behaviour, reported in the tables).
- **Tables:** one row per region, coefficients as "est*** (se)" (new NumTable kinds `coefse` and `ftest`, with R
  twins in `R_HELPERS`), then N, R², adjusted R², F (df), p(F), DW, max VIF (and max λ under imputation). The tab
  exports any table as Markdown, LaTeX (booktabs, stars as superscripts), PNG, or copies Markdown / LaTeX to the
  clipboard (from an off-screen textarea inside the click, so Safari allows it).
- **On demand:** nothing is computed by Compute index; "Run Index OLS" computes the tab's choices in under a second
  (a few seconds over 50 imputations).
- **Reports:** a standalone Index OLS report (`pipeline.index_ols_pdf`, report type `sti_index_ols`, its own hash;
  Report Assets and reproduction code too) and a new section "index_ols" of the STI Index report. Tick boxes on the
  tab choose whether and which ad hoc tests and supplemental equations the reports carry. **Amends D-46:** the
  Index OLS settings are configuration (they change its numbers), so the record carries an `index_ols` block, and the
  hash includes it, only when the section is built or the report is the Index OLS report. The section is off by
  default (app and CLI), so a default report, and every configuration hash cited so far, is unchanged (tested:
  a report without the section has the same hash as before this change).
- **Reproduction (rule 8):** both index templates gain section 4c; `codegen.index_config(..., ols)` writes the
  settings into CONFIG. Python reproduces the app exactly in exclude and imputation modes; R agrees to rounding in
  exclude mode (largest relative difference about 6e-8, in the most collinear designs; R 4.3 in the cloud) and, like
  the rest of the R template, has no imputation path.
- **Reading:** associations between regional series over a few years. With the full window the primary model has
  about 13 residual df, the ad hoc 12, the supplemental 10-11; a short window leaves few, and the tables warn at
  df ≤ 2. The regional STI indexes trend together (California 2008-2024: max VIF 10-26 for the primary models, 162 for
  the gonorrhea ad hoc test), so single coefficients are imprecise even when F is large; DW far from 2 means classical
  SEs are too small.

**D-51 (2026-11-24) Table numbers carry 15 significant digits (fixes the open R/PDF cell from 2026-11-20; amends
D-37's "full precision").** Seth's suite on the Mac: `test_r_prints_every_table_exactly_as_the_pdf` failed on Vermont
Table 1, R4 HIV prevalence base: R printed `123.0`, the PDF `122.9`. Cause: the base is the mean of four rates
published to one decimal, so its true value is the tie 122.95; floating-point summation gave 122.94999999999999 (PDF:
122.9) and the CSV carried those 17 digits. R reads decimals by accumulating the digits in `long double`
(`R_strtod5`, src/main/util.c) and dividing by an exact power of ten; on Apple Silicon `long double` is `double`, and
a 17-digit mantissa exceeds 2^53, so the read was one ulp high (123.0). On x86 Linux (80-bit long double) it is exact,
which is why the test passed in the cloud. Fix (`tables.clean`): a NumTable or LongTable, and every table the report
Builder prints, rounds its float columns to 15 significant digits when it is made. Every 15-digit decimal round-trips
through a double and R accumulates it exactly, so the PDF, the CSV and R format one number on every platform; it also
removes summation noise at a tie, so such a cell now prints as the true decimal value's nearest double does (VT:
122.95 -> 123.0, 84.45 -> 84.5, 1.75 -> 1.8). Checked: no printed cell changes in any table of the California
reports (paper v2 configuration in exclude mode with the pooled OLS, and the app default under imputation); hashes are
unaffected (presentation only). Results, the reproduction scripts and their CSVs are unchanged. New test
`test_table_numbers_parse_exactly_on_every_platform` checks the 15-digit bound on every table CSV, so it would have
failed on Linux too.

**D-52 (2026-11-25) Index OLS: optional HIV prevalence index in t−1 in the primary HIV diagnoses model (amends D-50;
Seth: "program a toggleable default to include region's previous prevalence index when regressing for HIV diagnoses.
So, default is prevalence or diagnosis index against own-region sti indexes, AND option to include HIV prevalence in
t-1 for HIV diagnosis index in t. ... not including HIV prevalence in t and diagnoses in t-1 ... is a trivial
correlation ... hence I will not program that in").** `OLSConfig.diag_prev_lag`, off by default; tab switch "Primary,
HIV diagnoses: + HIV prevalence index in t−1"; CLI `--ols-prev-lag`.
- **Model:** D̄_{R,t} = β0,R + βG G_{R,t} + βC C_{R,t} + βS S_{R,t} + δ P̄_{R,t−1} + ε, per region, where D̄ and P̄ are
  the region's diagnoses and prevalence index series of the run (the same w̄_{jRt} as D-50). Only the primary
  diagnoses model changes. The prevalence model, the ad hoc tests and the supplemental (AR(1)) equations do not take
  the term (reading: the request names the own-index model; extending the switch to the supplemental diagnoses
  equations is a one-line change if wanted).
- **Why one direction only (Seth's reason, recorded in Methods M9):** P_t = P_{t−1} + D_t − X_t in counts (X: deaths
  and net out-migration), so P_t holds every diagnosis through t, D_{t−1} included, and P_t on D_{t−1} is built in by
  the accounting. P_{t−1} holds no diagnosis of year t. The identity is exact only for counts: the indexes divide rates
  by base-year means and average over the counties published each year.
- **Lag:** read from the full series, like D-50's AR(1) lag: a window starting in 2008 starts in 2009 for this model
  (no 2007 prevalence); 2008-2024 leaves 16 years and 11 residual df. Under multiple imputation the lagged prevalence
  index comes from each completed panel, as the dependent variable does.
- **Tables and figures:** the diagnoses table gains the column "HIV prev.(t−1) δ" and a note; the table title says so;
  the figures need no change (observed against X′β̂).
- **Record and hash:** `index_ols.primary_diagnoses_prev_lag` is written only when the switch is on, so every Index OLS
  configuration hash cited before D-52 is unchanged (tested); `OLSConfig.as_record` (the scripts' CONFIG, not hashed)
  always carries `diag_prev_lag`, and a record without it reads as off.
- **Reproduction (rule 8):** both index templates read `CONFIG$index_ols$diag_prev_lag`; Python reproduces the app
  exactly (exclude, on and off; imputation, on), R to rounding (exclude, on and off).
- **Caution:** prevalence carries the residence-definition break (California 2015→16; `claude/Prevalence series breaks
  11-20-26`), which enters this model as the 2017 regressor. With the recommended 2016-2024 prevalence sample the lag
  model has 2017-2024: 8 years, 5 coefficients, 3 residual df.

**D-53 (2026-11-25) Pooled OLS by region under the county scatter (Seth: "Under Regressions > County Scatter > HIV
Prevalence and HIV diagnoses, install pooled OLS regressions ... Pool county-years ... This screen only incorporates
R1, ..., R4 against an individual STI, so you will report pooled OLS fit for every county listed by-region by-year,
and report the table output results including the intercept for region fixed effects. Similar to Index OLS, you will
include a Run Pooled OLS button to allow for dynamic updating as the slider bar is adjusted. This is the coefficient
I will report for individual region sti correlations. Provide table exports in markdown, latex, and .png ... to
concretely compare the multi-index regression and the individual region individual index regressions").**
`stif/pooled_ols.py`; `inference.cr2_design`; Methods M10.
- **Model:** w^HIV_{i,t} = α_R + β_{R,j} w^j_{i,t} + ε, one regression per region, HIV measure and STI j, on the
  main regression's county-years (`sti_index.get_panel`, imputed where M2 imputes) kept to the scatter slider's years.
  α_R is the region's intercept, its fixed effect (one regression per region, as in D-50). No year effects (pooled).
  Weighted runs: WLS with the fixed base-year populations, like the main regression.
- **Not the scatter's line:** the scatter plots within-year differences and its line is the year-effects slope (M6).
  The pooled slope is an exact weighted mix of that within-year slope and the slope of the yearly regional means
  (Methods M10; tested), so the two differ whenever the regional means move together over time. Over the main
  sample's years it equals the robustness table's "No FE" slope (tested, unweighted and weighted).
- **Inference (my choice; Seth did not specify):** CR2 clustered by county with Satterthwaite df for both
  coefficients, the app's cluster-robust standard; county-years are serially correlated within a county, so classical
  SEs would be too small. `inference.cr2_design` is M6's CR2 written for any design; it reproduces `cr2_inference` on
  the year-effects design exactly and equals the CR2 sandwich written out by hand (tested). Fewer than three counties:
  estimate shown without an SE (D-31). Under multiple imputation: each completed panel's county HIV index (now kept by
  `compute_mi` as `res["mi"]["county_hiv"]`), Rubin's rules with ν_com = the Satterthwaite df.
- **Tables:** per HIV measure, a summary (rows R1-R4; columns gonorrhea, chlamydia, P&S syphilis slopes, the Index OLS
  column order, for the comparison Seth asked for) and one full table per STI (intercept α (region FE), slope β,
  N county-years, counties, R², adjusted R², max λ under imputation). Notes give the estimator, the no-year-effects
  caveat, the state, base year, suppression mode and the configuration hash. Exports: Markdown, LaTeX (α, β, δ now
  typeset), PNG, copy Markdown / LaTeX.
- **On demand:** "Run Pooled OLS" computes all 24 designs for the slider's years; moving the slider marks the tables
  stale until the next run (as Index OLS).
- **Record and hash:** `records.index_record(..., pooled=)` adds a `pooled_ols` block (report type
  `sti_index_pooled_ols`) only when asked, so no existing hash changes (tested). The tables cite that hash; the
  reproduction code from the same pane carries it.
- **Reproduction (rule 8):** both index templates, section 4d (`CONFIG["pooled_ols"]`): Python exact (exclude and
  imputation), R to rounding (exclude; the R template still has no imputation path).
- **No PDF report** (not asked); tables and code only.

**D-54 (2026-11-25) Pooled OLS by region in the STI Index report, and its scatter (Seth: "Add it to the final report
output. Also, add a toggle box to generate the scatter plot graphs for the pooled OLS results, with options to export
those as well").** Amends D-53 ("No PDF report").
- **Report section** `pooled_ols`, "Pooled OLS by region", between County scatter and Index OLS; **off by default**
  like Index OLS (D-50), so a default report and every hash cited so far are unchanged (tested). Window: the county
  scatter slider's years (the Report tab's note says which; CLI `--pooled-years`, default the main sample's years).
  Contents per HIV measure: the pooled scatter, the slopes summary and one table per STI, through the Builder only
  (rule 9), so Report Assets carry the figures and every table as numeric CSV (checked). The record carries the
  `pooled_ols` block and the hash includes it only when the section is built; the tables cite the report's hash.
- **Reproduction code from the Report tab** now passes the opt-in sections it would rebuild (Index OLS and pooled OLS)
  with the STI Index report's own record, so the bundle carries the PDF's hash (tested). Before this, ticking Index
  OLS gave a PDF whose hash the Report tab's code bundle did not carry (a gap since D-50, fixed here).
- **Scatter toggle** "Show the pooled OLS scatter plots" next to Run Pooled OLS: per HIV measure, rows gonorrhea,
  chlamydia, P&S syphilis, a column per region with an estimate; county-years on the index scale (not demeaned) with
  the fitted α̂ + β̂x, "β (se), n" in each panel; hollow 2024 points, dark rings for imputed values, point size the
  weight in weighted runs. Exports: PNG (200 dpi), SVG and PDF (vector), each with its caption drawn in. Under
  imputation the points are the imputation-averaged HIV indexes and the line the Rubin means, which are exactly OLS on
  those points (tested).
- **Templates:** both write `pooled_ols_points.csv` (compared with the app: Python exact, R to rounding) and
  `fig_pooled_ols_<hiv>.png` (matplotlib; ggplot2 in R when installed).

**D-55 (2026-11-25) CR2 is the default inference of the index run; a message bubble flags the bootstrap's scope
(amends D-11; Seth: "set the default on the index run to CR2, with a note that pops up when bootstrap is selected that
it is compatible with excluding suppressed regions. Just a message bubble").**
- **Default:** CR2 with Satterthwaite df, from one constant (`config.DEFAULT_INFERENCE`) used by the tab's Inference
  buttons, `IndexConfig` and `make_report.py index` (`--inference cr2`). WCB and the placebo choice stay selectable.
- **Why:** since D-44 the default suppression mode is multiple imputation, where the run always uses CR2 + Rubin (the
  bootstrap and the placebo test have no pooling rule), so the WCB default was a setting the default run never applied:
  its record showed `inference` CR2 beside `inference_setting` WCB. D-11's reason (few clusters) still holds for exclude
  mode, where WCB is one click away. The paper's v2.2 configuration (6b3303d839c8) already used CR2.
- **Bubble:** while WCB or the placebo test is selected, a speech bubble under the buttons (`index_tab.WCB_NOTE`,
  style `.stif-bubble`): "The wild cluster bootstrap and the placebo test apply only when suppressed HIV county-years
  are excluded or entered at a bound (left sidebar). Under multiple imputation the run uses CR2 with Rubin's rules."
  Client-side only (`ui.panel_conditional`); nothing on the server changes. Readings: "suppressed regions" taken as
  suppressed HIV county-years; the bound modes are named because their runs take the bootstrap too (only `impute`
  skips it); the placebo option gets the bubble as well because it runs the bootstrap.
- **Found on the way and fixed:** `regressions()` takes the CR2 table only when the setting is exactly "CR2", and the
  CLI passed lower case, so `make_report.py index --inference cr2` returned the WCB table labelled "cr2". With cr2 as
  the CLI default that would have hit every CLI run. `IndexConfig.__post_init__` now maps any spelling to WCB, CR2 or
  placebo and refuses anything else.
- **Hashes:** a configuration keeps its hash. A run that takes the default now records `inference_setting` CR2, so
  "the default run" hashes differently than before D-55 (under imputation its numbers are unchanged; in exclude mode
  its main table is CR2). A CLI report made with `--inference wcb` before D-55 recorded "wcb" and would now record
  "WCB"; none of the archived reports in reports/ came from the CLI (all carry upper-case settings). Every hash cited so
  far is unaffected.
- **Reproduction (rule 8):** no template change; the scripts read the method from the record, which now always carries
  one of the three spellings.
- **Scope:** this sets the app's default. Open question 2 for Adams (which method the paper reports as primary) is
  unchanged by it.
- **Tests:** tests/test_inference_default.py (default in all three places, spellings, refusal, the checked button and
  the bubble's condition and text).

**D-56 (2026-11-26) The release number is shown; the hash keeps a frozen version stamp (Seth: "The app version has
not recently been updated. Check and update the app version number as necessary."; of three options he chose "Show
1.5.4, keep hashes").**
- **Found:** three numbers for one app. `pyproject.toml` (and uv.lock's root entry) said 1.2.5, unchanged since the
  first commit; `config.APP_VERSION` said 1.4.0, left there since D-50 because it entered every configuration hash;
  PROGRESS.md had releases up to v1.5.4. The frozen label misdescribed the code: 3a9da21e9bdf, which STI_Index_v3.1
  cites as "stif-app 1.4.0", was built 2026-11-25 with the Index OLS and pooled OLS sections, i.e. on v1.5.3 code.
- **Change:** `config.APP_VERSION` = "1.5.4" is the release, shown on screen (the "stif-app 1.5.4 · local use only"
  caption) and written into the PDF metadata (Creator), the Report Assets `report.qmd`, the code bundles (header,
  `config.json`) and every record's `app_version`. New `config.HASH_VERSION` = "1.4.0", frozen: `reports.record_hash`
  hashes a record with `app_version` replaced by `hash_version`. Records now carry `hash_version`, which is in
  `NOT_HASHED`, so it adds nothing to the hash. `pyproject.toml` and uv.lock's `stif-app` entry go to 1.5.4
  (`uv lock --check` passes; nothing to re-resolve).
- **Why not put the release into the hash:** every release would move every hash, starting the night before the draft
  that cites 3a9da21e9bdf, and the pressure to keep hashes would freeze the number again, as it did after D-50. Since
  D-50 the working rule has been that a code change which alters an existing configuration's numbers adds a hashed
  record key (D-52 to D-54 test that old hashes are unchanged; D-55 changed the recorded default). So the hash
  identifies configuration plus data, as docs/DATA_DICTIONARY.md already said, and `app_version` says which release
  built a report.
- **Cost, stated:** the hash does not catch a code change that alters numbers without a new record key. That was
  already so from D-50 to D-55 (the 1.4.0 stamp covered v1.4.0 to v1.5.4). The rule stands: such a change needs a
  hashed key, or a deliberate `HASH_VERSION` bump, which retires every hash at once.
- **Old records:** a record without `hash_version` is hashed with its own `app_version`, so every archived record in
  reports/ still verifies (`record_hash(rec) == rec["config_hash"]`; 10 of 10 on 2026-11-26, 6b3303d839c8 at 1.2.2
  and 3a9da21e9bdf at 1.4.0 included). A 1.5.4 report of 3a9da21e9bdf's configuration on the same data files gets
  3a9da21e9bdf (tested).
- **From now on:** each PROGRESS.md `## vX.Y.Z` release bumps `APP_VERSION`, `pyproject.toml` and uv.lock's
  `stif-app` entry together; tests/test_version_and_hash.py fails when they disagree.
- **Reproduction (rule 8):** no analysis changed, so no template change; the bundles' `config.json` shows the release.
- **Tests:** tests/test_version_and_hash.py (4): one release number everywhere; a release does not move a hash, the
  stamp does; every archived record verifies; the cited configuration rehashes to itself under 1.5.4.
- The run cache proposed in open question 16 (PROGRESS.md) would now be D-57.

**D-57 (2026-11-27) The report's index maps show the base year: HIV in one figure, the STIs in the next (Seth: "The
figure 11 that generates in the PDF currently shows 2024 prevalence, gonorrhea, and 2010 syphilis. Change it: This
should show BASE YEAR HIV prevalence, HIV diagnoses, and a newly defined figure 12 should show BASE YEAR gonorrhea,
chlamydia, syphilis.").**
- **Was:** the STI Index report's `map` section drew one figure whose three panels came from three years: HIV
  prevalence 2024, gonorrhea 2023 and syphilis in the base year.
- **Now:** two figures, every panel in `cfg.base_year`: (1) HIV prevalence and HIV diagnoses; (2) gonorrhea, chlamydia
  and P&S syphilis, in that order. Panel titles read "<measure>, <year> (base year)"; the captions name the base year.
  The colour rule is unchanged (`pdf_figures.index_map`: region hue, shade from the region's lowest index to its 95th
  percentile over 2008-2024). The base year is limited to 2008-2023 (the tab's input), so no panel is a 2024 forecast.
- **In-figure note:** "Suppressed HIV county-years show their mean imputed index" now appears only when an HIV panel is
  drawn; STI cells are never imputed (D-04), so the STI figure says "Grey: no published value" in every mode.
- **Numbering:** `map` is the last figure section and the appendix holds tables only, so the new figure follows the
  HIV map and no later figure is renumbered. In a default report with ML forecasts and imputation these are Figures 11
  and 12; with fewer sections or the OLS forecast path the numbers are lower (CA, base 2010, exclude, OLS: 7 and 8).
- **Section label:** "Index maps, base year (HIV; STIs)". The key stays `map`, so `--sections map` and saved choices
  still work.
- **Hash:** unchanged. Sections are presentation (D-46) and no number changes. Release v1.5.5 (D-56 rule), so a PDF's
  `app_version` tells which map it carries: 1.5.4 and earlier the mixed-year map, 1.5.5 the two base-year maps.
- **Not changed:** the app's Levels & map tab (measure and year are chosen there); the reproduction templates, which do
  not draw the index map (rule 8: no analysis changed).
- **Tests:** tests/test_assets_and_figures.py::test_report_maps_are_the_base_year_hiv_then_the_stis (panels, years,
  titles, captions, the two maps are the last figures and consecutive).
- The run cache proposed in open question 16 (PROGRESS.md) would now be D-62 (D-58 to D-61 below).

**D-58 (2026-11-27) Restore a run from its configuration hash (Seth: "Insert a text field, bottom-left, that will
accept the configuration hash of a previous run and automatically fill in the specifications of that previous run
(state and all particulars) so that it can be run immediately.").**
- **Where:** the last block of the app's left sidebar, pinned to its bottom: a text field, a **Fill in settings**
  button and a status line. A full 12-character hash typed or pasted (alone or inside a footer line or file name) fills
  in at once; the button re-applies it.
- **Lookup (`stif/restore.py`, read only):** every archived record with that hash in reports/: the JSON beside each
  PDF, report_log.jsonl, and `config.json` / `record.json` inside the code and Report Assets bundles; the newest is
  used. A record that no longer hashes to its own `config_hash` (edited by hand) is refused, so the field never fills
  in settings the hash does not stand for.
- **What is filled in:** the state and suppression mode (sidebar), then every hashed setting the record holds. STI
  Index records (sti_index, sti_index_ols, sti_index_pooled_ols): regions and names, base year, weighting switch,
  population source and year, 2024 STI forecast switch and method, inference, bootstrap draws, placebo shuffles,
  predictive-check years; and the unhashed report choices: sections and the appendix box. Index OLS: years, ad hoc STIs,
  intercept, supplemental equations, prevalence lag (the report's boxes follow). Pooled OLS: the county-scatter slider.
  Forecast records (ml_forecast): target, models, covariates, interactions, neighbour terms and weights (k, band),
  cross-state neighbours, training pool, selected counties, comparison county, data-through year, sections, appendix,
  and the Index tab's regions, base year and weighting, which that record also carries and hashes. Records before
  D-45 name no 2024 forecast method; their values came from the pooled OLS, so that is set.
- **Nothing is computed:** the app opens the run's tab and says which button to press (CLAUDE.md rule 5: long fits stay
  user-started ExtendedTasks).
- **Hash check:** after the first STI Index run since the restore, the status line rebuilds the record a report of
  that run would carry (same report type, same Index OLS and pooled OLS blocks) and says either "The run reproduces
  configuration X" or the new hash and the recorded fields that differ (`restore.differences`, one level into nested
  blocks). Forecast runs get no check in the sidebar; their report's hash is shown when the PDF is built.
- **Said, not hidden (notes under the field):** a hash stamp other than 1.4.0 (records before D-56's frozen stamp, i.e.
  stif-app before 1.4.0: the settings come back, the hash cannot); data files changed since the record; a setting the
  controls cannot change (imputations, the placebo's bootstrap draws, a draw count not on the menu, the forecaster's
  lag orders); a forecast record without Index regions clears that state's regions to match.
- **Why the state switch needs care:** switching state lays the starting assignment on a state not seen in the session
  (`_init_state`) and re-derives the population years, covariate choices, data-through range and comparison county.
  The restore stores the record's regions, names and basket for its state before the state input changes, and hands
  the re-derived controls their values through one-shot pending values used when the state, source or target arrives.
- **Hash unchanged:** records gain nothing; no existing hash moves. Release v1.5.6 (D-56 rule).
- **Reproduction (rule 8):** no analysis changed, so no template change.
- **Tests:** tests/test_restore.py (23): hash parsing; lookup in each archive form; edited and missing records refused;
  `differences`; an NH run with every index setting off its default goes record -> settings -> the identical
  IndexConfig, OLSConfig and PooledConfig and the same hash, for all three index report types; placebo settings and the
  notes; a forecast record gives back the identical Spec, models, pool, basket, county and year; the cited
  3a9da21e9bdf and the pre-stamp 6b3303d839c8 read back; the field is the sidebar's last block. Driven end to end in a
  headless copy of the app in the Mac's VM (a websocket client standing in for the browser): restores that switch
  state, population source and forecast target leave every control at the record's value; the NH run after the
  restore reproduces its hash; a changed predictive-check window is reported as `evaluation_period.predictive_check_years`.

**D-59 (2026-11-27) Data files are fingerprinted by content in every new hash (Seth: "Fingerprint all hashes moving
forward by content."; open question 23).**
- **Was:** `data.data_versions()` stamped each data file with its modification time in the computer's local time
  zone, and the stamps were hashed. Found while testing D-58: in the VM (UTC) and under Eastern time the same files
  gave other stamps, so a different time zone, a copy or a byte-identical rebuild changed every hash.
- **Now:** `"sha256:<64 hex>"`, the SHA-256 of each data file's bytes (or `"missing"`), computed on every record (the
  nine files are about 4 MB: 3.5 ms). Not cached: a cache keyed on size and modification time returned a stale
  fingerprint in a test when a file was rewritten within the file system's time resolution.
- **Hash stamp:** `config.HASH_VERSION` 1.4.0 -> 1.6.0, the deliberate retirement D-56 allows, together with D-60.
  Every hash cited so far (3a9da21e9bdf in STI_Index_v3.1 included) still verifies against its archived record under
  its own stamp and data stamps; a new run of the same settings gets a new hash. From now on the same settings on the
  same bytes give the same hash on any computer, in any time zone, whenever the files were written.
- **Restore (D-58):** a record since D-59 is compared with the files by content, an older one by modification time
  (all it has), and the note says so. After a run, a record whose settings all match but whose hash differs only by
  what D-59/D-60 changed (`data_versions`, the stamp, `model_specifications.regression_twfe`), on unchanged data files,
  gets "Every setting of X is reproduced" with the new hash, instead of a list of differences.
- **PDF:** the record table is titled "Data files (SHA-256 of contents; before D-59, modification time)".
- **Not changed:** the reproduction bundles already check the parquet files by md5 against the report's own copy.
- **Tests:** tests/test_version_and_hash.py (fingerprint = SHA-256 of the bytes, unchanged by a new mtime, changed by
  one byte; the cited record still verifies and the new stamp retires its hash); tests/test_restore.py (a pre-D-59
  record of the same settings gets the "settings" verdict; a changed setting or changed data does not).

**D-60 (2026-11-27) Two-way fixed effects (county and year) are a default output of the index regressions (Seth:
"Incorporate two-way fixed effects into the results as a default-output for the index regressions.").**
- **Reading taken:** reported with every run, beside the paper's year-effects model, which stays the main
  specification (Table 2, the coefficient figure, the summary counts). Making it the primary model is a separate
  question (open question 24).
- **Model:** w_HIV(i,t,R) = c(i,R) + a(t,R) + b(R) w_STI(i,t,R) + e, for the same 24 designs and both samples,
  same weights, clusters and inference method as the run (CR2; WCB when that is the method or the placebo test chose
  it; under imputation CR2 pooled by Rubin's rules). Results in `res["results_twfe"]` (same columns as `results`).
- **Estimator (`stif/inference.py`):** `twoway_resid`, the exact weighted residual maker of county and year dummies
  for unbalanced panels (county demeaning, then the fit on the county-demeaned year dummies; FWL on the partition);
  `ols_summary`, `cr2_inference`, `wcb_setup`, `wcb_inference` take `county_fe`. CR2 puts the county dummies in X;
  nested in the clusters they make I - X_g M X_g' singular, and A_g is the symmetric square root of its Moore-Penrose
  inverse (Pustejovsky and Tipton 2018). The bootstrap's closed form holds with the two-way residual maker in place
  of year demeaning (with county effects the re-absorption of v * u_r matters; A carries it). The two-way draws use
  their own stream (SEED + 2), so every year-effects bootstrap result is unchanged (tested).
- **No estimate when:** the two-way model is saturated (n - G - T < 1), or the STI index does not vary within
  counties; fewer than 3 counties gives no interval (D-31). The year-effects model is untouched by these guards.
- **Checked against R:** CR2 SE, Satterthwaite df and p equal clubSandwich's coef_test on lm(y ~ x + factor(year) +
  factor(county)) to 4e-11 (relative) on eight California designs, unweighted and weighted. With population weights
  the match is with `vcovCR(fit, cluster, type = "CR2", target = 1/w, inverse_var = FALSE)`, the convention the
  year-effects model already follows (checked the same day: clubSandwich's default treats lm weights differently, so
  its default CR2 differs from the app's for weighted runs, for both models). The R reproduction script's two-way table
  agrees with the app to 2e-13 (NH, CR2), the Python script exactly (CR2, WCB and imputation).
- **Where it shows:** STI Index > Regressions, a table "Two-way fixed effects: county and year" under the method note,
  with a one-line comparison (signs kept, median slope ratio, intervals excluding zero); the PDF's Regressions section,
  subsection, equation, table (and its numeric CSV in Report Assets) and comparison sentence; one Summary bullet;
  Methods M6 (derivations: FWL on the partition, identification, CR2 with nested effects, the bootstrap); every index
  record's `model_specifications.regression_twfe` (hashed, with D-59's stamp); both reproduction scripts
  (`results_twfe.csv`, `table2_twfe.csv`). The robustness table keeps its "County FE" column (county effects instead
  of year effects).
- **Cost:** CR2 two-way per design is one pseudo-inverse of the dummy design (K = G + T); the WCB two-way setup
  residualises a G-column matrix. Under imputation it runs on every completed panel.
- **Tests:** tests/test_signs_and_invariants.py (+6: residual maker = dummy regression residual; slope, classical SE,
  CR2 SE and df = the explicit dummy design; bootstrap closed form = brute force with re-absorption; no within
  variation and saturation give no estimate, the year-effects model untouched); tests/test_codegen.py (two-way table:
  Python exact under CR2, WCB and imputation; R to 1e-8; the year-effects WCB stream unchanged).

**D-61 (2026-11-28) The code is MIT-licensed (Seth: "Add the MIT license to my stif-app.py project, add commit and
push.").**
- `LICENSE` at the root (MIT, Copyright (c) 2026 Seth Meyer); `pyproject.toml` declares `license = "MIT"` and
  `license-files = ["LICENSE"]` (PEP 639); README section "License".
- **Scope:** the tracked code and docs. Not `data/` (git-ignored; `data/ehe/` stays local use only under rule 3 whatever
  the licence says), not the source folders, and not `www/topojson/usa_110m.json`, third-party map data under its own
  terms.
- **Not changed:** no analysis, record, hash or version (still 1.6.0); `uv lock --check` passes.

**D-62 (2026-11-29) Public deployment: the data are published as an immutable release in Cloudflare R2 and read through
one data layer (Seth: "Include restricted EHE files in the upload. None of that data is private, all of it is public and
arranged by me."). Replaces D-19.**
- **Publication:** every data file the app reads may be published, the PS21-2102 extracts (`data/ehe/`, the 2020 counts
  and the state EHE columns in `data/population/`) included. Data are still never committed to git (rule 7); they are
  published only as a release: `stif/v1.0.0` in the R2 bucket `research-data` (11 files, 7.2 MB; `data_release.json`,
  `scripts/data_release.py`), with a manifest of each file's SHA-256, MD5, rows, row groups, compression and schema,
  plus sources and access dates. A changed file is a new release name, never an overwrite. Wording that said "local use
  only / never deploy" (CLAUDE.md rule 3, README, SOURCES, the Population tab caption, the parquet_data README note,
  the code-bundle captions, `build_reference.py`) now states this.
- **Primary repository:** `~/Workshop/Shiny Projects/Shiny HIV Econometrics` (a clone of
  `seth-meyer/Shiny-HIV-Econometrics` with the git-ignored `data/` and `reports/` copied in); every push comes from
  here. `~/Workshop/Shiny Projects/STI Index App` is a frozen copy.
- **Data layer:** `stif/data_access.py`, used by `stif/data.py` (`STORE`) and `codegen`. `DATA_MODE` unset = the old
  code path (`pandas.read_parquet`, file reads on `data/`); `DATA_MODE=remote` reads the pinned release
  (`config.DATA_RELEASE`) through DuckDB `httpfs`, one connection per Shiny session. No analysis, default, record field
  or hash changed: remote fingerprints come from the manifest's SHA-256 of the same bytes, so a configuration hashes
  the same locally and on the server. New record key `data_release` (in `NOT_HASHED`), shown in the PDF record tables.
- **Exactness, checked:** all 11 files read remotely equal the local reads (`assert_frame_equal`, `check_exact=True`).
  The AtlasPlus panel's categoricals (`obs_status`, `prev_status`) lose their category order through DuckDB, so that
  file is fetched whole (SHA-256 checked) and decoded by pandas.
- **Shared server:** `STIF_REPORT_ARCHIVE=off` keeps reports off the server's disk (shared by every visitor, reset on
  restart); the Report log tab says so. Reports are still built and downloaded with their full records and hashes.
- **Hosting:** Posit Connect Cloud from GitHub (`app.py` loads `stif-app.py`; Python 3.13; `requirements.txt` exported
  from `uv.lock` without the dev and build groups). Settings and open items: `docs/DEPLOYMENT.md`. Not deployed yet; no
  custom data domain yet (r2.dev is for development only).

**D-63 (2026-11-29) The app is Shiny-HIV; one entry file at the root (Seth: "Rename STIF to Shiny-HIV ... change
stif-app.py to shiny-hiv-app.py").**
- **Names:** app title, window title, sidebar footer, PDF metadata, report and code-bundle headers: Shiny-HIV (was STI
  Forecasting / stif-app); `pyproject.toml` name `shiny-hiv`; the archive switch is `SHINY_HIV_REPORT_ARCHIVE`. Kept on
  purpose: the Python package `stif` (Seth: names and files, not packages), `STIF_DATA_DIR` in the reproduction scripts
  (bundles already sent use it), the GitHub repository `Shiny-HIV-Econometrics` (not renamed), and dated records.
- **No hash moves:** nothing renamed is part of a hashed record (`record_hash`), and the data fingerprints are the same
  bytes.
- **Entry point:** `stif-app.py` → `shiny-hiv-app.py`; the separate `app.py` loader is gone. It is Connect Cloud's
  primary file (a hyphenated module imports fine).
- **Folder:** `~/Workshop/Shiny Projects/Shiny HIV Econometrics` → `.../Shiny-HIV`.
- **Data release:** republished as `shiny-hiv/v1.0.0` (same bytes as `stif/v1.0.0`, which was deleted: no deployed app
  read it); `config.DATA_RELEASE` is unchanged (`v1.0.0`), the dataset name in `data.STORE` is `shiny-hiv`.

**D-64 (2026-11-29) Deployed to Posit Connect Cloud from the command line (Seth: "Install rsconnect-python and push it
to posit by CLI").**
- **Live:** https://01a2296c-ee52-0c0f-8c15-771fedda149a.share.connect.posit.cloud/ (account `seth-meyer`, Free plan,
  public), deployed with rsconnect-python 1.34.1 (`scripts/deploy_connect_cloud.sh`). Not linked to GitHub: a push does
  not redeploy; running the script does, to the same content.
- **Bundle:** code only (about 2 MB): `data/`, `reports/`, `tests/`, `resolved/` and build outputs excluded; variables
  `DATA_MODE=remote`, `DATA_BASE_URL` (r2.dev for now), `SHINY_HIV_REPORT_ARCHIVE=off`. Python 3.13 from `.python-version`.
- **Checked hosted:** footer `Shiny-HIV 1.6.0 · data release shiny-hiv v1.0.0`; 51 jurisdictions, California 58 counties;
  the forecast tab opens on California's EHE counties (the EHE tables load from the release); two sessions at once;
  republish keeps the URL; framing allowed. Before deploying, the committed code alone (no `data/`) ran in remote mode.

**D-65 (2026-11-29) The GitHub repository is `seth-meyer/Shiny-HIV` (Seth renamed it from Shiny-HIV-Econometrics).**
- `origin` = https://github.com/seth-meyer/Shiny-HIV.git; GitHub redirects the old URL. Updated: CLAUDE.md,
  `data_release.json` (repository and attribution, for future releases), DEPLOYMENT.md, the shared files' comments,
  the website's project page (code link, citation). Supersedes the "repository not renamed" line in D-63.
- Unchanged on purpose: the published `shiny-hiv/v1.0.0` manifest (immutable; its producer field names the old URL,
  which redirects), dated records, and the website's prose title "Shiny HIV Econometrics" (the project's name, not a
  path). The Connect Cloud deployment is not linked to GitHub, so nothing there changes.

**D-66 (2026-11-29) The report author is blank by default (Seth: the deployed app put "Seth Meyer" on every report).**
- The sidebar's "Author on reports" starts empty, and the default `author` of every report function
  (`pipeline.*_pdf`/`*_assets`, `reports.*_report`) and of `scripts/make_report.py --author` is `""`. A blank author
  leaves out the line under the title, the PDF's Author metadata and the `author:` line of the assets' `report.qmd`;
  a typed name appears as before.
- No hash moves: the author is not part of a hashed record, and `APP_VERSION` stays 1.6.0.

**D-67 (2026-12-01) One BLAS / OpenMP thread per process (Seth: on Connect Cloud, "Compute index" hangs).**
- Observed on the live app (California, paper regions, default settings): the 2024 STI forecasts finished in about
  60 s (17 s on the Mac), then the run sat for more than 8 minutes on the stage after them, fitting the negative
  binomial imputation model (13 s on the Mac). No watchdog message appeared, because the job kept beating; the caption
  kept showing the last forecast step because the imputation loop beat without a label.
- Cause (most likely; confirm with the runtime line below after the redeploy): on Linux numpy's OpenBLAS starts one
  thread per visible core. A hosted container sees the whole machine but is allowed about one CPU, so every small
  matrix product of the imputation model (thousands of `lstsq` / `pinv` / `eigh` calls on 300 x 40 designs) wakes
  threads that then fight over that one CPU. The forecasts (sklearn coordinate descent, single-threaded) were slowed
  only by the slower CPU.
- Change: `shiny-hiv-app.py` sets `OPENBLAS_NUM_THREADS`, `OMP_NUM_THREADS` and `MKL_NUM_THREADS` to 1 before numpy
  loads (an explicit setting still wins). One thread is also the faster choice for matrices this small. The Mac uses
  Accelerate, which these variables do not touch: local timings unchanged (58 s and 60 s).
- Diagnostics: each process writes `[stif] runtime: cpu_count=… affinity=… cpu_quota[…]=… threadpools=…` to the
  server log once (`watchdog.log_runtime`); the imputation loop beats "multiple imputation: imputation model R1,
  HIV diagnoses, iteration k of 400", so the caption and a hang report say where the run is.
- No hash moves: thread count does not enter any record, and no analysis code changed (rule 8 not engaged). On the
  server, results can differ from the earlier multi-threaded deploy only in the last floating-point digits.
- Result after the redeploy (same run, same settings): forecasts 59 s, imputation model 34 s (was 8+ minutes), 50
  completed panels 73 s, index performance 14 s; the whole run 181 s against 60 s on the Mac. The live run's
  timings support the cause; the `[stif] runtime:` line in the Connect Cloud log would confirm it directly.

**D-68 (2026-12-01) Inline math on the Methods page is the size of the display equations (Seth: "too small to
comfortably or legibly read").**
- Before: inline `$...$` was drawn at 12 pt with a 0.04 in crop margin, then squeezed to a fixed `height: 1.15em`, so
  a plain symbol came out at roughly two thirds of the display size and tall expressions (sums, fractions, hats) much
  smaller still.
- Now: `methods.render_inline(tex, 15)` draws it at 15 pt, the display equations' size (`methods_tab.EQ_PT`, shared
  by both), and the page shows it at its natural size. The bounding box is measured first and passed to `savefig`,
  so the distance from the image's bottom edge to the baseline is exact; the image is lowered by that distance
  (`vertical-align`), which puts the math on the text baseline. `.stif-math { max-width: 100% }` keeps a wide
  formula inside a phone screen.
- The PDF appendix is unchanged (its inline math is set by `reports.py`), and so is every hash.
  Test: `test_inline_math_is_display_size_and_on_the_baseline`.

**D-69 (2026-12-03) User manual: an interactive California walkthrough, built by a script, kept local for now (Seth).**
- What: `docs/USER_MANUAL.ipynb`, written by `scripts/build_manual.py` with the json module (no nbformat or
  jupytext). Sections 0-11 follow `USER_MANUAL_BRIEF-stif.md`; each panel gives what you get (the California output,
  drawn by the app's own figure and table functions, Plotly maps interactive), how to read it, what it means for
  California, the controls, interpretation rules and questions in the brief's fixed table layouts, and a pointer to
  `docs/METHODS.md`.
- California only, nuance trimmed for v1 (Seth: the notebook "will pull ONLY from California as the primary example.
  Maps should be interactable"). Audience: live-app users. Small-region threshold k = 5 (rule IDX-RGN-03).
- Numbers: one headless run of the app's defaults per tab through `stif/pipeline.py`, cached in
  `docs/manual_cache/california.pkl` (`--refresh` reruns it). The build computes every number in the prose from the
  cache and runs every code cell once, saving its output, so a refresh rewrites the text. Hashes: STI Index
  95459c17e394, Index OLS d8f29c5c3de9, pooled OLS 80a5cfc5093b, forecasts 0d997cd4c5ba (base year 2019; superseded
  the same day by D-70's paper configuration).
- PS21-2102 data (CBO names and counts, EHE tiers) appear in the manual (Seth, 2026-12-03, overriding the brief; in
  line with D-62). They may be edited out later.
- Location: local for now. The notebook and its cache are git-ignored; the build script is tracked.
- Wording: the brief's seed rule IDX-REG-01 read "years with higher {sti} index values also had higher HIV ...", but
  the year-effects slope compares counties within the same year (M6). The rule now reads "counties with a higher {sti}
  index than the region's other counties in the same year".

**D-70 (2026-12-03) User manual v2: the paper's configuration, two-level map zoom, and a page-by-page interpretation
guide (Seth).**
- Example: the STI Index example is the paper's configuration (Seth: "Base year example: 2010, CR2, 13+ pop for 2010,
  Mono County CA assigned to R4, all to match the paper that I have written"): base year 2010, CR2, multiple
  imputation, unweighted, AtlasPlus-implied population aged 13+ for 2010, the paper regions with Mono County (06051)
  moved to R4. The paper's archived run 3a9da21e9bdf (app 1.4.0) re-runs as 3787eaceeb78: the record behind the hash
  changed after that run (data fingerprints by content, D-59; the two-way model recorded, D-60). Index OLS 2f6d9dbf51f7, pooled OLS 644b91f07d90, forecasts 1482a1fa8a0e. The base year is
  named wherever an index appears (Seth: "Explicitly identify the base year").
- Maps (notebook only; the app's limits stay D-39): two zoom levels, the base view and 2x (Seth: "You can zoom in 2x,
  and you can zoom back out to base. That's it."). Figure-only settings in `scripts/manual_pages/maps.py` lock_zoom:
  scroll zoom off in the renderer config, pan bounds at the base view, fixed size, Base view / Zoom in 2x buttons, the
  modebar zoom buttons removed. Known limits: keyboard +/- can still zoom past 2x (never below base); after a drag
  released outside the map, Base view works again once a drag ends inside it.
- Purpose (Seth, 2026-12-03): "an interactable MANUAL explaining HOW TO INTERPRET everything to a general (medical
  researcher) user ... page by page ..., table of contents, and interactable panes to illustrate and practice
  dynamically"; the rule and question tables come second. Each panel now adds what it can and cannot tell you, the
  clicks in the app, a model sentence for a paper and self-checks (answers behind a click); the rules, questions and
  technical note sit in a collapsed reference block. Teaching figures use Plotly dropdowns and sliders only (no
  ipywidgets: no new dependency), and "Try it" cells have editable settings at the top.
- Structure: pages are modules in `scripts/manual_pages/` (p00_front ... p90_reference) written with one API
  (`common.py`); `build_manual.py` keeps the cache, the facts and the notebook machinery, and `--pages` builds one
  page for checking. The first drafts of the pages were written in parallel by subagents and then reviewed and
  rewritten one by one.
- Correction: v1 said the index "sets every county's rate to 1 in a base year". It sets the region's average county
  index to 1 in the base year (M5); a county's index is its rate over its region's base-year mean.

**D-71 (2026-12-04) The *Paper regions (v2)* button gives the paper's configuration: Mono County in R4, base year 2010
(Seth).**
- Seth: "Change the app's restore paper regions to put Mono county into R4, and base years 2010 to match the manual."
  Closes open questions 2 and 33.
- Regions: `data/reference/default_regions.json` holds the regions of the R script `R/STI_index_v2.r` (Mono County,
  06051, in R3); the paper (v2.2, Table 5) has it in R4, giving R3 15 / R4 6. The correction is
  `config.PAPER_REGION_CHANGES`, applied over the JSON in `index_tab.starting_assignment`. It reaches the button, the
  California starting regions and `pipeline.default_index_config`. The JSON is not edited: it is part of the published
  data release (a change would need a new release and would change the data fingerprints in every record, D-59), and
  the R parity tests (`tests/conftest.py` `ca_index`) compare with the R script, so that fixture now passes the JSON's
  regions explicitly.
- Base years: the button also sets **Index base year** 2010, **Population source** AtlasPlus-implied 13+ and
  **Population base year** 2010 (`config.PAPER_BASE`), the way a restore does (D-58). The app's start-up default stays
  2019 (`DEFAULT_BASE_YEAR`); weighting (off), CR2 and multiple imputation are already the defaults. The button's
  tooltip names the settings.
- Records: a run's record holds its assignment, so earlier runs restore with the regions they used; a California run
  from the button's regions now has a different configuration hash from one before D-71.

**D-72 (2026-12-04) The user manual is hosted on Posit Connect Cloud as a static web copy (Seth).**
- Seth: "Push this notebook to Posit Cloud so it's hosted there and update the link on my website."
- Form: a static HTML page, not a running notebook. Connect Cloud can run a notebook only by re-executing it on the
  server, which would need the app's data and the cached California runs there; the static page needs neither. Every
  figure stays interactive (hover, dropdowns, sliders, the two-level map zoom of D-70); the "Try it" cells show their
  code and saved output, and a note at the top says how to run them locally.
- Rendering: nbconvert does not draw Plotly's notebook format, so `scripts/manual_web.py` writes a web copy with each
  figure also as HTML (plotly.js 3.7.0 from the Plotly CDN, loaded once with the page's require.js set aside),
  rendered by nbconvert run through `uvx` (no new project dependency). Checked: 48 of 48 figures draw on the live page,
  every in-page link resolves.
- URL: https://01a2413a-a7b3-ea15-1ba2-c448fbbb2f87.share.connect.posit.cloud/ (content 01a2413a-a7b3-ea15-1ba2-c448fbbb2f87); linked from the website's Shiny HIV page.
- Pages (Seth: "launches on several pages, one page for each chapter, instead of one huge page"): the web copy is
  17 pages, `index.html` (title, how to use, contents) and one per chapter (`NN-<chapter>.html`), each with
  previous / contents / next links at the top and bottom; links to anchors on another page point to that page. The
  notebook itself stays one file. Checked on the live site: every page loads, the contents links open their chapter,
  all 48 figures draw.

**D-73 (2026-12-12) Data Reconstruction Kit: code and instructions to rebuild the data release from its public sources
(Seth).**
- Seth: a small kit for GitHub so that an LLM knows how to pull the CDC files, the files can be turned into the
  parquets, and the Census data and shapefiles can be downloaded. Folder `Data Reconstruction Kit/` (README.md there).
- The three build scripts and `stif/__init__.py`, `config.py`, `suppression.py` are unchanged copies; new scripts
  download the Census files, fetch ACS (Census API key, never printed), check the AtlasPlus exports, run the build
  (`rebuild_all.py` stages the inputs in the HW5 / ehe-dashboard layout the copied scripts expect) and verify the
  result against the release manifest.
- AtlasPlus has no API: `LLM_ATLASPLUS_EXPORT.md` instructs a browser-capable LLM agent, from the Tables wizard as
  walked on 2026-12-12 (Export itself not clicked). Exports must come from the Result view, not "Underlying data".
- PS21-2102 workbook (Seth chose the fallback): parsed when present (the ehe-dashboard parser, copied); otherwise the
  three published `ehe/*.parquet` extracts are fetched from release v1.0.0 and the state tiers come from
  `ehe_state_tiers.parquet`. The workbook is not published or committed.
- Tested both routes from the original inputs in a fresh environment pinned to `uv.lock`: all 11 release files match;
  7 byte-identical, the workbook-route EHE extracts identical as tables (older pyarrow wrote the published ones), the
  two population files equal to floating-point rounding (max relative difference 1.9e-15, from exp(log(x)) in the
  interpolation). So a rebuild does not reproduce the data fingerprints (D-59); cited hashes need the published
  release.
- Scope (Seth, 2026-12-12): the kit does not account for 2024 STI data, which were not available when the app was built
  (`STI_YEARS = (2000, 2023)`); the LLM instructions export STIs for 2000-2023 only. Using 2024 or later data needs
  further changes to the build and the app, made with care (a high-capability model if an LLM is used) and checked
  against the tests and the published release. The kit is excluded from the app's deploy bundle.

**D-74 (2026-12-12) The README presents Shiny-HIV as a project in its own right, illustrated with screenshots of the
app (Seth).**
- Seth: "I want the repository to showcase Shiny HIV not as a combination of three earlier projects, but as a
  standalone project of its own. The README must contain no reference to old projects (TDA-EHE, Paper STI Index v2,
  etc.). Showcase some of the maps and graphs ..., particularly maps, as illustrations of the app."
- README rewritten: what the app answers, a tour of each tab with screenshots (Forecasts, STI Index, a gallery of six
  maps, Data & suppression, reports), the index and regression formulas, the public data sources, then the existing
  run / test / report / layout / deployment / requirements sections, reworded where they named earlier work. No
  reference to the earlier projects remains in the README.
- The maintainer-only block for rebuilding `data/` from the original source folders moved from the README (where it
  was an HTML comment) to the end of docs/SOURCES.md; the Data Reconstruction Kit stays the route for anyone else.
- Screenshots (15 PNGs, about 4.3 MB, `docs/images/`): taken with Playwright from the app as it is (1.6.0) on data
  release v1.0.0, California and Georgia, at device scale 2, plus four pages of a Georgia forecast report. The
  screenshots on Seth's Desktop could not be reached from the cloud session, so none of them is used. Each image was
  chosen so that no app label naming earlier work shows. `docs/images/` is left out of the app's deploy bundle.
- The app's own labels and texts that name earlier work are not changed here (open question 35); `shiny-hiv-app.py`'s
  docstring now lists the tabs instead of the projects they came from. Provenance stays in DECISIONS, SOURCES and the
  kit, where it belongs.

**D-75 (2026-12-12) What a user reads names no earlier project; "Preset regions" (Seth).**
- Seth: "Let's clean up the areas of the app that reference old work now. Find every area in the app that references
  older work and report back", then, on the inventory (12 places a user reads, plus the CLI help and the manual):
  "Yes, make the renames and update the manual."
- Interface: the California button "Paper regions (v2)" is **Preset regions** (tooltip "Load the four preset
  regions; index base year 2010; ..."); the Regions note says "Starting assignment: the preset regions."; the 2024 STI
  setting is "Pooled OLS on the prior year" and its note drops "The paper's"; bootstrap draws "9,999 (default)"; the
  Population Dashboard captions drop "as in the EHE dashboard". `make_report.py --sti-forecast` help likewise.
- Methods (Methods tab, every PDF appendix, Report Assets, docs/METHODS.md): M2 drops "as in TDA-EHE" and "as in HW5
  and the STI Index paper"; M5's "Paper v2 alternative" is "Alternative"; M8 says "pooled OLS on the prior year".
- `config.PAPER_BASE` and `config.PAPER_REGION_CHANGES` are `PRESET_BASE` and `PRESET_REGION_CHANGES` (the manual
  quotes one to readers). The preset is unchanged: the same regions (Mono County in R4, D-71) and base years.
- User manual: the worked example is "the California preset run"; the archived run 3a9da21e9bdf is described by its
  settings and date (2026-11-25) instead of by who cites it; Mono County's R3 is attributed to the data release's
  default regions file; HW5 / EHE dashboard / paper wording removed. The generic "a sentence for a paper" stays.
- Not changed: no configuration hash moves (records hold setting keys such as `"ols"`, not labels; the Methods text
  is presentation, D-33), so 3a9da21e9bdf and every archived record still verify. Code comments, docstrings and
  internal names that record provenance (`Spec.hw5`, the reproduction tests against the earlier code's stored
  outputs), the published data release's source names (v1.0.0 manifest; a change would need a new release) and the
  records (DECISIONS, SOURCES, DEPLOYMENT, the Data Reconstruction Kit) stay as they are.
- Guard: tests/test_standalone_wording.py fails if any string literal (not docstring) in the app, the CLI, the
  manual sources or the reproduction templates, or docs/METHODS.md, names an earlier project again.
- Release 1.6.1 (labels and appendix text differ from 1.6.0); `HASH_VERSION` stays 1.6.0. The Data Reconstruction
  Kit's copy of config.py is updated to stay identical.

**D-76 (2026-12-13) The imputation sampler gives the same imputations on any computer: symmetric square root, finite
truncated-NB weights, dispersion drawn on a grid (Seth).**
- Seth, on the manual rebuild (`build_manual.py --refresh`) giving other slopes on his Mac than in the cloud: "I want
  to fix this before deploying the manual. I don't want to redeploy." Then "Yes" to the three-part fix below.
- **Found** (`scripts/diag_imputation.py`, run on both machines on identical inputs: cases b8eec075, w 301e7255):
  1. `_mvn` drew beta* = b + Q diag(sqrt lambda) z. LAPACK's eigenvector signs differ between Apple Accelerate and
     OpenBLAS (fixed test matrix: `- - - - + + - -` against `+ + - - + + - -`), so every coefficient draw, and from
     it every imputed count in all seven California frames, differed by machine from the first iteration.
  2. The truncated-NB weights used log1p((j - mu)/(r + mu)), which is log1p(-1) = -inf once r/mu < 1e-16: on the Mac
     122 rows in R1 HIV diagnoses (iterations 223, 270, 279; 223 and 279 are saved imputations 5 and 19) were NaN
     and drawn as 1 (open question 31's RuntimeWarnings).
  3. The cause of 2, on both machines: the dispersion step alpha* = exp(log alpha_hat + se z). R1 HIV diagnoses are
     close to Poisson, so the profile ML of log alpha sat on the optimiser's lower bound (-12); the likelihood is flat
     there and the curvature-based se was noise (0.5 to 15.5 on the Mac, 1 to 9.1 on Linux). alpha* spanned 1e-13 to
     110 on Linux and 2e-20 to 4e9 on the Mac; the IRLS weights mu/(1 + alpha* mu) collapsed, V's largest eigenvalue
     reached 274 (Linux) and 9.8e9 (Mac), and mu reached the e^30 clip. A normal approximation at a boundary estimate
     (Self and Liang 1987).
  The Mac and cloud slopes of the California preset differed within Monte Carlo error (mean |z| 0.37, max gap 0.095
  SE); the R3 prevalence slopes, where nothing is imputed, matched exactly.
- **Change** (`stif/imputation.py`; Methods M2):
  1. `_mvn` uses the symmetric square root Q diag(sqrt lambda) Q': unique, continuous in V, so independent of the
     eigenvector signs and of the basis LAPACK picks within nearly equal eigenvalues (the Mac had relative gaps of
     5e-12 in R1).
  2. `truncated_nb_logweights`: log f(k) = sum_{j=1}^{k-1} log(r + j) - log k! + k [log mu - log(r + mu)]; finite
     for every mu > 0 and alpha in [0, inf] (Poisson at 0, logarithmic series 1/k at inf). Agrees with dnbinom to
     1e-10 where dnbinom is accurate; more accurate than scipy's nbinom where r is large (r = 1e13: ratio p2/p1 exact
     to 6 digits against scipy's 1%).
  3. log alpha* is drawn from its posterior on a grid (griddy Gibbs, Ritter and Tanner 1992), flat prior on
     [-12, 3] (the optimiser's old bounds): 16 coarse nodes locate the mass, 41 fine nodes span the coarse nodes within
     25 log units of the maximum plus one step either side, and the draw is exact for the piecewise-exponential
     interpolation. Refreshed every 10 iterations as before. The density is the **Cox-Reid adjusted** profile
     likelihood l(beta_hat(a), a) - 1/2 log det Z'W(a)Z: Laplace's approximation, with the expected information
     (Cox and Reid's form; NB2's log link is not canonical, so the observed information differs by a mean-zero term),
     to the likelihood integrated over beta under its flat prior, which is what drawing alpha* and then
     beta* | alpha* needs (the plain profile is the wrong marginal; it also understates alpha with 25 to 38 county,
     year and index coefficients). An addition to the proposal Seth approved, which said "profile likelihood": the term raises the median alpha* 1.4-2 fold in the California
     frames and leaves the imputed 1-4 shares within 0.02 (R1 diagnoses 38/26/20/16% either way). Tested against
     quadrature, sign included (tests/test_signs_and_invariants.py).
- **Result, California preset** (cloud): R1 diagnoses alpha* 6e-6 to 0.056, mu at most 11.9, V's largest eigenvalue
  1.5, no non-finite row; in the other six frames median alpha* 0.006 to 0.03 (1.4-2 times before: the Cox-Reid
  term). The same draws
  (hash f9e41d78) with every third eigenvector's sign flipped, with OpenBLAS on 1 thread, and with relative noise of
  1e-14 and 1e-12 added to every least-squares solution and eigenvalue.
- **Checked on Seth's Mac** (arm64, Apple Accelerate; 2026-12-13, commit b6c39cc, his local session): identical to the
  cloud in every line that should match: the `_mvn` draw to 12 dp, the inputs, all 70 checkpoint draw hashes and 7
  frame hashes, all draws f9e41d78, no non-finite row, no RuntimeWarning; after `build_manual.py --refresh` the same
  configuration hashes (STI Index 1b5fb1097a49, Index OLS 8e88dba5717e, pooled OLS 4d52e36ee18e, forecast
  1482a1fa8a0e) and all 24 slopes of the California run equal (largest difference 0.0). Only the platform lines and
  the eigenvector signs differ, which the draws no longer depend on.
- **Cost:** the California imputation takes 31 s instead of 19 s (a full CA index run about 132 s): the grid costs
  ~57 IRLS fits a refresh against ~30 for the optimiser. The coarse pass caps its IRLS at 25 iterations (near
  alpha = 20 scoring converges slowly, where these regions have no mass); the fine pass runs to convergence.
- **Hash:** every imputation-mode run's numbers change, so (D-56 rule) the record's imputation block gains the
  hashed key `sampler_version` ("D-76: ...") and a new `sampler` description; every multiply imputed run gets a new
  hash. `HASH_VERSION` stays 1.6.0; exclude-mode records are unchanged. Restoring a pre-D-76 imputation record
  reports "differs" in `imputation.sampler` and `imputation.sampler_version`, which is right: its imputed numbers
  cannot be reproduced. The reproduction bundles take the imputations as an input (imputations.csv), so neither
  template changes.
- `nb_fit` (profile ML) stays, for tests and diagnostics; the sampler no longer calls it. `scripts/diag_imputation.py`
  now records the grid (mode, fine range) instead of the ML fit and checks the new weights.
- Release 1.7.0 (every default run's numbers change). Open question 31 closed. The manual must be rebuilt from fresh
  runs (`build_manual.py --refresh`) before it is deployed.

**D-77 (2026-12-13) The user manual is built only from runs computed by the checkout's own code, dependencies, data
and settings (Seth: "add the build provenance guard to build_manual.py").**
- Why: the manual's numbers and its version stamp come from cached runs (docs/manual_cache/california.pkl), not from
  the code that is deployed, and nothing tied the two. That is how the web copy came to show 1.6.0 and the numbers of
  2026-12-04 after the app had moved to 1.6.1 (2026-12-12): the cache had not been refreshed and the deploy script
  does not rebuild.
- `build_manual.py --refresh` now stores `provenance` with the runs: `code`, a SHA-256 per module of `stif/` (the
  interface included: the forecast example uses the Forecasts tab's default counties) of its syntax tree without
  docstrings (`ast.dump`), so comments, docstrings and layout change nothing and any statement, name or other string
  does; `dependencies`, the SHA-256 of uv.lock (numpy, scipy, ... and the release number); `data`,
  `data.data_versions()` (the SHA-256 of each data file the records carry, D-59); `settings`, the example's state,
  preset, forecast county and models. Taken before the runs, so it describes the code they imported.
- `load_cache()` (every build without `--refresh`) compares that with the checkout and stops, naming each change
  (e.g. "code: stif/imputation.py", "dependencies: uv.lock"), with `--refresh` as the remedy. A cache from before
  D-77 has no provenance and is refused once.
- `scripts/deploy_manual_connect_cloud.sh` now runs `build_manual.py` first (about 10 s), so a deploy rebuilds the
  notebook through the check and stops on a stale cache; the stale-notebook route is closed too.
- Not included: the platform (D-76 made the runs the same on macOS and Linux) and the Python version, except
  through `ast.dump`, whose output can change between Python minor versions; that asks for one refresh. No override
  flag: `--refresh` is always available.
- No app code changes and no hash moves; release number unchanged (1.7.0). Tests:
  tests/test_manual_provenance.py (docstring and comment edits keep the fingerprint, a number or label changes it;
  each kind of change is named; a stale cache is refused, a current one loaded); the fingerprint and refusal tests
  fail with the docstring stripping or the refusal switched off.


**D-78 (2026-12-17) The manual's wording is corrected where the 2026-12-14 methodological audit found it said more
than the analysis supports; no estimator, default, sample or published number changes (Seth, item by item: A03,
A04, A05, A06 (b), A07 (b), A09, A10, A13, A15, A16, A17; A20 to a separate review). Release 1.7.1.**
- Why: an independent audit (audits/Shiny HIV Manual Audit 12-14-26.md; review in audits/Shiny HIV Manual
  Audit 12-14-26 - Phase A review 12-17-26.md) found statements that hold only under assumptions the manual did not state. Each was checked against
  the code or recomputed before it was accepted; the audit's own rule applied: approving a wording correction is
  not approving a change to an estimator, default, sample or result.
- A03, A09 (chapter 10): the bound settings are two **scenarios**, not bounds: a rate or a mean of rates is bracketed
  by them, a slope or an index need not be (toy counterexample in tests). A published county's rate is fixed in every
  mode but its **index** is not: the region's base-year average includes the suppressed counties (Los Angeles 2010:
  2.88 at 1 case, 2.79 imputed, 2.66 excluded, 2.44 at 4 cases); for a never-suppressed county the 4-case setting
  gives the lowest index. DATA-PRO-03, DATA-REG-02, Q-DATA-12 and the "Robust" self-check corrected.
- A04 (chapter 10): what the imputation model assumes: its 2024 STI inputs are forecasts (D-45); results are
  conditional on the model; two sampler approximations (grid for log alpha, refreshed every MI_REFRESH iterations;
  normal approximation for beta; M2, D-76). The missing convergence flag in `nb_irls` goes to a separate session
  (audits/Prompt A04 - imputation convergence flag.md).
- A05 (chapters 5, 6): a 2024 forecast STI value uses no HIV data but is not independent of HIV, and the 2024-
  inclusive standard errors ignore forecast error; the write-up now quotes the 2008-2023 fit each run already makes
  (CA: 10 of 24 in both; median slope change 0.004, at most 0.035).
- A06 (chapters 3, 6, 13; option b): the 24 designs overlap, which makes "at least one" false alarm less likely than
  for independent tests but "many" more likely, so a count of designs excluding zero is not a test. The manual now
  says so, gives the bound valid under any overlap (Markov: 0.05 x 24 / 10 = 12%) and the number left after Holm's
  correction over the designs (CA: 1 of 10). Computed in `build_manual.facts`; reported beside the results, not a
  new default or a change to the app.
- A07 (chapter 3; option b): the funnel benchmark is not 5% x 46 = 2.3. With whole-number counts and CDC showing an
  HIV count only when it is 0 or at least 5, about 4.4 of the 46 published counties would lie outside by chance
  (`fig_start.chance_outside`: exact Poisson for the drawn limits, conditional on publication; pooled rate taken as
  known, no over-dispersion). 25 lie outside, 11 of them among the 15 counties of 500,000+, which always publish:
  the conclusion stands, the benchmark is corrected.
- A10 (chapter 3): how a denominator is found when a year cannot supply it (implied, interpolated, carried, state
  share; `scripts/build_population.py`).
- A13 (chapter 5): a jump in a region's index "may come from" which counties are counted, not "comes in part".
- A15, A16, A17 (chapters 5, 8; Methods M3; the Forecasts tab's verdict): cross-validation is over the years before
  the origin with whole years held out, not in time order (a perturbation test confirms no later year reaches an
  earlier origin); the preferred model is the lowest back-test RMSE of the penalised models, ties within 2% to the
  fewest inputs, naive a benchmark only, and its RMSE is the one that chose it (a little optimistic); exp(RMSE) - 1 is
  a rough factor on (1 + rate), not a percentage error (the app's verdict said "typical error"; `forecast.py`);
  intervals are nominal 95%, observed 93% held out in CA; scored county-years are the published ones (352 of 464;
  107 suppressed, median population 40,657 against 247,660 scored); the point forecast exp(z) - 1 is median-type.
- A20: inference wording ("wider intervals", CR2 df as low as 1.45, few clusters) goes to a separate review
  (audits/Prompt A20 - inference review.md); unchanged here.
- Not yet decided: A01, A02, A08, A11, A12, A14 (beyond the winner rule above), A18, A19, A21, A22; a second
  release follows. Response to the audit: audits/ (written when all 22 are decided).
- Checked: `build_manual.py --refresh` gives the same four configuration hashes (1b5fb1097a49, 8e88dba5717e,
  4d52e36ee18e, 1482a1fa8a0e), results, TWFE results, county and region indexes, robustness, imputation draws and
  back-test forecasts as before; only `stif/forecast.py` and `stif/methods.py` changed in the provenance record
  besides the release number. New tests: tests/test_audit_semantics.py (7).

**D-79 (2026-12-17) The remaining ten audit findings are settled in wording; the audit has its response. Release
1.7.2 (Seth: "Implement all proposed fixes, including website change and update").**
- Why: the second round of the 2026-12-14 methodological audit (D-78 was the first). As before, wording only: the
  four configuration hashes, results, two-way results, indexes, robustness, imputation draws and back-test forecasts
  are identical after `build_manual.py --refresh`.
- A01: the manual's header names the data release when every local file matches the release manifest by SHA-256
  (`build_manual.release_label`; "all 11 files match"), and says how many differ otherwise. The website's project page
  quotes the current release, and docs/DEPLOYMENT.md now makes updating it part of every release.
- A02 (chapters 6, 13; `stif/reports.py` PDF bullet): an association that fades with county fixed effects is
  *consistent with* lasting differences between counties; the data do not establish an association within counties,
  whose two-way interval is wider. IDX-TWFE-01/02/03, Q-IDX-11, Q-IDX-65, CHK-02, the write-ups and the self-check
  follow. A21 (chapter 13): the checks grid is a tally of four different questions, not a grade.
- A08 (chapter 9): POP-MI-04 requires I > 0, names untested regions and says "consistent with ..., does not
  establish"; POP-MI-03 "no clear evidence that". A11 (chapter 7): IDX-PERF-02 says the weighted and unweighted
  skills score different targets. A12 (chapter 6): compare slopes across regions only in rates. A19 (chapter 5): the
  other counties' indexes *average* below 1.
- A18 (chapter 10): imputed county-years split by measure (233 diagnoses, 46 prevalence of 279); "first cases" and
  "healthier" replaced; DATA-REG-01 says "at least half" to match its >= 0.5 test. A14 was settled in D-78.
- A22: the website says the R script reproduces forecasts and the exclude or bound-setting index runs, and stops in
  the default imputation mode (its imputation path is open question 4); the Python script reproduces every run.
- Response to the audit, every item: audits/Shiny HIV Manual Audit 12-14-26 - Response 12-17-26.md. Still open: A04's
  convergence flag and A20's inference review (separate sessions, prompts in audits/), and the deferred enhancements
  listed there.

**D-80 (2026-12-17) Inference claims match what the run reports: no promise of wider intervals or of 95% coverage;
degrees of freedom and the imputed share are shown beside every interval; the manual records the audit. Release 1.7.3
(Seth: "I approve your suggestions", on the A20 review; and "prepare a section in the manual to track audit findings
and decisions").**
- Why: audit finding A20, reviewed in Phase A (subagent trace, every number rerun here). In the California run the
  imputed share does not predict a wider interval (rank correlation of half-width with lambda -0.50), and the
  two-way interval is wider in only 8 of 24 designs, so D-79's "the two-way interval is wider" was wrong and is
  withdrawn. R2's df of 1.47 for HIV diagnoses on gonorrhea comes from one county: San Francisco holds 71% of the
  region's within-year variation in the gonorrhea index (df 8.0 without it), not from a lack of counties (18).
- Wording (chapters 3, 6, 10, 13, the front page, the glossary, IDX-TWFE-01/02, Q-IDX-11/63/65, CHK-02, the PDF
  bullet): Rubin's rules add the between-imputation variance to a design's variance (its lambda); that is a statement
  about one design, not a comparison across regions or with *Exclude*. CR2 corrects the bias of the cluster-robust
  variance and reports its Satterthwaite df; it does not guarantee 95% coverage. The two-way interval can be wider or
  narrower; compare both. Methods M2: the omitted Barnard-Rubin factor would cut df of 2-10 by 15 to 40 percent (it
  said a third to a half). Methods M6: what CR2 does and does not promise, with the simulation's result.
- Display: `sti_index.table2_df_num`, "Degrees of freedom and imputed share", beside Table 2 in the app
  (`index_tab.table2_df`), the PDF and Report Assets (through the Builder, with `num=`, D-37). Nothing recomputed:
  `df` and `mi_lambda` were already in the results. None under the wild bootstrap (no df). The reproduction
  templates are unchanged: no analysis changed (rule 8), and their results CSVs already carry df.
- Rule IDX-REG-12 (manual): df < 4 says the interval rests on little information and names the county that holds
  most of the region's within-year variation in the STI index when its share is at least 40% (`fig_wrapup.
  dominant_county`). Threshold from Pustejovsky and Tipton (2018), who find the test near nominal or conservative
  from about 4-5 df.
- Coverage (approved by Seth): `scripts/audit_cr2_coverage.py`, a design-based Monte Carlo on the 24 California
  designs (their real STI index, counties and years; HIV side simulated; 4,000 replicates; three error structures;
  year and two-way specifications). Its CR2 equals `inference.cr2_inference` on every design before any replicate.
  Coverage 93.5% to 99.9% (median 96.1%), conservative below df 4 (median 97.7%); lowest R2 prevalence on syphilis,
  df 2.1, unequal county variances. Limits: complete-data intervals only (not the imputation pooling), unweighted,
  normal errors. Seed 20261217; the manual computes it at build time from the cached run.
- Not changed (Seth: no): the Barnard-Rubin small-sample factor stays omitted, as documented in M2.
- Manual page 17, *Audit findings and decisions* (`scripts/manual_pages/p95_audit.py`): one line per finding with the
  decision, the chapter, the record and the sources the audit cited; a note to contact Seth through
  seth-meyer.github.io or a GitHub issue (no e-mail address on the public page).
- Checked: configuration hashes, results, two-way results, indexes, robustness, imputation draws and back-test
  forecasts identical after `--refresh`. Tests: 3 new in tests/test_audit_semantics.py.

**D-81 (2026-12-17) Every imputation model is checked for convergence and separation, and a failure is shown; a model
with no finite fit stops the run with a message saying why (Seth: "Approve 1", option A + B + D of the A04 Phase A
review; "Hold option 1 and release it with the fix": released with D-82 in 1.7.4, which changes its displays as
D-82 says).**
- Why: audit finding A04. Phase A (subagent; every claim rerun here) found the IRLS returns its last iterate at the
  iteration cap without saying so. Over all states' default regions, 14 of 320 models have final fits that stop at the
  cap (3 of them in all 400 draws: MT R2, ND R1, SD R2), and Minnesota's default run crashes with
  `LinAlgError: SVD did not converge`.
- Mechanism (traced on Minnesota R1, HIV diagnoses): every one of its 14 fitted counties is a published zero in 2008,
  and no county-year in the region has a published positive count. A suppressed count is always 1-4, so the
  completed data are positive exactly where a count is suppressed, and the direction "every county effect down,
  every later year effect up" lowers only the 2008 rows: the likelihood rises along it without bound (separation;
  Santos Silva and Tenreyro 2010). The IRLS walks along it to the e^-30 clip (county effects near -40, year effects
  near +30), Z'WZ has an eigenvalue of 3e-15 (condition 1e17), the Cox-Reid term -1/2 log det is rounding noise, and
  at one grid node the eigenvalue comes out <= 0: l_CR is NaN at every node, alpha* is NaN, and lstsq fails. With a
  flat prior the posterior along that direction is improper. The same separation, short of a crash, gives
  pinv(Z'WZ) eigenvalues of -1e7 (MT R2, ND R1, SD R2) and fits that never converge; and in SD R1, MT R4 and OR R3
  it gives fits that report convergence because they stall at the clip, so a convergence flag alone does not find it.
- Change, no number changed: `nb_irls(..., info=)` reports converged, iterations and the last step (loop unchanged);
  `log_alpha_density(..., stats=)` counts the fine pass; `_mvn(..., info=)` reports an indefinite V; new
  `separated_rows(Z, pos)`, a linear programme repeated until no further published zero is separated; `impute_frame`
  adds `n_positive_published`, `n_separated`, `separated_years`, `fits`, `fits_unconverged`, `v_indefinite`,
  `grid_fits`, `grid_unconverged`, `lcr_nonfinite`, `alpha_near_lo` and `alpha_near_hi` to its diagnostics. A
  non-finite l_CR (fine or coarse pass; the coarse one used to end in an IndexError) raises `ImputationError` naming
  the frame, the separated years and the remedies (Exclude mode, or other regions); `pipeline.run_index` turns it
  into a `RunError`, which the app shows in plain words. `sti_index.mi_warnings` writes one sentence per flagged
  model: above the results in the app, in the PDF's suppression bullet and under its imputation table, which gains
  Unconverged and Separated columns. Manual chapter 10 says what is checked; page 17's A04 line records it.
- Hashes: the diagnostics are not read by `records.imputation_block` or any hashed key, and the draws are
  bit-identical (California: configuration hashes, results, two-way results, indexes, robustness, imputation draws
  and back-test forecasts identical after `--refresh`; all 7 models pass, 0 of 2,800 final fits unconverged).
- Tests: 4 new in tests/test_audit_semantics.py (convergence report leaves the fit unchanged; separation found
  where a year is all published zeros, and the IRLS cannot converge there; the diagnostics name the year or the error
  does; warnings only for flagged models).

**D-82 (2026-12-17) Every imputation model can be fitted: separated published zeros are left out, a fit that Fisher
scoring does not converge is redone by Newton's method with step-halving, and year effects need as many positive or
suppressed county-years as parameters. Only runs the fix changes get a new hash. Release 1.7.4 (Seth: "Implement
E1,2,3. Hold option 1 and release it with the fix", after asking for "the exact mechanism of failure and how to catch
it for every state. Defaults aren't good enough when the regions are customizable").**
- Mechanism (audits/... A04 mechanism and fix 12-17-26.md): (a) *separation*. A suppressed count is always 1-4, so a
  published zero is separated when some direction raises the likelihood without bound by sending only zeros' rates
  to 0. With year effects that is exactly a year in which every fitted county of the region is a published zero:
  13 of 320 default models (Minnesota R1 2008: the crash), and all 93 separated models among 3,210 in 480 random
  region assignments (2-6 regions, every state). A linear trend separated once, a one-county region; the LP finds
  every case. (b) *Fisher-scoring cycles*: at large alpha a row's observed information is (1 + alpha y)/(1 + alpha mu)
  times the expected one (about 17 in Campbell County, SD, alpha 8), and the IRLS step can alternate between two
  points for ever (KS R2, MT R3, ND R2, OK R1, and most fits of separated models). (c) Too few positive county-years
  for year effects (one random SD assignment: 9 against 17 parameters; alpha piled at the prior's bound).
- E1: `impute_frame` drops the rows `separated_rows` finds and builds the design again (repeated until none is left).
  Exact in the limit: a separated row's fitted mean is 0, the estimates of everything identified are unchanged
  (Santos Silva and Tenreyro 2010; Correia, Guimaraes and Zylkin 2026, Econometric Reviews 45(9)), and no imputed
  row is separated or moves along a separating direction. It generalises the existing rule for all-zero counties.
- E2: `nb_irls` runs Fisher scoring as before; when that has not converged after maxit >= 100 iterations (draw-time
  and fine-grid fits; the coarse pass stays capped at 25 by design), `_nb_newton` refits from the same start with the
  observed information and step-halving (glm2, Marschner 2011). The NB2 log-likelihood is strictly concave in beta,
  so this converges to the same fixed point. The covariance stays the expected information's (D-76).
- E3: `_design` uses year effects only when rows >= 3 x parameters (as before) *and* positive or suppressed
  county-years >= parameters; otherwise the linear trend. `trend_by_positives` records when E3 decided.
- Hashes (the D-56 rule): every model with no separation, no Fisher failure and enough positives is untouched by
  construction, so a run with none of these is bit-identical and keeps its hash (California: configuration hashes,
  results and draws identical after `--refresh`). A run the fix changed gets `imputation.model_adjustments` (hashed),
  one line per changed model, so its hash moves and its record says why. Restoring an older record of such a
  configuration reports that key as the difference.
- Display: D-81's separation warning becomes an adjustment note (`imputation.adjustment_phrases`,
  `sti_index.mi_adjustments`): in the app's method note, the PDF's suppression bullet and under its imputation table,
  whose "Separated" column is now "Zeros left out". `mi_warnings` warns only of fits that still fail.
- Verified with the released code (scratch harness, `impute_state` with the app's seed):
  every state's default regions (48 states, 320 models): no run stops, 0 of 128,000 final fits and no grid fit
  unconverged, no indefinite covariance (before: Minnesota crashed, 2,062 final fits unconverged in 14 models, 431
  indefinite covariances); 9 models leave out 125 separated zeros, 4 switch to a trend (MT R2, NE R2, SD R2, UT R3),
  44 use the Newton fallback, mostly on the dispersion grid, where Fisher scoring had silently stopped unconverged
  in 46 models. So 19 of 48 default configurations get a new hash; California and 28 others keep theirs. The 59
  random assignments that produced separation (13 states, 533 models): no run stops and nothing unconverged (before:
  1 crash, 19,549 unconverged final fits); all 59 are adjusted. Minnesota end to end: runs, no warning, its record
  lists the adjustments. Methods M2, the module docstring, manual chapter 10 and
  page 17 describe the fix; the reproduction templates read the app's imputations (imputations.csv), so rule 8 asks
  nothing of them.
- Tests: 4 more in tests/test_audit_semantics.py (Newton converges where Fisher scoring cycles, and the score is
  zero there; converging fits untouched; the positives rule; only changed runs carry the hashed key).

**D-83 (2026-12-17) The auditor's residual notes R01–R06: wording corrected; no estimator, number or hash changes
(release 1.7.5).** After the summary of 2026-12-17 the auditor sent six residual notes against commit 5b0cba0
(audits/... Residual notes 12-17-26.md). Each was checked against the code; all six hold. Seth: "Fix and release."
- R01 (A03): Methods M2 still said the 1 / 2.5 / 4 settings "bracket the results". Now: scenarios, which bracket a
  rate or a mean of rates but not a slope or an index; the PDF's suppression note says the same.
- R02: M2 (and the compute_mi docstring, as D-44 had it) said indexes and slopes are "linear in the counts". False:
  every HIV index is divided by an imputed base-year average, and a mean of ratios is not a ratio of means (the
  auditor's 1.5 against 4/3). The code already computes each completed panel's indexes and slopes first and then
  averages; M2 now says so and why the order matters. New test: the pooled county index equals the mean of the
  completed-panel indexes, and in California differs from the index of the mean counts (largest gap above 1e-3).
- R03: M2 claimed the imputation model is "congenial with every analysis" because it contains their variables.
  Withdrawn: sharing variables does not make a negative binomial congenial with normalised, weighted,
  fixed-effects, CR2 analyses (Meng 1994; Xie and Meng 2017, Statistica Sinica 27). M2 and the module docstring now
  say the model keeps the analyses' variables, and claim no congeniality.
- R04 (A06): D-78 said overlap makes "at least one" false alarm less likely and "many" more likely than for
  independent tests. Overlap alone establishes neither: the distribution of the count depends on how the designs
  depend on each other. D-78's sentence is withdrawn; the manual (chapters 1, 6, 13 and the rule IDX-REG-09) now
  says only that, and keeps the Markov bound (at most 12%) and Holm's count, which hold under any dependence.
- R05 (A20): the D-80 table called lambda the "imputed share". It is (1 + 1/M)B / T, the between-imputation share
  of the total variance (Barnard and Rubin 1999), not the share of county-years imputed. Relabelled
  "between-imputation variance share (λ)" in the app, the PDF and the manual, with the definition beside the table;
  the share of county-years imputed stays a separate measure (chapter 10).
- R06 (A22): the README said anyone can rebuild a report from its hash. Now: the hash identifies a configuration
  record; rebuilding needs the data release and, in the default mode, the bundled imputations; the Python scripts
  reproduce every run, the R scripts all but the default imputation mode (deferred). The website's "rerun it in R or
  Python" says the same.
- Numbers: none change (wording and labels only; the new test reads existing results). Configuration hashes
  unchanged.

**D-84 (2026-12-17) The A04 fix is described as tested, not as proved: the follow-up audit's qualifications (its
section 4.4) and a stale docstring corrected; no estimator, number or hash changes (release 1.7.6; Seth: "Fix the five
items as release 1.7.6").**
- Why: the auditor's follow-up review of 5b0cba0 accepted the D-81/D-82 remediation for the configurations tested and
  asked for five qualifications of how it is described. D-83 (1.7.5) fixed R01–R06 but not these; they were found
  still in the source while preparing the technical report (audits/technical-report/). One more stale sentence was
  found by that report's claim check.
- Separation (stif/methods.py M2, `imputation.separated_rows`): along a separating direction the likelihood rises
  towards a finite supremum that no finite beta attains (a separated zero contributes -log(1 + alpha mu)/alpha, which
  rises to 0); it does not rise "without bound". D-81 and D-82 used the old phrase; this entry amends them.
- Concavity (M2, `imputation._nb_newton`): the NB2 log-likelihood is concave in beta and strictly concave only when
  the design has full column rank (`lstsq` takes the minimum-norm step otherwise). D-82's "strictly concave in beta,
  so this converges" is amended accordingly.
- Convergence (M2, manual chapters 10 and 17): Newton's method with step-halving converged in every model of the
  D-82 tests (every state's default regions; the 59 random assignments that had separated). That is evidence for
  those designs, not a proof for every assignment: "always converges" and "make every model converge" are replaced.
  M2 now states that the coarse pass of the dispersion grid stays capped at 25 iterations by design, and that the
  checks count the fine pass and the final fits, so they do not show that each coarse-pass fit converged; and that
  convergence says nothing about the model's adequacy or the sampler's mixing (the follow-up's last caveat).
- Positives rule (M2): enough positive or suppressed county-years for year effects is a rule against too little
  information, not an identification condition.
- Stale docstring (`stif/imputation.py` module docstring): the omitted Barnard–Rubin factor would cut df of 2–10 by
  15–40 percent, as D-80 corrected in M2; the docstring still said "a third to a half".
- Also corrected (an error in D-83): R04's overstatement was in manual chapters 3, 6 and 13, not 1, 6 and 13 (the
  generator file `p01_start.py` writes chapters 1–4; its sentence is on chapter 3). D-83's sentence and the technical
  summary are left as written; manual page 17's R04 row now says 3, 6, 13.
- Manual page 17 gains a table of these qualifications. New test: `test_convergence_wording_claims_no_more_than_was_
  tested` (4 cases) fails if any owning source again says "without bound", "always converges", "make every model
  converge", "a third to a half" or "strictly concave …, so".
- Numbers: none change (wording only; `stif/` changed in docstrings and the Methods text, so the manual is rebuilt from
  fresh runs, D-77). Configuration hashes unchanged.

**D-85 (2026-12-18) Index OLS is retired and archived; Index LASSO replaces it (release 1.8.0, built on the
branch `LASSO-lag-switch`, merged and released 2026-12-19).** Seth's prompt, correction and reporting note are verbatim in
`Changelog/2026-12-18-index-lasso-*.md`; the correction wins where they differ.
- The note Seth asked the documentation to carry:

> The usefulness of Index OLS was not realized, as it needed additional refinement in methodology design to be useful.
> It has been replaced by Index LASSO.

- **Archive.** `stif/archive/index_ols/` holds the estimator, figures, report section, Methods M9 in full and, as text,
  the sub-tab, pipeline functions, reproduction sections and tests. The app, reports, command line and reproduction
  scripts no longer offer it. The record block stays in `stif/records.py`, so a hash cited before still verifies;
  restoring such a record says that Index OLS is retired. The shared OLS, D1 and table-export helpers moved unchanged to
  `stif/ols_tools.py` (pooled OLS uses them).
- **Unit of observation.** Both sections use the regional index, one value per year, as Seth asked. County values are
  never used. "All available years" is read as all observed years: 2000-2023 for STIs, 2008-2024 for HIV, without the
  2024 STI forecasts, which are model output.
- **HIV is both measures.** Ticking H runs HIV diagnoses and HIV prevalence, as elsewhere in the tab.
- **Section 1.** LASSO on lags t-1 to t-3 per region and series; exact path; penalty by AICc, because
  cross-validation folds of two or three years are too small and would train on later years. OLS refitted on the
  selected lags is shown with standard errors and no stars: the same years chose the lags.
- **Lags passed on are the ones LASSO selected**, per the correction ("The following lags were selected by LASSO and are
  available for subsequent predictive analysis."), not the ones significant at 5%.
- **Section 2.** HIV only. LASSO against the last value observed and the "regression benchmark" (the prompt's
  "sophisticated naive": OLS with every selected lag, t-tests, F-test of the STI lags). Needs a check of HIV and of one
  STI. A region where no STI lag was selected has no model.
- **Rolling origin.** Each test year is forecast from a model whose standardisation, penalty, lags and coefficients use
  earlier years only; Section 2 selects its lags again at every origin. A first design that reused the full-series lags
  was dropped: it let later years into earlier forecasts. Test: changing a year and all later ones changes no
  forecast up to and including that year.
- **Imputation.** LASSO on every panel; a lag is selected when half of the panels keep it (Wood, White and Royston 2008);
  OLS by Rubin, F by D1. The imputation model uses all years, so under imputation a test year is not wholly unseen.
- **Report.** New opt-in section `index_lasso`, off by default, so default reports keep their hashes. It prints what was
  run on the tab; if nothing was, "Index LASSO was not run for this report."; if only Section 1 was, Section 1 and a
  sentence on Section 2.
- **What it shows for California** (preset regions, base 2010, 50 imputations): LASSO beats the last value in 2 of
  the 20 Section 1 comparisons (HIV diagnoses in R4, skill 0.28; HIV prevalence in R3, 0.44) and, in Section 2, in 1 of 8
  (HIV diagnoses in R1, 0.009). The STI lags are jointly significant in 1 of 8 benchmarks (HIV prevalence, R1, p = 0.030),
  where LASSO's error is three times the last value's. That is no evidence that the STI lags improve a forecast of HIV.
- **Simulation** (`scripts/sim_index_lasso.py`, 2,000 replications, seed 20261218): with unrelated HIV and STI series,
  Section 2's F-test rejects at the 5% level in 4% of models without persistence and in 17% at autocorrelation 0.9. Its
  p-values are optimistic, and the tables and Methods M11 say so.
- Hashes: `HASH_VERSION` unchanged; a configuration without Index LASSO keeps its hash.

**D-86 (2026-12-19) The Regions tab can suggest regions (release 1.9.0, built on the branch `region-selector-sti`, merged
2026-12-19).** Seth's
prompt is verbatim in `Changelog/2026-12-19-suggest-regions-prompt.md`. Core: `stif/region_suggest.py`; Methods M12.
- **Ward merging, not basins.** Phase 1 (`scripts/eval_region_suggest.py`; 228 state-measure pairs, regions drawn on 2008-2015
  and scored on later years) compared basins of the level surface with contiguous Ward merging, the app's k-means clusters and
  random contiguous regions. Share of later between-county variance explained, basins / Ward / k-means / random: chlamydia
  0.15 / 0.33 / 0.17 / 0.08; gonorrhea 0.16 / 0.36 / 0.20 / 0.10; syphilis 0.13 / 0.23 / 0.19 / 0.08; HIV diagnoses
  0.14 / 0.26 / 0.15 / 0.08; HIV prevalence 0.15 / 0.30 / 0.18 / 0.08. Ward beat basins in 191 of the 228 pairs, so basins are
  used only in the evaluation script.
- **Suppression.** A suppressed HIV count enters at 2.5 cases over the county's 13+ population, never as zero. Against masked
  published values it had the smallest error of the rules tried (RMSE 0.033 for diagnoses, 0.064 for prevalence; as zero,
  0.87 and 1.79). It matters only for HIV-based regions (Seth's note of the same day): STI gaps stay missing, and a county
  needs a rate in half of the window's years or it is left unassigned.
- **HIV prevalence is the HIV default**, because its regions were more stable than those of HIV diagnoses (adjusted Rand index
  0.74 against 0.58).
- **Simulation** (`scripts/sim_region_selection.py`, 500 data sets per state, true slope 0.50, Georgia / Wisconsin). Year-effects
  slope and interval coverage: HIV-drawn 0.34 / 0.34, 76% / 82%; drawn on earlier HIV years 0.37 / 0.38, 84% / 89%; STI-drawn
  0.52 / 0.49, 94% / 96%; geography 0.50 / 0.51, 93% / 95%. Two-way slopes 0.49-0.50 for every source. This confirms the
  prompt's rationale, but coverage is better than its preliminary 59% / 58%; the user-facing text uses the numbers here.
- **Two findings the prompt did not have.** (a) STI-drawn regions are unbiased but less precise: standard errors 1.8 and 1.6
  times those of geography. The help text says so. (b) Pooled OLS by region is biased in the same way as the year-effects model
  (0.36 and 0.37 against about 0.51), so it carries the HIV warning too.
- **Numbering:** R1 has the highest mean level. Minimum size 5, adjustable from 3 (intervals need three counties, D-31); at
  most 4 regions. Default window: the published years from 2008 on.
- **Record:** the block `region_selection` (source, metric, window, k, m, method, modified) is written only when a suggestion
  was used, so every earlier configuration keeps its hash. Painting and *Fill unassigned* keep the source and mark it
  modified; *Clear*, *4 clusters*, *Quadrants*, *Preset regions* and a new state drop it.
- **Fallback to 3 counties** (Seth, 2026-12-19, closing open question 38). When merging at the default minimum of 5 leaves a
  single region, the app tries 3. It is a rule, not a list of states, and applies only at the default: another minimum is the
  user's choice and is used as given. It does not apply to states with fewer than ten counties. The proviso is part of the
  exploratory warning, so it appears with the preview, the regions in use, the results, the PDF and every export. The record
  holds the minimum used (3), `min_counties_lowered_from` (5) and the smallest region's size; these keys exist only when the
  minimum was lowered, so no other hash changes. With the default window, the fallback is used for chlamydia in AZ, MD, MA and
  WY; gonorrhea in AZ, MA and NV; syphilis in MA, NV, NH and NJ; HIV prevalence in AZ, MD, MA, NV and NH; HIV diagnoses in
  AZ, ME, MA and NV.
- **A second wording.** For Nevada's gonorrhea (5 and 12 counties) and syphilis (7 and 10), merging at 3 ends with every region
  at 5 or more. "No split with at least 5 counties per region was found" would be false there, so the proviso says that
  the minimum was lowered and that every region still has at least 5.
- **Water boundaries stay** (Seth, 2026-12-19). The Census adjacency file makes counties that meet only in water neighbours, so a
  region can cross a bay or a lake (Maryland's chlamydia regions cross Chesapeake Bay). The links are kept, because dropping them
  would change the regions that Phase 1 and the simulation evaluated. The preview, the help text, M12 and manual page 5 say so.
- **R script fixed on the way** (in 1.8.0 too): `figures()` stopped with "replacement has 1 row, data has 0" when every
  regression had an estimate, so the script ended before its figures and the steps after them. Found with Maryland; the
  parity test now runs it. Scripts generated by 1.8.0 have this error; 1.9.0 fixes it.
- **Why not below 3:** a region with fewer than three counties gets no interval (D-31).
- **Still no suggestion** (default window): CT, DE, DC, HI and RI (too few counties for two regions of 5); NH for chlamydia,
  gonorrhea and HIV diagnoses, and VT for HIV prevalence (3 also leaves one region); AK for HIV (no published rates). The method
  joins greedily and does not go back, so a valid split may exist that it misses.
- **STI rates stay the default source** (Seth, 2026-12-19, closing open question 39). The help text and manual page 5 now explain
  the cost: the slope is learned from STI differences between counties of one region, and grouping similar counties removes
  much of them. Standard errors 1.8 (GA) and 1.6 (WI) times those of geography; the slope detected in 68% against 88% and
  57% against 68% of data sets (checked against `phase2_simulation.csv`: ratios 1.81 and 1.57).

**D-87 (2026-12-19) 2.0.0: the app no longer contains EHE or PS21-2102 material (Seth).**
- Seth: "We are going to remove all PS21-2102 specific, or EHE-specific, terminology in the application. This will mark v2.0."
  Asked whether to rename or remove, Seth chose to remove the features, and to keep every hash valid.
- **Removed:** the panels *EHE county typology* and *PS21-2102 CBOs*, four headline numbers and the flag columns of the county
  table (Population Dashboard); the *EHE counties* column of the region table (STI Index); the buttons *EHE counties* and
  *PS21-2102 CBO counties* (Forecasts); the paragraph on EHE counties and funded organizations in the STI Index PDF; the three `ehe/`
  files in parquet_data.zip, with `make_data_zip.py --exclude-restricted`; the matching parts of the manual and README. The
  code is kept as text in `stif/archive/ehe_features/`. No index, regression or forecast used these data.
- **Forecasts opens on the state's 10 most populous counties** (all of them in a smaller state), the same set as the *10 largest*
  button. It opened on the state's EHE counties before. The selection is recorded, so a forecast report on the opening
  selection gets a new hash; a report on the earlier selection, chosen by hand, gets the earlier one.
- **Hashes:** two of the removed files were fingerprinted in every record, and one population source was labelled "2020 Census
  (PS21-2102 workbook)" (now "2020 Census county counts"). `reports.record_hash` puts the two fingerprints and the old label
  back inside the hash only, for records with the stamp 1.6.0. The record and the PDF do not show them. Checked by running
  1.9.0 and 2.0.0 side by side: the same hashes for a New Hampshire index, the same index weighted by the 2020 Census, and a
  California forecast.
- **Not changed:** data release v1.0.0 (immutable; it still holds the files), `data_release.json`, the Data Reconstruction Kit and
  the data build scripts, which must be able to rebuild that release; `docs/` history and provenance.
- `tests/test_retired_terms.py` checks the sources for the terms and the hashes for equality.

**D-88 (2026-12-28) A local language model can fill in the settings, and nothing else: the planner (Seth: "Build the
planner").** `stif/planner.py`, `scripts/plan_analysis.py`; a command-line tool, not part of the app and not in a release.
- **What it does:** a question in plain English gives the STI Index or Forecast settings, each marked *your question*, *app
  default* or *implied*, with the problems and warnings, and the `make_report.py` command that runs exactly that. It runs
  nothing. The model (Ollama, on this computer; `qwen3.5` by default) only says which settings the question states.
- **Why the checks:** asked for "the Wisconsin index, population weighted", Qwen 3.5 added a base year of 2010. So every
  value needs its own words in the question (`planner.NAMED`); one without them is dropped and reported, and words with no
  setting to match them stop the plan (`planner.MUST`). A forecast needs its infection named: asked for HIV prevalence or
  hepatitis C, the model answered HIV diagnoses.
- **Suppression:** the printed command always states `--mode`, because `make_report.py` defaults to `exclude` and the app to
  `impute` (D-44). That difference is unchanged here (open question 40).
- **It declines** causal questions, choosing settings by their result, and data the app lacks. An index plan says how many
  slopes the run estimates and that all are to be reported.
- **Score** (`scripts/eval_planner.py`; right = the same configurations and problems as the correct settings give). First
  set of unseen questions: 19 of 30, with 3 plans that were ready to run but wrong. After the checks above were made
  specific to each value, on 30 new unseen questions: 29 of 30, none of them wrong and ready to run (the miss declined
  "Predict gonorrhea in St. Louis, Missouri" instead of asking city or county). One model, one run at temperature 0, and
  Claude wrote the questions, the prompt and the checks, so expect less on other people's wording. The first set's
  questions are now practice questions (54, all right after the changes made on them).
- **Ollama 0.40.26 with `qwen3.5`** sometimes stops replying until the model is unloaded, for a reason not found
  ("thinking" or an `anyOf` shape seemed to bring it on; it also happened without either). `planner._chat` unloads it and
  asks once more after 20 seconds.
- **No new dependency:** plain HTTP to localhost. smolagents was considered and left for multi-step requests, if ever.
- No number, hash, report or app behaviour changes.

**D-89 (2026-12-29) The planner answers questions about the published numbers with DuckDB (Seth: "build this infrastructure
onto the planner branch").** `stif/query.py`; read by `planner._lookup`; same command, `scripts/plan_analysis.py`. It amends
D-88 in one respect: such a question is answered at once, because reading a table changes nothing and takes a fraction of a
second. An index or forecast is still only described.
- **What it covers:** ranking counties or states, a value for a place, years side by side, change between two years (absolute
  or percent), counts of suppressed / zero / published counties, and limits ("at least 20 cases"), on rates or cases of the
  five measures.
- **The model does not write SQL.** It picks from fixed options, and `query.sql` writes the statement from a checked `Query`
  (fixed names, FIPS codes, numbers). A small model's SQL can be valid and wrong: `ORDER BY rate DESC` on this panel drops
  every suppressed county without saying so. Where the question's own words settle a setting (years, limits, measure,
  direction, places) code reads them and they win over the model.
- **Rank ranges:** a suppressed HIV count is 1 to 4, so each county has an interval, and every ranking gives the best and
  worst rank a county can have. Wisconsin 2018 HIV diagnoses: Milwaukee is first of the published rates (14.3) and between
  1st and 6th in truth, because 21 counties are suppressed. Published values are never changed, and nothing is imputed.
- **Not made up:** where CDC gives counts without rates (HIV in Connecticut before 2020; three South Dakota cells) no rate
  is worked out. State figures are sums of the county data and say so; counties without data are named or counted.
- **It stops** on conditions the data cannot honour (race, sex, age, cities, months, "near", "except", averages across
  counties, shares), on a number in the question it cannot place, and on a county name it cannot find or that several
  states have.
- **Score** (`eval_planner.py --set lookup_test`; right = exactly the queries written by hand, or no answer where there
  should be none). First unseen set: 26 of 30, with 3 WRONG RUNs, the worst reading
  "every Colorado county" as Colorado County, Texas. Second, after fixes: 28 of 30, 2 WRONG RUNs (the right data, but not
  cut to the 20 asked for, or one year instead of the trend). Third, after those fixes: 20 of 20. The first two sets are
  now practice. The 84 D-88 questions were all right with the new routing. Claude wrote the questions, keys and code, so
  expect less on other people's wording. One refusal in the third set (people over 50) was the model's alone; the code now
  refuses it too, and any unrecognised adjective before "counties" ("wealthy counties"). Those two changes came after that
  score; the saved replies to all 110 questions still give the right queries.
- **DuckDB in local mode:** `stif/query.py` opens its own in-memory connection. `data_access.py` is unchanged (it must match
  Shiny-TDA's copy), and the app still never loads DuckDB in local mode. Local files and data release v1.0.0 gave identical
  results on the two queries compared.
- No number, hash, report or app behaviour changes.

**D-90 (2026-12-29) `queryextract`: build the report and print only the figures asked for (Seth: "extracts the requested
information from the resulting report in the background, before reporting it in the terminal").** `stif/extract.py`,
`scripts/extract_report.py`, and a y/n/c prompt in `scripts/plan_analysis.py`. Not connected to the app.
- **When it is offered:** the question asks for a slope, coefficient, interval, base-year rate, a numbered or named region, a
  map, or a forecast for a named county. The question's words decide this, not the model. y runs it, n stops, c goes through
  every setting (Enter keeps it) and asks again; a plan with a problem cannot be approved.
- **Where the numbers come from:** the printed `make_report.py` command is run as it is, and the answer is read from that
  report's own tables and figures (Report Assets), with the table number. Nothing is worked out again. The PDF is kept in
  `reports/` as always. Only this project's `make_report.py` can be run, from a list of arguments, never through a shell.
- **Slopes:** if the question does not name the HIV measure or the STI, every matching slope is shown (Region 2 of California
  has six), each with its interval, degrees of freedom, partial R² and the slope with county effects too, and how many of the
  report's slopes these are. Picking one would be picking a result.
- **Maps** are the report's base-year index maps, so a year in a map question becomes the base year, and the output says the
  map shows the index within each region, not the rate. HIV diagnoses and prevalence share one figure. A map of rates does
  not exist in the reports; it would be new work.
- **"Suppressed" without an infection means HIV diagnoses** (Seth), and the answer says so. Asking to list suppressed and zero
  counties together stops; asking how many answers both.
- **Fixed on the way:** "OLS coefficient" no longer sets the 2024 STI method to OLS; that now needs "2024" in the question.
- `make_report.py --assets-only-there` keeps no second zip in `reports/`. No number, hash, report or app behaviour changes.

**D-91 (2026-12-29) Maps of several years in one image (Seth: "run four reports using asyncio, pull the images, delete the
residual report, combine the files"; then: "check across multiple years using a single defined base year").**
- **No base year in the question:** one report per year, each with that year as its base, up to four at a time (`asyncio`
  subprocesses; about 0.7 GB and one core each). If one fails, the others are stopped and nothing is saved.
- **A base year set apart** ("2014 to 2017, base year 2015", "relative to 2015"): one run, and `make_report.py --map-years`
  draws every year from it with the report's own map function (`pipeline.year_maps`). 2024 STI maps are labelled forecasts.
- **What is kept:** one PNG in `reports/`, with the configuration hashes printed on it and the full records in its metadata.
  The reports are never written there (`SHINY_HIV_REPORT_ARCHIVE=off` for those runs), so nothing has to be deleted. A map of
  one year still keeps its report, as in D-90.
- **The two ways give nearly the same shades,** because each region is shaded within its own 2008-2024 range, which cancels the
  base. In Minnesota, base 2014 against 2017, no county-year moved by more than 5% of its region's range; the rest is
  imputation, which averages rate over base within each imputation. What the base changes is the index's scale.
- `c` asks for the years mapped, then for one base year or "each". No number, hash, report or app behaviour changes.

**D-92 (2026-12-29) Questions in plain English are released in 2.1.0 for local use only (Seth).** They need Ollama and `qwen3.5`
on the same computer. On Posit Connect Cloud they would need a language model running somewhere else, so they do not go into the
live app; the code is in the repository for anyone who runs it locally. The app and its results are the same as in 2.0.0, so the
hosted app and the manual are not redeployed.

**D-93 (2026-12-29) Every release goes to the live app, the manual and the website in the same sitting (Seth: "Github changes ->
everything changes to match Github").** This replaces the last sentence of D-92: 2.1.0 is deployed everywhere. The rest of D-92
stands: questions in plain English work only on a local copy with Ollama and `qwen3.5`, and the app, manual (page 2) and website
say so where they mention them.
