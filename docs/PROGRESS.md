# Progress

## v1.0.0 (2026-11-18): built and tested in the cloud workspace

- [x] uv project (`pyproject.toml`, `uv.lock`, Python 3.13); clean `uv sync` + `uv run pytest` pass (32 tests)
- [x] Data build scripts; a rebuild from the sources reproduces every file in `data/` exactly
- [x] Forecasts tab: HW5 parity (1e-8), covariate choice, three interaction families, space-time lags with three
      neighbour definitions, three pools, Moran's I / LISA, specification comparison, PDF with selectable sections
- [x] STI Index tab: any state, four painted regions, base year, weighting toggle (source + year), WCB / CR2 / placebo,
      robustness, index-performance check, full PDF workup; California v2 reproduces the R outputs
- [x] Population & EHE tab, Data & suppression tab, Methods tab, Report log tab
- [x] Every report records state, counties, regional assignments, base year, weighting, model specification,
      evaluation period, suppression mode, configuration hash; mathematical appendix in every report
- [x] Checked end to end in a headless browser: CA (all tabs, both PDFs), TX, CT, DC, AK; DE/RI/WI/NY via the pipeline

## v1.1.0 (2026-11-19): reproduction code

- [x] Report tabs (Forecasts, STI Index): "Download reproduction code" (Python, R or both) and "Download
      parquet_data.zip"; `scripts/make_report.py --code`, `scripts/make_data_zip.py` (D-29)
- [x] Python scripts reproduce the app exactly; R scripts agree to rounding (index, Ridge) or to solver tolerance
      (LASSO, elastic net); tests in `tests/test_codegen.py`
- [x] Fixed on the way: a zero base no longer gives an infinite index (D-30); two-county regions get no cluster-robust
      inference (D-31); every state's index and PDF build without error (sweep 2026-11-19)

## v1.2.0 (2026-11-19): report assets and figure fixes

- [x] Report Assets (.zip): report.qmd + figures (PNG) + tables (Markdown, LaTeX, CSV) on both Report tabs (D-32)
- [x] Mathematical appendix optional, outside the hash (D-33)
- [x] Trend gaps bridged with dotted segments; regression panels always R1 to R4 with grey circles and reasons for
      missing designs; county scatter drops empty regions; index-performance dumbbells (D-34)
- [x] Map zoom capped at 3×; play buttons (5 s) on year sliders (D-35); Methods M1 note on demographic detail (D-36)
- [x] Report Assets tables as numbers + display rules; tinytable chunks; Typst (D-37)
- [x] Switching state clears the Forecasts and STI Index runs (D-38); browser test in tests/test_app_state.py
- [x] Maps: minimum zoom = the 1:1 fit to the window, maximum 3×, panning within a margin around the state (D-39)
- [x] Index performance ordered R1 to R4 (diagnoses, then prevalence × chlamydia, gonorrhea, syphilis), region-coloured
      bars, hollow/filled dots for unweighted/weighted (D-40)
- [x] County scatter in the app: Regressions tab toggles slopes/intervals and the scatter (prevalence or diagnoses);
      points weighted-demeaned like the regression, so the line is the slope exactly; size = weight (D-41)
- [x] Trend lines solid through reported years, dashed dot-to-dot across suppressed / unpublished years (county
      forecast panels and index trends; app, PDF, both templates); naive forecast dash-dot (D-42)
- [x] County scatter y-axis labelled "<HIV measure> index, difference from the region's mean that year" in the app
      and the PDF (D-43, 2026-11-21; edited from a chat session, tests not yet run on the Mac)

## v1.3.0 (2026-11-21): multiple imputation of suppressed HIV counts (D-44)

- [x] `stif/imputation.py`: NB2 imputation model per region x HIV measure (county, year, three STI indexes; censored
      1-4), data augmentation, Rubin's rules (Barnard-Rubin df without the small-sample factor), mixture intervals
- [x] `sti_index.compute_mi`: every STI Index estimate on each of 50 completed panels, pooled; mode "impute" is the
      default, "exclude" and the bound modes kept; predictive check on 10 panels, scored on published rates
- [x] Figures (imputed points dark-ringed), maps, report text and an imputation-model table; record block
      `imputation`; Methods M2 rewritten, M8 updated, docs/METHODS.md exported
- [x] Reproduction: Python template pools from the bundled `imputations.csv` (exact); R template stops with a message
- [x] Tests: tests/test_imputation.py; codegen MI parity; exclude-mode parity fixtures pinned to `mode="exclude"`

## v1.4.0 (2026-11-23): forecasts by region, Population Dashboard, a-la-carte reports, hang watchdog

- [x] STI Index runs the forecaster first: Ridge, LASSO and elastic net per region and STI, the back-test winner gives
      the 2024 STI values and their 95% bands (D-45; `stif/sti_forecast.py`); winners grid under the header, bands
      on the trends (app and PDF), forecast table under the trends, county bands in the map hover, report section
      "2024 STI forecasts by region"; "Pooled OLS on the prior year (paper v2)" kept as a setting
- [x] A-la-carte STI Index report: section checkboxes, only the ticked sections are computed and drawn; sections are
      outside the hash (D-46); CLI `--sections`, `--sti-forecast`
- [x] "Population & EHE" renamed "Population Dashboard"; new Moran's I panel with "Import STI Index results" (switches
      to the run's state), Moran's I by year within each region or across the state, LISA map within regions, CSV
      (D-47; `stif/moran.py`)
- [x] Hang watchdog: 30 s without progress -> "Error: Check terminal for any error codes" on screen, diagnostic and
      stack in the terminal; event-loop and browser layers; report downloads build in a worker thread (D-48;
      `stif/watchdog.py`)
- [x] County scatter: year-range slider; the line stays the full-sample slope (D-49)
- [x] Tests: tests/test_sti_forecast.py, tests/test_dashboard_and_watchdog.py, an OLS-path codegen parity test;
      paper-parity fixtures pinned to `sti_forecast="ols"`. Methods M5 text and docs/METHODS.md updated; Rosetta rows

## v1.5.0 (2026-11-24): Index OLS (D-50; APP_VERSION left at 1.4.0, because the version is part of every hash)

- [x] STI Index › **Index OLS** sub-tab between Regressions and Levels & map, computed on demand ("Run Index OLS"):
      primary own-index models (HIV_R on G_R, C_R, S_R with the region's intercept), ad hoc cross-region tests per STI
      (intercept switch), supplemental AR(1) and AR(1) × one STI (centred); year slider 2008-2024 (default all)
- [x] Four stacked region panels (observed vs X'β̂, y = x, point diameter ∝ region population, year labels), app
      (plotly) and PDF (matplotlib); tables "est*** (se)" with N, R², adj. R², F (df), p(F), DW, max VIF (max λ under MI)
- [x] Table export from the pane: Markdown, LaTeX (booktabs), PNG, copy Markdown / LaTeX to the clipboard
- [x] Multiple imputation: `compute_mi` keeps each panel's regional HIV index; Rubin's rules + D1 (df capped at n - p)
- [x] Index OLS report (own record and hash, Report Assets, reproduction code) with tick boxes for which ad hoc and
      supplemental models; new a-la-carte section `index_ols` of the STI Index report, off by default so default
      reports keep their hashes (tested); CLI `make_report.py index_ols` and `--ols-*` options
- [x] Methods M9 (docs/METHODS.md exported); both index templates section 4c: Python exact (exclude and MI), R to
      rounding (exclude); tests/test_index_ols.py (15 tests); NumTable kinds `coefse`, `ftest` with R twins

## Where we left off

- 2026-11-20: trend lines follow D-42 everywhere; checked in rendered app figures (Minnesota, exclude and midpoint
  modes), the PDF figures and the R forecast script on a county with gaps.
- 2026-11-20 (later): project folder renamed `STI Forecasting` -> `STI Index App` (app title still "STI
  Forecasting"). No code held the old path; README `cd` line fixed; `.venv` rebuilt offline from `uv.lock` (its
  entry-point scripts hard-coded the old path); caches cleared. `uv run pytest`: 62 of 63 pass.
- Report Assets now render with Typst (no LaTeX) and draw every table with tinytable from a numeric CSV. R was
  tested to print each table exactly as the PDF does, but on the Mac
  `test_r_prints_every_table_exactly_as_the_pdf` now fails on one cell: R prints `123.0` where the PDF has `122.9`
  (STI Index table, row `R4 (4)`, last column). It also fails with the pre-rename venv, so the rename did not cause it.
  [Resolved 2026-11-24, D-51.]
- The tinytable chunks were not rendered in the cloud (its R cannot load current tinytable); the Markdown-fallback
  Typst build was.
- R checks of the reproduction scripts under the Mac's R 4.6 are still pending; D-15 is still open.

- 2026-11-21: multiple imputation is the default (D-44). Built and tested in a VM on the Mac (Linux Python 3.13
  venv outside the project; R is not installed there, so the R parity tests were skipped and the R template's
  imputation path is not written). California base-2010 comparison exclude vs impute in docs/DECISIONS.md D-44.
  Still open from 11-20: the R/PDF rounding cell in `test_r_prints_every_table_exactly_as_the_pdf` (resolved 11-24, D-51).
  Suite in the VM: 70 passed, 4 skipped (3 need R, 1 a headless browser). Report built in the default mode:
  `reports/20261121-194100_sti_index_CA_f8a3c6c67633.pdf` (the 6b3303d839c8 configuration, multiply imputed).
  Fixed on the way: Table 7 column widths; imputed points dark-ringed (the pink edge vanished on R4's pink).
  Memo to Adams (claude.ai doc "Memo to Dr. Adams: suppressed HIV counts now multiply imputed") drafted, not sent.

- 2026-11-23: v1.4.0 built in a VM on the Mac (Linux Python 3.13 venv outside the project, no R, no browser).
  Every test file passes there file by file (R parity and the browser test skipped). With Seth's permission the app
  was then launched headless in a copy of the project inside the VM (its own reports/, nothing logged here) and
  driven over Shiny's websocket protocol by a script: CA and NH runs, winners grid (NH shows the single-county OLS
  fallback), bands in the trends figure, scatter slider and note, section boxes and a one-section PDF, the Forecasts
  run, specification comparison and PDF / code downloads from worker threads, and the Moran's I import from another
  state: 24 + 7 checks pass. The watchdog was tested end to end with the threshold set to 3 s and a simulated stall:
  the message reached the browser after 3.5 s, the terminal printed the stuck line, and the message was withdrawn when
  the job moved again. Not tested: the browser-side banner (JavaScript; no browser in the VM). Check renders of the
  CA v2 report are in reports/_claude_checks/ (not logged; delete freely).
- error-11-23-26.md: the "Mean of empty slice" RuntimeWarning is harmless (np.nanmean over county-years missing in
  every imputation; they stay NaN, as they should). The working tree already silences it and fixes NaN rows in
  `imputation.draw_truncated_nb` (uncommitted edits made before this session, kept). The hang Seth saw was most likely
  the report build blocking the event loop for the length of the build; D-48 moves builds off the loop and reports a
  real stall. Not moved to resolved/ until Seth says so (CLAUDE.md rule 10).

- 2026-11-24: Index OLS (D-50) built in a cloud copy of the branch (Seth's laptop was closing), then copied back
  as uncommitted edits on `combo-ols/regress-on-region-indexes` (base 97cbb79). The cloud copy had no `data/ehe`
  (restricted, left on the Mac), so the full suite ran there with 6 expected failures, all DataMissingError on
  `data/ehe`; those tests were then run in the Mac's VM and pass (the R table-print one needs R, not in the VM).
  New tests pass in the cloud, R included (R 4.3 installed there for the purpose). The app was driven in a headless
  browser in the cloud with the EHE lookups stubbed in a throwaway harness (not in the repo): CA paper regions,
  exclude, pooled OLS, CR2 -> Index OLS tab order, Run Index OLS (32 models), the three views, Markdown and PNG
  downloads, Copy LaTeX into the clipboard, the Index OLS PDF; no page errors. Not checked: the app on the Mac
  itself, Safari's clipboard. Transfer archives in reports/_claude_checks/ (git-ignored; delete freely).

- 2026-11-24 (later): Seth's `uv run pytest` on the Mac: 108 passed, 1 failed, the R/PDF table cell open since
  2026-11-20. Cause found and fixed (D-51: R's decimal reader on Apple Silicon; table numbers now 15 significant
  digits). The fix needs confirming in macOS Terminal (the Mac's VM has no R).

- 2026-11-24 (evening): Seth: results are lost when he "tabs back" after a run. Diagnosis only, no code changed.
  Runs live only in the browser session's memory (ExtendedTask results); nothing in the code clears them on an app
  tab switch. They are lost (a) on a state switch, by design (D-38: switching back does not restore), and (b) whenever
  the page gets a new session: Safari reloading a background tab, or the websocket dropping (sleep). Plain
  `shiny run` cannot resume a dropped session (shiny 1.9 `allow_reconnect` docs), and D-38's test asserts that a new
  session starts clean. Proposed fix: open question 16. Suite in the Mac's VM (Linux venv outside the project,
  libsass skipped), file by file: 104 passed, 6 skipped (R, browser), 0 failed.

**Next action:** on the Mac, `uv run pytest` (expect `test_r_prints_every_table_exactly_as_the_pdf` to pass now), then `uv run shiny run stif-app.py --launch-browser`: California, paper
regions, default settings, Compute index, then STI Index › Index OLS: Run Index OLS with one ad hoc STI and AR(1);
check the figures, a table's Copy Markdown in Safari, and the Index OLS PDF.

## Open questions for Seth

0. parquet_data.zip includes the three restricted `data/ehe` extracts by default (you asked for every parquet). For
   Adams that is fine for local use; for anyone else use `scripts/make_data_zip.py --exclude-restricted`.
1. D-15: should the forecast report keep recording the STI Index regions "for completeness", or only when the index
   tab has been used in the session? (Seth reviewing.)
2. (2026-11-20, state-comparison session; no code changed) `data/reference/default_regions.json` has Mono in R3,
   but the v2.2 report (config 6b3303d839c8, Table 5) has it in R4, so "restore paper regions" gives R3 16 / R4 5,
   not 15 / 6. Update the JSON to the v2.2 assignment?
3. (2026-11-20) The app does not start without `data/ehe`: `forecast_tab.default_basket` calls `data.ehe_fips`,
   which raises DataMissingError. A `make_data_zip.py --exclude-restricted` bundle would therefore not run for anyone
   but Seth. Fall back to the largest county when `data/ehe` is absent?
4. (2026-11-21) Write the R template's imputation path (read `imputations.csv`, loop, Rubin) so R parity covers the
   default mode? Untested here because no R was available.
5. (2026-11-21) Under imputation, report the wild bootstrap per imputation (median p) for comparison, or leave it to
   exclude mode as now? Depends on Adams's answer to open question 2.
6. (2026-11-21) Designs with no positive published count (Vermont R2-R4 diagnoses) are now estimated under
   imputation, with very wide intervals. Report them, or blank designs below a minimum number of positive
   county-years?
7. (2026-11-23, D-45) One winning model per region and STI (up to 12), shown as a region x STI grid. Or one model per
   region, chosen on the RMSE pooled over its three STIs?
8. (2026-11-23, D-45) In CA, R2 and R4 gonorrhea's winner does not beat the naive last value. Keep the choice among
   Ridge, LASSO and elastic net only (as asked), or let the naive forecast win too?
9. (2026-11-23, D-45) Forecasts are on log(1 + rate) and back-transformed with expm1, a median-type forecast; the OLS
   was on the rate scale. Add a smearing (Duan) factor so the 2024 values are mean-type?
10. (2026-11-23, D-49) With years hidden, also draw the slope fitted to the shown years (a different estimator)?
11. (2026-11-23) Move error-11-23-26.md to resolved/ (see Where we left off)?
12. (2026-11-24, D-50) Index OLS uses classical SEs; with Durbin-Watson often away from 2, add Newey-West (HAC) SEs
    as an option, or report them alongside?
13. (2026-11-24, D-50) Also offer a pooled Index OLS (all regions stacked, region fixed effects, common slopes), or
    keep one regression per region as now?
14. (2026-11-24, D-50) Point diameter is strictly proportional to region population, so small regions are dots
    (CA R1 vs R3). Keep, or scale area (sqrt) with a floor?
15. (2026-11-24, D-50) The R template's Index OLS, like the rest of it, has no imputation path (open question 4).
16. (2026-11-24) Run cache (would be D-52, amending D-38): save every finished run (Forecasts, specification
    comparison, STI Index, Index OLS, Moran's I) to a git-ignored `cache/` keyed by its full configuration, app version
    and data fingerprint; reuse it when the same configuration is computed again; restore a state's last run when
    switching back to it; restore the last workspace (state, mode, regions, settings, runs) in a new session, by
    loading only. Plus a "Clear cached runs" button. Which symptom did Seth see (page reloaded / "connection lost"
    banner, or a state switch), and go ahead?
