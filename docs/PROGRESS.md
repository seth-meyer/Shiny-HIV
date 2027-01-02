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

## v1.5.1 (2026-11-25): prevalence lag in the Index OLS diagnoses model (D-52; APP_VERSION still 1.4.0)

- [x] Index OLS switch "Primary, HIV diagnoses: + HIV prevalence index in t−1" (off by default): the primary HIV
      diagnoses model in t also takes the region's prevalence index of t−1 (δ), read from the full series; prevalence,
      ad hoc and supplemental models unchanged; prevalence(t) on diagnoses(t−1) deliberately not offered (stock-flow
      identity; Methods M9)
- [x] Table column "HIV prev.(t−1) δ", title and note; tab note shows the lag model's years; report paragraph and
      equation; record key `primary_diagnoses_prev_lag` only when on (old hashes unchanged, tested); CLI `--ols-prev-lag`
- [x] Both index templates (rule 8): Python exact (exclude on/off, imputation on), R to rounding (exclude on/off)
- [x] Tests: tests/test_index_ols.py +2 tests, reproduction tests extended; Methods M9 and docs/METHODS.md; Rosetta rows

## v1.5.2 (2026-11-25): pooled OLS by region under the county scatter (D-53; APP_VERSION still 1.4.0)

- [x] Regressions › County scatter › **Run Pooled OLS**: per region, HIV measure and STI, the county HIV index on one STI
      index with the region's county-years pooled over the slider's years; the region's intercept α (fixed effect), no
      year effects; WLS when the run is weighted; CR2 by county (Satterthwaite df) for both coefficients; Rubin under
      imputation (`compute_mi` now keeps each panel's county HIV index); slider moves mark the tables stale
- [x] Tables: a slopes summary per HIV measure in the Index OLS column order (G, C, S) and one full table per STI
      (α, β, df, N, counties, R², adjusted R²); notes carry the configuration hash; Markdown / LaTeX / PNG / copy;
      reproduction code from the same pane (record type `sti_index_pooled_ols`, block only when asked)
- [x] `inference.cr2_design` (CR2 for any design); both templates section 4d; Methods M10 (with the exact
      within/between decomposition of the pooled slope); tests/test_pooled_ols.py (10 tests)

## v1.5.3 (2026-11-25): pooled OLS in the report, and its scatter (D-54; APP_VERSION still 1.4.0)

- [x] STI Index report section "Pooled OLS by region" (opt-in, off by default): scatter, slopes summary and per-STI
      tables per HIV measure, over the county-scatter slider's years; record block and hash only when built; Report
      Assets; CLI `--sections ... pooled_ols --pooled-years`
- [x] Report tab's reproduction code carries the PDF's hash when Index OLS or pooled OLS is ticked (gap since D-50)
- [x] County scatter: "Show the pooled OLS scatter plots" toggle; PNG / SVG / PDF exports with captions
- [x] Templates write pooled_ols_points.csv and fig_pooled_ols_<hiv>.png; tests/test_pooled_ols.py now 13 tests

## v1.5.4 (2026-11-25): CR2 is the index run's default; bootstrap bubble (D-55); the number itself on 2026-11-26 (D-56)

- [x] Inference opens on CR2 (Satterthwaite df) in the STI Index tab, `IndexConfig` and `make_report.py index`, from
      one constant, `config.DEFAULT_INFERENCE`; WCB and the placebo choice stay selectable (amends D-11)
- [x] Message bubble under the Inference buttons while WCB or the placebo test is selected: they apply only with
      suppressed HIV county-years excluded or at a bound; under imputation the run uses CR2 + Rubin
- [x] Fixed: `make_report.py index --inference cr2` returned the WCB table labelled "cr2"; `IndexConfig` now maps any
      spelling to WCB, CR2 or placebo and refuses anything else
- [x] tests/test_inference_default.py (9 tests); README, Rosetta
- [x] (2026-11-26, D-56) The version caught up: `config.APP_VERSION`, pyproject.toml and uv.lock say 1.5.4 (were
      1.4.0 and 1.2.5), on screen, in PDFs, Report Assets, code bundles and records; hashes use the frozen stamp
      `config.HASH_VERSION` 1.4.0 (`reports.record_hash`), so every cited hash is unchanged; records gain
      `hash_version`; tests/test_version_and_hash.py (4 tests)

## v1.5.5 (2026-11-27): base-year index maps (D-57)

- [x] STI Index report, `map` section: two figures in the base year, HIV prevalence and diagnoses, then gonorrhea,
      chlamydia and P&S syphilis (was one figure: HIV prevalence 2024, gonorrhea 2023, syphilis base year); the
      imputation note only on the HIV map; section label "Index maps, base year (HIV; STIs)"; hashes unchanged
- [x] `config.APP_VERSION`, pyproject.toml and uv.lock at 1.5.5; tests/test_assets_and_figures.py +1 test

## v1.5.6 (2026-11-27): restore a run from its configuration hash (D-58)

- [x] Sidebar, bottom: "Restore a run from its configuration hash": paste a hash (or a footer line / file name), the app
      finds the newest archived record (JSON, report log, code or assets bundle), sets state and suppression mode and
      fills in every setting of the STI Index or Forecasts run, opens its tab; nothing runs until Compute / Run
- [x] After the next STI Index run: "reproduces configuration X", or the new hash and the fields that differ; notes for
      pre-1.4.0 stamps, changed data files and settings the controls cannot change
- [x] `stif/restore.py`; tests/test_restore.py (23); end-to-end check in a headless copy (websocket client)

## v1.6.0 (2026-11-27): data fingerprinted by content (D-59); two-way fixed effects by default (D-60)

- [x] `data.data_versions()`: SHA-256 of each data file's bytes ("sha256:..."), not its modification time;
      `config.HASH_VERSION` 1.4.0 -> 1.6.0 (every earlier hash still verifies against its archived record; a new run of
      the same settings gets a new hash); restore compares old records by mtime and says when every setting matches
- [x] Every index run also fits the 24 designs with county and year fixed effects (`res["results_twfe"]`), with the
      run's inference (CR2 with Moore-Penrose square roots for the nested county dummies; WCB closed form with the
      two-way residual maker, own random stream; Rubin's rules under imputation); app table under the method note, PDF
      subsection with table and comparison, Summary bullet, Methods M6, record key `regression_twfe`, both reproduction
      scripts (`results_twfe.csv`, `table2_twfe.csv`)
- [x] Checked against clubSandwich (8 California designs, unweighted and weighted, to 4e-11) and the R script (2e-13)

## v1.6.1 (2026-12-12): the app and its manual name no earlier project (D-75; hashes unchanged)

- [x] Interface: *Preset regions* button and tooltip, "Starting assignment: the preset regions.", "Pooled OLS on the
      prior year", "9,999 (default)", Population captions; `make_report.py` help
- [x] Methods M2, M5, M8 reworded (Methods tab, PDF appendix, Report Assets); docs/METHODS.md re-exported
- [x] `config.PRESET_BASE`, `config.PRESET_REGION_CHANGES` (were PAPER_*); kit copy of config.py kept identical
- [x] User manual sources: the California preset run; guard test tests/test_standalone_wording.py

## v1.7.0 (2026-12-13): the same imputations on any computer (D-76; every imputation-mode hash moves)

- [x] `imputation._mvn`: symmetric square root of the coefficient covariance (eigenvector signs no longer matter)
- [x] `imputation.truncated_nb_logweights`: finite for every mu > 0 and alpha in [0, inf]; nothing drawn as 1 by NaN
- [x] log alpha* drawn on a grid from the Cox-Reid adjusted profile likelihood (`log_alpha_density`,
      `draw_on_grid`), flat on [-12, 3], refreshed every 10 iterations; no optimiser or curvature in the draw
- [x] Record: imputation block `sampler` reworded, new hashed key `sampler_version`; Methods M2 (Methods tab, PDF
      appendix, docs/METHODS.md); Rosetta rows; 6 new tests; `scripts/diag_imputation.py` reads the new steps

## v1.7.1 (2026-12-17): manual wording corrected after the methodological audit (D-78; hashes unchanged)

- [x] Chapter 10: bound settings are scenarios, not bounds; a published county's index moves with the setting
      (A03, A09); what the imputation model assumes (A04)
- [x] Chapter 3: denominator hierarchy (A10); funnel benchmark allows for suppression, about 4.4 of 46 (A07)
- [x] Chapters 3, 6, 13: overlapping designs, Markov bound and Holm count (A06); 2008-2023 fit quoted (A05)
- [x] Chapters 5, 8, Methods M3, Forecasts verdict: CV folds, winner rule, exp(RMSE) - 1 wording, nominal 95%,
      scored county-years (A15-A17); composition wording (A13)
- [x] tests/test_audit_semantics.py (7); prompts for A04 (convergence flag) and A20 (inference) in audits/
- [x] Deployed (app and manual, checked live at 1.7.1); website project page updated to 1.7.1. Standing step
      added to docs/DEPLOYMENT.md: every release updates website-source in the same sitting

## v1.7.2 (2026-12-17): the audit's remaining ten findings settled (D-79; hashes unchanged)

- [x] A02, A21: fixed-effects wording ("consistent with ... does not establish") in chapters 6 and 13 and the PDF
- [x] A08, A11, A12, A19: Moran's I, weighted skill, cross-region slopes, base-year example
- [x] A18: imputed county-years by measure; wording; A01: the manual names its data release when checksums match
- [x] A22 and A01 on the website; audit response in audits/

## v1.7.3 (2026-12-17): inference wording, df beside every interval, audit page (D-80; hashes unchanged)

- [x] A20: "wider" and "honest" claims replaced by what the run reports (lambda, df); the false "two-way interval is
      wider" (D-79) corrected; Methods M2 figure (15-40%) and an M6 sentence on what CR2 does not promise
- [x] "Degrees of freedom and imputed share" table beside Table 2 (app, PDF, Report Assets); rule IDX-REG-12 (df < 4,
      names the dominant county)
- [x] `scripts/audit_cr2_coverage.py`: design-based coverage of CR2 on the California designs (93.5-99.9%)
- [x] Manual page 17: audit findings and decisions, with the audit's sources and a contact note

## v1.7.4 (2026-12-17): every imputation model converges; checks and adjustments shown (D-81, D-82)

- [x] Convergence and separation checks on every imputation model; warnings in app and PDF (D-81)
- [x] Separated published zeros left out; Newton fallback with step-halving; year effects need as many positive
      county-years as parameters (D-82); hashed `model_adjustments` key only on runs the fix changed
- [x] Minnesota's default run no longer crashes; verified over all states and 480 random region assignments
- [x] Methods M2, manual chapter 10 and page 17 updated

## v1.7.5 (2026-12-17): the auditor's residual notes R01–R06 (D-83)

- [x] Methods M2: settings are scenarios, not bounds (R01); pooling order and non-linearity (R02); no congeniality
      claim (R03)
- [x] Dependence of the design count stated without an ordering; Markov and Holm kept (R04)
- [x] λ labelled the between-imputation variance share, defined beside the table (R05)
- [x] README reproduction claims match A22 (R06); website line likewise
- [x] Test: pooled indexes are the mean of the completed-panel indexes

## v1.7.6 (2026-12-17): the A04 fix described as tested, not proved (D-84)

- [x] Methods M2 and `imputation.py`: finite supremum, not "without bound"; strict concavity needs full column rank;
      convergence tested, not proved; coarse-grid cap stated; positives rule is a rule of thumb
- [x] Manual chapter 10 ("always converges" replaced) and page 17 (qualifications table; R04 chapters 3, 6, 13)
- [x] Stale docstring: the omitted Barnard–Rubin factor cuts df by 15–40%, as in M2 (D-80)
- [x] Test: convergence wording claims no more than was tested
- [x] Committed, merged (PR 13, 0968115) and deployed on Seth's instruction ("Commit, merge, deploy everywhere");
      app footer, manual (chapter 17 table) and website read back live at 1.7.6

## v1.8.0 (2026-12-18): Index LASSO replaces Index OLS (D-85)

- [x] Index OLS archived in `stif/archive/index_ols/` with its note; out of the tab, reports, command line and scripts
- [x] `stif/index_lasso.py`: Section 1 (lags of each index), Section 2 (HIV on the selected lags), rolling origin
- [x] Index LASSO sub-tab: regions and H, G, C, S to tick, tables, ACF and PACF, exports; Section 2 locked until ready
- [x] Report section `index_lasso` (opt-in), record block, restore, command-line options
- [x] Python and R reproduction scripts (Python exact, R to rounding)
- [x] Methods M9 (retired) and M11, manual, README, Rosetta; `scripts/sim_index_lasso.py`
- [x] Tests: tests/test_index_lasso.py; tests/test_index_ols.py keeps the archive working
- [x] Merged (PR 17, fbeb37c) and released 2026-12-19 on Seth's instruction; app footer, manual page 7 and website read
      back live at 1.8.0; Index LASSO and its PDF run on the live app (New Hampshire)

## v1.9.0 (2026-12-19): suggested regions (D-86)

- [x] Phase 1: Ward merging against basins, k-means and random regions; suppression rules; stability
- [x] Phase 2: simulation of selecting on the outcome (500 data sets per state)
- [x] Phase 3: Regions tab (source, preview, "Use these regions"), warnings in the app, PDF, assets and exports, two-way
      results first for HIV-drawn regions, record block, restore, command line, Python and R scripts, Methods M12
- [x] README, Rosetta, manual sources (pages 5 and 11), D-86; tests/test_region_suggest.py
- [x] Fallback to a minimum of 3 counties when 5 leaves a single region, with its proviso everywhere; help text and manual on
      why STI-drawn regions are less precise (Seth, 2026-12-19)
- [x] R script fix: it stopped before its figures when every regression had an estimate (also in 1.8.0)
- [x] Manual rebuilt from fresh California runs
- [x] Merged (PR 19, 5914695; release PR 20, 8370fb7) and released 2026-12-19 on Seth's instruction; app footer, manual page 5 and
      website read back live at 1.9.0; on the live app, Maryland's suggestion, run, PDF and R script work

## v2.0.0 (2026-12-19): EHE and PS21-2102 material removed (D-87)

- [x] Panels, headline numbers, table columns, buttons, PDF paragraph and zip files removed; kept as text in
      `stif/archive/ehe_features/`
- [x] Forecasts opens on the 10 most populous counties
- [x] Every earlier hash still matches; tests/test_retired_terms.py
- [x] README, manual sources, Methods, DATA_DICTIONARY, DEPLOYMENT, D-87
- [x] Merged (PR 22, 0721659) and released 2026-12-19 on Seth's instruction; app, all 17 manual pages and website read back live
- [x] Archived on Zenodo: 10.5281/zenodo.25435989 (tag `shiny-hiv-2.0.0`), with an abstract of what the app does

## v2.1.0 (2026-12-29): questions in plain English, for local use (D-88 to D-93)

- [x] A local model (Ollama, `qwen3.5`) reads a question; code checks it and gives settings and a command (D-88)
- [x] Questions about the published numbers answered with DuckDB (D-89)
- [x] `queryextract`: the report built in the background, only the figures asked for printed (D-90); maps of several years (D-91)
- [x] README section with the requirements; the feature is not in the live app (D-92)
- [x] No number or configuration hash changes
- [x] Merged (PR 26, d939bdc) and released on GitHub 2026-12-29 on Seth's instruction; archived on Zenodo as
      10.5281/zenodo.25769436 (tag `shiny-hiv-2.1.0`), Seth as the only creator
- [x] Live app, manual and website all at 2.1.0 the same day (D-93); each read back live

## v2.1.1 (2027-01-02): PDF export with the 2024 STI forecasts off

- [x] The STI Index PDF and Report Assets no longer stop with a `TypeError` in the trends figure when "Include forecast 2024
      STI values" is off (`sti_forecast.bands`); new test in tests/test_sti_forecast.py
- [x] No number or configuration hash changes
- [x] Merged (PR 31, 0d7fb52) and released on GitHub 2027-01-02 on Seth's instruction; archived on Zenodo as
      10.5281/zenodo.25905970 (tag `shiny-hiv-2.1.1`), Seth as the only creator
- [x] Live app, manual and website all at 2.1.1 the same day (D-93); each read back live, and the PDF that had failed
      (2024 STI forecasts off) built on the live app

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

- 2026-11-25: D-52 built and tested in a cloud copy of `main` at a5da670 (no `data/ehe`; R 4.3 installed there).
  Full suite there, minus the browser test: same result before and after the change, 7 failures, all needing
  `data/ehe` (6 DataMissingError, plus the data-zip manifest test that expects the restricted files), 2 skips (glmnet,
  the CA base-2010 record). Every Index OLS test passes, R included. App driven headless in the cloud (EHE lookup
  stubbed in a throwaway harness, not in the repo): CA paper regions, exclude, pooled OLS, CR2; Run Index OLS with the
  switch off and on: the diagnoses table gains the δ column, the prevalence table does not, the stale-run warning and
  the report note follow the switch, no page errors; Index OLS PDF with the switch on renders the paragraph, the
  equation and the column. Copied to the Mac after Seth's go-ahead (he was running an index check; the 14 files were
  checked unchanged since a5da670 first). In the Mac's VM (Linux venv and project copy in /tmp, no R): the 7 tests
  that need `data/ehe` give 6 passed, 1 skipped (`test_r_prints_every_table_exactly_as_the_pdf`, needs R), and the
  D-52 tests plus `test_reports_and_hash` pass on the Mac's data. Uncommitted; transfer archive in
  reports/_claude_checks/ (git-ignored; delete freely).

- 2026-11-25 (later): D-53 built and tested in the cloud copy (main at a5da670 + D-52). Cross-checks: the general CR2
  reproduces `cr2_inference` exactly on the year-effects design and equals the CR2 sandwich written out by hand; the
  pooled slope over the main sample equals the robustness "No FE" slope (unweighted and weighted) and the M10
  within/between mix; Python script exact (exclude, imputation), R to rounding (exclude). App driven headless (EHE
  lookup stubbed in the throwaway harness): CA paper regions, exclude, pooled OLS, CR2; Run Pooled OLS, both HIV
  measures, slider 2016-2024 marks the tables stale, rerun, the four downloads (md, tex, png, code zip; the zip's
  hash is the one in the table notes), no page errors. Found on the way and fixed before copying: `\lVert` in M10 is
  not mathtext and stopped the app at start; every inline Methods formula is now parsed in a check. Full cloud suite
  (no `data/ehe`): 122 tests, the same 7 `data/ehe` failures as before, 2 skips. Copied to the Mac on Seth's go-ahead
  (15 files checked unchanged since the D-52 copy, 2 new). In the Mac's VM: the 7 `data/ehe` tests give 6 passed, 1
  skipped (needs R); `test_app_object_builds`, the pooled-OLS checks and the Python exact reproduction (exclude) pass
  on the Mac's data. Uncommitted.

- 2026-11-25 (afternoon): D-54 built and tested in the cloud copy. App driven headless (EHE lookup stubbed in the
  throwaway harness): CA paper regions, exclude, pooled OLS, CR2; slider 2012-2024, Run Pooled OLS, scatter toggle
  (12 panels), PNG / SVG / PDF downloads; Report tab with only the pooled section ticked: the note names the window,
  the PDF builds (12 pages) and the code bundle carries its hash; no page errors. Full cloud suite: 125 tests, the
  same 7 `data/ehe` failures, 2 skips. Copied to the Mac without waiting (Seth: "Don't wait for the go-ahead. Copy
  away when ready"; 16 files checked unchanged since the D-53 copy). In the Mac's VM: the 7 `data/ehe` tests give 6
  passed, 1 skipped (needs R); `test_app_object_builds` and the new figure, report-section and hash tests pass on the
  Mac's data. Uncommitted.

- 2026-11-25 (evening): Seth had committed D-52 to D-54 (a5da670, 81c2cac); tree clean. D-55 built in a copy of
  81c2cac in the Mac's VM (Linux venv /tmp/stif/venv, no R, no browser), then applied to the project as uncommitted
  edits. Suite on the copy, file by file (parquet_data.zip and the reports' JSON records copied in; `--basetemp` in
  /tmp because the VM's home tmp is not writable): 128 passed, 7 skipped (6 need R, 1 the browser), 0 failed. Before
  the fix, 81c2cac reproduced the CLI bug (NH, exclude, `inference="cr2"`: the WCB table); after it, "cr2" and the
  default both give the CR2 table. The bubble was checked in a static render of the tab's sidebar with Shiny's
  Bootstrap CSS (headless Chrome in the cloud): shown under WCB, hidden under CR2. Not checked: the live app (not
  launched). Mock pages in reports/_claude_checks/ (git-ignored; delete freely).

- 2026-11-26 (evening): version number (D-56). Seth had committed D-55 (7d20502); tree clean. Found three numbers
  (pyproject 1.2.5, APP_VERSION 1.4.0, PROGRESS v1.5.4); Seth chose "Show 1.5.4, keep hashes". Edited in the
  project as uncommitted changes. Suite in the Mac's VM on a copy in /tmp/s56 (the earlier session's Linux venv
  /tmp/stif/venv, no R, no browser), file by file with 4 workers: 129 passed, 7 skipped (6 need R, 1 the browser),
  0 failed; 3 of the 9 tests in test_imputation.py did not finish inside the VM's 3-minute call limit (nothing there
  touches records or hashes). `uv lock --check` passes. All 10 archived records verify; 3a9da21e9bdf rehashes to
  itself under 1.5.4. Paper note (not edited): STI_Index_v3.1.qmd's app path reads `~/Desktop/Workshop/Shiny
  Projects/STI Forecasting/stif-app.py (path not verified)`; the app is at `~/Workshop/Shiny Projects/STI Index
  App/stif-app.py`.

- 2026-11-27: D-57 (base-year maps) edited in the project as uncommitted changes, on top of the uncommitted D-56.
  Checked in the Mac's VM on copies in /tmp/s57 (the Linux venv /tmp/stif/venv, no R, no browser):
  tests/test_version_and_hash.py and tests/test_assets_and_figures.py, 20 passed and 1 skipped (needs R) before the
  change, 21 passed and 1 skipped after it (the new test included); after it also tests/test_sti_forecast.py (11)
  and tests/test_reports_and_app.py with tests/test_signs_and_invariants.py (27), all passed. Rendered CA, paper regions, base 2010, exclude,
  OLS path (f11f44f6c23c): the maps are Figures 7 and 8 there; PNGs in reports/_claude_checks/20261127_base_year_maps/
  (git-ignored; delete freely). The app was not launched.

- 2026-11-27 (later): D-58 (restore from hash) edited in the project as uncommitted changes. In the Mac's VM (copy
  /tmp/s57/final, Linux venv /tmp/stif/venv): tests/test_restore.py, test_version_and_hash.py, test_reports_and_app.py,
  test_assets_and_figures.py, test_sti_forecast.py and test_signs_and_invariants.py: 82 passed, 1 skipped (needs R).
  The app was launched headless in a copy with Seth's permission and driven over its websocket by a throwaway client (/tmp/s57/e2e, not in the repo): CA ->
  NH restore of a record with every index setting off its default, every control checked, Compute index, "reproduces
  configuration b843f5125c0c"; the cited 3a9da21e9bdf from CA defaults and again after NH; an old 1.2.5 record (note
  shown); unknown and partial hashes; a forecast record from CA and from the same state with another target; a changed
  window reported as the differing field. Test records were written only in the copy's reports/. Static render of the
  sidebar (CSS only) in reports/_claude_checks/20261127_restore_field/ (git-ignored; delete freely).

- 2026-11-27 (afternoon): D-59 and D-60 edited in the project as uncommitted changes (with D-57 and D-58, also
  uncommitted). In the Mac's VM (copy /tmp/s57/final, Linux venv /tmp/stif/venv, TZ=America/Chicago, no R), file by
  file: test_restore 24, test_version_and_hash 6, test_signs_and_invariants 23, test_reproduction 10,
  test_inference_default 9, test_reports_and_app 11, test_assets_and_figures 18 (1 skipped, R), test_sti_forecast 11,
  test_pooled_ols 13 (1 skipped, R), test_index_ols + test_dashboard_and_watchdog 26 (2 skipped, R), test_codegen
  (Python tests all pass; 2 R tests skipped), test_imputation 9: all pass. In the cloud workspace (R 4.3 + clubSandwich
  installed there): the two-way CR2 equals clubSandwich on 8 CA designs (exported to
  reports/_claude_checks/20261127_twfe_r/), and the generated R script for NH (CR2) reproduces the app's two-way table
  to 2e-13 and its year-effects table unchanged. Check PDF: CA, paper regions, base 2010, exclude, OLS 2024 STIs, CR2
  (4e0ccbf0f536), Summary + Regressions, in the same folder (git-ignored; delete freely). The app was not launched.
- Found on the way (no change made): for population-weighted runs the app's CR2 (both models) equals clubSandwich only
  with `vcovCR(fit, cluster, type = "CR2", target = 1/w, inverse_var = FALSE)`; clubSandwich's default on
  `lm(..., weights = w)` gives other SEs and df. Recorded in D-60, Methods M6 and the R script's comment.

- 2026-11-28: MIT licence (D-61): `LICENSE`, `pyproject.toml` licence fields, README "License". Committed on `main` from
  the Mac's VM as Seth (one commit, these five files only) and pushed to origin. Checks in the VM on a copy in /tmp
  (Linux venv /tmp/stif/venv): `uv lock --check` passes; tests/test_version_and_hash.py passes. Full suite not run (no
  code changed).

- 2026-11-29: public deployment set up (D-62). This folder (`Shiny HIV Econometrics/`) is now the primary
  repository (a clone of `seth-meyer/Shiny-HIV-Econometrics` with `data/` and `reports/` copied in; no `.venv` yet:
  run `uv sync`). Data release `stif/v1.0.0` (11 files, PS21-2102 extracts included on Seth's decision) is in the R2
  bucket `research-data`; every file read remotely equals the local read. `stif/data_access.py` switches local/remote
  with `DATA_MODE`; hashes unchanged (fingerprints from the manifest); `data_release` recorded (not hashed); report
  archive off on a shared server. Tests: 185 pass locally (1 skipped, the live-release check); all 186 pass with
  `DATA_MODE=remote`. Settings: `docs/DEPLOYMENT.md`.

- 2026-11-29 (later): renamed Shiny-HIV (D-63): entry point `shiny-hiv-app.py`, folder `Shiny-HIV/`, data release
  `shiny-hiv/v1.0.0` (the `stif` copy deleted), archive switch `SHINY_HIV_REPORT_ARCHIVE`; package `stif` unchanged.

- 2026-11-29 (later): live on Posit Connect Cloud (D-64): https://01a2296c-ee52-0c0f-8c15-771fedda149a.share.connect.posit.cloud/ (CLI deploy,
  `scripts/deploy_connect_cloud.sh`); linked from the website. Hosted checks passed.

- 2026-11-29 (last): GitHub repository renamed `seth-meyer/Shiny-HIV` (D-65); `origin` and every link updated.

- 2026-11-29 (after that): the report author is blank by default (D-66), in the app, the report functions and
  `make_report.py`; redeployed to Connect Cloud.

- 2026-12-01: "Compute index" seemed to hang on Connect Cloud. It was crawling: the imputation-model stage (13 s on the
  Mac) ran 8+ minutes, most likely from numpy's OpenBLAS threads thrashing in a one-CPU container. Fix (D-67): one
  BLAS thread per process, a `[stif] runtime:` line in the server log, labelled imputation progress. Tests: 187 pass
  (1 skipped). Redeployed; the live CA run (paper regions, defaults) now finishes in 181 s with results drawn.
  Committed and pushed (d04ff09).

- 2026-12-01 (later): Methods page inline math now the display equations' size and on the text baseline (D-68);
  checked in the local app and on Connect Cloud; redeployed, committed and pushed.

- 2026-12-03: user manual, v1 draft (D-69). `scripts/build_manual.py` writes `docs/USER_MANUAL.ipynb` (json module
  only): sections 0-11 of the brief (`~/Desktop/USER_MANUAL_BRIEF-stif.md`), California only, 29 panels each with
  the app's own interactive figure or table, "How to read it", "What this means for California" (numbers computed
  from the cached runs at build time, each tagged with its configuration hash), controls, 59 interpretation rules, 25
  questions, and a technical-note pointer to METHODS. `--refresh` reruns the four California examples (STI Index
  95459c17e394, Index OLS d8f29c5c3de9, pooled OLS 80a5cfc5093b, forecasts 0d997cd4c5ba) into
  `docs/manual_cache/california.pkl`; a plain build takes a few seconds. Notebook and cache are git-ignored.
  Checked: every code cell runs; three saved maps drawn with plotly.js in the browser pane (region map, index map,
  status map with a working year slider); control labels found verbatim in `stif/` and the app; decision IDs exist;
  no orphan rule IDs; causal words appear only in negations. Not checked: opening the notebook in VS Code itself.
  Shiny-TDA's manual not started (Seth: wait for his word). No app code changed, nothing committed.

- 2026-12-03/04: user manual v2, an interpretation guide (D-70). Paper configuration: base year 2010, CR2, 13+
  population for 2010, Mono County in R4 (configuration 3787eaceeb78; the paper's 3a9da21e9bdf differs only because
  the record changed, D-59/D-60). Maps zoom only between the base view and 2x. The builder is now page modules
  (`scripts/manual_pages/pNN_*.py` plus `fig_*.py` helpers): pages 0-16 (front matter, getting started, STI Index
  I-III, forecasts, population, data & suppression, Methods map, reports & reproducibility, a checklist with a worked
  write-up, and the collected rules, questions and glossary). Sonnet subagents drafted pages 1-13; each was then
  reviewed and rewritten (typed numbers replaced by computed ones, page cross-references, overclaims softened, a
  sign-flip rule that read a near-zero two-way slope as a reversal, duplicate question ids). Result: 350 cells, 84
  code cells, 48 interactive figures (10 maps, 25 dropdowns, 8 sliders), 126 rules, 88 questions; every TOC link
  resolves; no duplicate ids; pyflakes clean. Checked: every cell runs in a real kernel (no errors); every figure
  draws with plotly.js 3.8.2 in the browser pane; the 2x/base buttons work and the scroll wheel cannot zoom out.
  Not checked: VS Code itself; keyboard +/- zoom past 2x and a drag released outside the map. Committed on branch
  `user-manual`, not pushed.

- 2026-12-04: the *Paper regions (v2)* button now gives the paper's configuration (D-71, Seth): Mono County in R4
  (`config.PAPER_REGION_CHANGES`, applied over `default_regions.json` by `index_tab.starting_assignment`, so also the
  California starting regions and `pipeline.default_index_config`), and the base years from `config.PAPER_BASE`
  (index base year 2010, AtlasPlus 13+ population for 2010). The R parity fixture keeps the R script's regions.
  Manual pages 0, 4 and 5 updated (no more "click Mono into R4"). Open questions 2 and 33 closed. Shiny-TDA:
  `docs/USER_MANUAL_INSTRUCTIONS.md` written for its manual, with a note in its CLAUDE.md (not started).
- 2026-12-04: D-71 also on `main` (28428d3, the live app's branch; not pushed or redeployed), merged back here.
  Notebook polish: dropdowns sit above figure titles (`common.menu_header`, 14 figures; 7 overlapped), Markdown in
  the click-to-open questions renders (`common.html_inline`), 20 long paragraphs split, a design-explorer bug fixed
  (design 0 was drawn under the selected design), the region-mean label moved off the tall bars. Checked: valid,
  80 links resolve, 84 cells run in a fresh kernel without errors, no menu overlaps a title. The website's Shiny HIV
  page has a draft "Read the user manual" link with a placeholder URL (seth-meyer.github.io, not committed).
  Then: printed output wraps at 100 characters (`common.wrapped_print`, made the notebook's `print` in the setup
  cell, so re-run cells wrap too; VS Code does not wrap text output), and "Check your reading" is now "Check your
  understanding" (Seth).

- 2026-12-04: the manual is live on Posit Connect Cloud as a static web copy (D-72): https://01a2413a-a7b3-ea15-1ba2-c448fbbb2f87.share.connect.posit.cloud/.
  One page per chapter (index + 16). `scripts/manual_web.py` + `scripts/deploy_manual_connect_cloud.sh`. The website links it. D-71 redeployed to the
  live app; `main` and `user-manual` pushed.

- 2026-12-12: Data Reconstruction Kit (D-73) in `Data Reconstruction Kit/` (21 files, 168 KB): copies
  of the build scripts, AtlasPlus instructions for an LLM agent, Census downloads and API-key instructions, the
  workbook-or-release EHE route, `rebuild_all.py` and `verify_rebuild.py`. Both routes tested (all 11 release files
  match; the population files to 1.9e-15). App code untouched; `uv run pytest` not run this session. Still pending
  from 12-04: Seth's page-by-page read of the user manual.

  Seth: commit it as a folder of this repository; committed and pushed on `user-manual`.
  Then (Seth): the kit states plainly that it does not handle 2024 STI data (not available when the app was built;
  `STI_YEARS = (2000, 2023)`), exports STIs for 2000-2023 only, and asks for care and a high-capability model for any
  change for later data releases. The kit is left out of the app's deploy bundle. Merged into `main`.

- 2026-12-12 (later, for the course submission): README "Run it" is now a rebuild from scratch: clone, `uv sync`, fetch
  release v1.0.0 from the real R2 origin (the `<public data origin>` placeholder is gone in both places), the
  remote-mode alternative, tests skip without `data/`, a pointer to the kit; test count 45 -> about 190. Checked on
  fresh clones in a scratch folder: `uv lock --check`, `uv sync`, `requirements.txt` equal to `uv export`, fetch +
  verify (11 files, 0 failures); on `main` at 529eade in remote mode 182 passed, 6 skipped (archived `reports/`
  records; DATA_TEST_BASE_URL), 0 failed; on `user-manual` with the README commit (local mode, fetched data)
  182 passed, 6 skipped (the same), 0 failed, before merging. Fast-forwarded into `main` and pushed (Seth's request). Live app not redeployed (README only).
  Then README for graders: the user manual link at the top; "Run it" for macOS, Linux and Windows (uv installers,
  PowerShell commands, remote mode in both shells, `verify`); the stale "restricted `data/ehe`" line now says public
  (D-62); Requirements say what needs R or a headless browser (tests only) and list the dev group as it is. Still
  worded "restricted" in code, not changed: `make_data_zip.py --exclude-restricted` and its messages, `codegen.RESTRICTED`.

- 2026-12-12 (later): README rewritten as a showcase of Shiny-HIV as a project in its own right (D-74, Seth): what
  it answers, a tour of each tab with 15 screenshots in `docs/images/` (taken with Playwright from the app on release
  v1.0.0, California and Georgia; the Desktop screenshots could not be reached from the cloud), a gallery of six
  maps, the formulas, data sources, then the run / test / report / layout sections. No reference to earlier projects
  remains in the README; the maintainer rebuild block moved to docs/SOURCES.md; `docs/images/` left out of the deploy
  bundle; `shiny-hiv-app.py` docstring lists the tabs. App code untouched. `uv run pytest` at session start: 177
  passed, 11 skipped (no R; remote-mode and archived-report records). Committed and pushed on
  `claude/brave-carson-hvgujm`; `main` not changed (GitHub shows `main`, so the showcase appears there only once it
  is merged). Still pending: Seth's read of the Data Reconstruction Kit (the previous Next action) and of the manual.

  Then: Seth merged it (PR 1) and filled in the repository's About box himself (description, live-app link, topics;
  settings writes are refused from the cloud session).

- 2026-12-12/13: the app and its manual no longer name earlier projects (D-75, v1.6.1; open question 35 closed).
  Inventory first (Seth: "Find every area in the app that references older work and report back"): 8 interface
  strings, 4 Methods passages (also in every PDF appendix), the CLI help, about 100 manual mentions; the reports'
  own text and the reproduction code were already clean. Then the renames: *Preset regions* (was "Paper regions
  (v2)"), "Pooled OLS on the prior year", "9,999 (default)", Population captions, Methods M2/M5/M8, `PRESET_BASE` /
  `PRESET_REGION_CHANGES`; the manual's worked example is "the California preset run". Guard test
  tests/test_standalone_wording.py (fails on the old code, passes now). Checked: `uv run pytest` 238 passed, 11
  skipped (no R; archived records not in this container), 0 failed; every tab rendered in a headless browser (CA, GA)
  shows no earlier-project name and the new labels; *Preset regions* sets base year 2010 and the 13+ population;
  footer `Shiny-HIV 1.6.1`; a full CA STI Index report (pooled-OLS setting) and a full GA forecast report, with their
  Python/R code and Report Assets, are clean and keep their configuration hashes (08565a0c34f4, fbcd29258bf7); the
  manual's runs keep theirs (3787eaceeb78, 2f6d9dbf51f7, 644b91f07d90, 1482a1fa8a0e); the manual rebuilt from fresh
  runs (350 cells, nbformat-valid), its 17 web pages render with nbconvert and all 174 cross-page links resolve.
  Page 4's web file name changed with its title (`04-the-worked-example-the-california-preset-run.html`).
  Not deployed: the live app and the manual's web copy still run 1.6.0 until Seth redeploys from the Mac
  (`scripts/deploy_connect_cloud.sh`, `scripts/deploy_manual_connect_cloud.sh`; rsconnect's saved login is there).

- 2026-12-13: the manual rebuilt on Seth's Mac (`--refresh`) gave California slopes differing from the cloud's in
  the 3rd-4th decimal (within Monte Carlo error; R3 prevalence, with nothing imputed, identical). Seth: "I want to fix
  this before deploying the manual. I don't want to redeploy." His local session ran `scripts/diag_imputation.py`
  (commit bb46ec2) on the Mac; the cloud ran it on Linux. Inputs identical; three causes found (D-76): eigenvector
  signs in the coefficient draw (all frames), NaN weights drawn as 1 (Mac only, R1 diagnoses; open question 31), and
  the normal-approximation dispersion step at a boundary estimate (R1 diagnoses, both machines). Fixed in D-76,
  v1.7.0, on `claude/d-76-imputation-draws`. Cloud check: all draws hash f9e41d78, unchanged with flipped eigenvector
  signs, 1 BLAS thread, or 1e-12 relative noise in every least-squares solution and eigenvalue; R1 diagnoses alpha*
  6e-6 to 0.056 (was up to 110 here, 4e9 on the Mac), mu at most 11.9, no non-finite row. The CA imputation takes
  31 s (was 19). `uv run pytest`: 244 passed, 11 skipped (no R; archived records not here), 0 failed. Manual
  rebuilt from fresh runs in the cloud (350 cells): California run 1b5fb1097a49 (was 3787eaceeb78), Index OLS
  8e88dba5717e, pooled OLS 4d52e36ee18e, forecast 1482a1fa8a0e (unchanged: no imputation); slopes moved within
  a fraction of their SE, R3 prevalence (nothing imputed) identical. Nothing deployed; the manual's web copy and
  the live app still run 1.6.0.

  Then Seth's local session ran the check on the Mac at b6c39cc: everything that should match matched (70 of 70
  checkpoint hashes, 7 of 7 frame hashes, all draws f9e41d78, no non-finite row, no RuntimeWarning; the manual's
  four configuration hashes and all 24 slopes identical). Its `--refresh` left the Mac's manual cache and notebook
  built from b6c39cc, ready to deploy. No error log for this issue existed (only open question 31), so rule 10 moved
  nothing.

- 2026-12-13 (later): Seth merged D-76 (PR 3) and asked for the deploy commands, then for the build provenance
  guard (D-77, on `claude/brave-carson-hvgujm`, restarted from `main`): `build_manual.py --refresh` stores what the
  runs were computed from (a docstring-free fingerprint of each `stif/` module, uv.lock, the data files, the
  example's settings) and every build refuses a cache that does not match the checkout, naming the change; the
  manual deploy script now rebuilds the notebook first, through the check. Checked in the cloud: a fresh `--refresh`
  then a build goes through; a docstring and comment edit goes through; a one-number change in
  `stif/imputation.py` plus a uv.lock edit is refused with both named. 4 new tests.

- 2026-12-17: the 2026-12-14 methodological audit (A01-A22) reviewed with Seth. Phase A review in audits/; twelve
  items decided and implemented as wording only (D-78, release 1.7.1): A03-A07, A09, A10, A13, A15-A17, with A04's
  convergence flag and A20's inference questions sent to separate sessions by prompt. Manual rebuilt with
  `--refresh`: configuration hashes, results, draws and back-test forecasts unchanged. Committed, pushed and deployed
  (app and manual) at Seth's request; the website landing page still says 1.6.0 (website-source, not this repo).

- 2026-12-17 (later): the ten remaining items decided and implemented (D-79, release 1.7.2); the audit response
  covers all 22 (audits/). Committed, pushed, merged and deployed (app, manual, website) at Seth's request.

- 2026-12-17 (later): A20 settled and manual page 17 (audit findings and decisions) added (D-80, release 1.7.3, PR 7);
  live on app, manual and website.

- 2026-12-17 (evening): A04 settled (D-81, D-82, release 1.7.4). Minnesota's default run crashed and 14 of 320 default
  imputation models had fits that never converged. Two mechanisms: separation (a year in which every fitted county of
  the region is a published zero) and Fisher-scoring cycles at large dispersion. Fix: separated zeros left out, Newton
  fallback, year effects only with enough positive county-years; every model checked and adjustments reported.
  Verified on every state's default regions and the 59 random assignments that produced separation. California's
  numbers and hashes unchanged.

- 2026-12-17 (session end): 1.7.4 (PR 8) checked live on the app (footer "Shiny-HIV 1.7.4"), the manual (chapter 10
  and page 17) and the website. PR 9 (this deferral) merged. All 22 audit findings are settled;
  the audit's files stay in audits/. Scratch harnesses for the A04 sweep were in the session scratchpad and are not
  kept; the counts are in D-82 and the A04 mechanism note.
- 2026-12-17 (later): the auditor's residual notes R01–R06 on the summary all held; fixed as wording in 1.7.5
  (D-83, Seth: "Fix and release"). No number or hash changes.
- 2026-12-17 (later still): technical report on the audit's governance drafted for Zenodo
  (audits/technical-report/; software concept DOI 10.5281/zenodo.25362709, 1.7.5 archived as 10.5281/zenodo.25362710).
  Preparing it found the follow-up audit's section 4.4 qualifications still unapplied; fixed as 1.7.6 (D-84, Seth:
  "Fix the five items as release 1.7.6"). Merged as PR 13 (0968115) and live on the app, the manual and the website.
- Deferred (Seth, 2026-12-17: not needed now; each is a separate piece of work, none depends on another): the
  audit's suggested enhancements: the simulated funnel (A07), a calibrated rejection-count test (A06), a
  county-membership field (A13; would change records, so a hash decision), a smearing correction (A16; would change
  forecasts, so a hash decision), and the R imputation path (A22; needs R for the parity tests).
- 2026-12-17 (session end): Shiny-HIV 1.7.6 is archived on Zenodo as 10.5281/zenodo.25363687 (tag `shiny-hiv-1.7.6`,
  663c66a; all versions 10.5281/zenodo.25362709). The technical report is published as 10.5281/zenodo.25364021 (all
  versions 10.5281/zenodo.25364020). The manual (front page, pages 12 and 17) and the website give the all-versions
  DOIs of both; live and read back (PR 15). Eight of the nine
  files in the report's deposit folder are on Zenodo with matching checksums. `Shiny-HIV-1.7.6-source.zip` failed to
  attach, so the record's description links to the software's own archive (10.5281/zenodo.25363687) instead; that
  archive is 663c66a, which differs from the report's commit 0968115 only in this file. The report's text and
  SHA256SUMS.txt still say the zip is deposited: correct them if the report ever gets a new version.

- 2026-12-18: Index LASSO built on the branch `LASSO-lag-switch` (D-85) and merged to `main` on 2026-12-19 (Seth: "Merge and
  commit and push"). Released the same day: the app, the manual and the website are
  live at 1.8.0. It is not archived on Zenodo, where the latest version is 1.7.6. Work log: `Changelog/2026-12-18-index-lasso-worklog.md`. In California LASSO rarely beats the
  last value observed, and the STI lags do not improve the HIV forecast.

- 2026-12-19 (later): suggested regions built on the branch `region-selector-sti` (D-86) and merged to `main` on Seth's
  instruction, then released as 1.9.0 the same day: app, manual and website are live. Archiving 1.9.0 on
  Zenodo, where the latest version is 1.7.6, is undecided (a GitHub release; its DOI is permanent).

- 2026-12-19 (later still): 2.0.0 (D-87) released and archived on Zenodo as 10.5281/zenodo.25435989. 1.8.0 and 1.9.0 were not
  archived separately. `CLAUDE.md` rule 3 still describes `data/ehe/`, which the app no longer reads; the file is Seth's to edit.
  Zenodo listed "Claude" as a second creator of 2.0.0, taken from GitHub's contributors; `.zenodo.json` now names Seth alone for
  future versions. The 2.0.0 record itself can be corrected only from Seth's Zenodo account (no new DOI).

- 2026-12-20: README states how AI was used and what the audit does not cover (new section *AI assistance and audit*, with a
  pointer at the top) and gives the current test count. Wording only: no code, number or hash changes.

- 2026-12-23: the manual (page 12) now states what the Python and R scripts reproduce, including that the R scripts have no
  imputation path yet; until now only the website said so (audit finding A22, page 17 updated). The website project page was
  rewritten in plain language with a "What it finds, and its limits" section. Wording only: no code, number or hash changes.

- 2026-12-23 (later): the Data & suppression tab and the sidebar help now name multiple imputation as the default and say
  where it applies (STI Index; Forecasts then uses published values). README screenshot retaken. Text only: version stays
  2.0.0, no number or hash changes. Manual runs refreshed; app and manual redeployed.

- 2026-12-28: planner built (D-88): `uv run python scripts/plan_analysis.py "question"` gives checked settings and the command
  to run them, using a local Ollama model (`qwen3.5`). 29 of 30 unseen questions right, none wrong and ready to run. New files:
  `stif/planner.py`, `scripts/plan_analysis.py`, `scripts/eval_planner.py`, `tests/test_planner.py`,
  `tests/fixtures/planner_questions.json`.

- 2026-12-29: the planner answers questions about the published numbers with DuckDB (D-89): Seth's first own question, the
  highest HIV diagnosis rates in Wisconsin in 2018, had been declined. New: `stif/query.py`, `tests/test_query.py`; changed:
  `stif/planner.py`, the two planner scripts, the question file. `--sql` prints the statements, `--all` every row. Unseen
  questions: 26 of 30, 28 of 30 after fixes, 20 of 20 after more. Full suite: 492 passed, 1 skipped.
- 2026-12-29: `queryextract` (D-90): after a question that asks for a figure or a map, `queryshiny` asks y/n/c, builds the report
  and prints only what was asked, read from the report's own tables. "Suppressed" alone means HIV diagnoses. New:
  `stif/extract.py`, `scripts/extract_report.py`, `tests/test_extract.py`; `~/.zshrc` has the function. Full suite: 523 passed, 1 skipped.
- 2026-12-29: maps of several years in one image (D-91): one report per year at the same time, or one run when the question names a
  base year. Only the combined PNG is kept. Both ways run live on Seth's Minnesota question, 2014 to 2017. Full suite: 538 passed, 1 skipped.
- 2026-12-29: released as 2.1.0 on GitHub at Seth's instruction (D-92), then on the live app, the manual (new part of
  page 2) and the website the same day: every release now goes everywhere at once (D-93).

- 2027-01-02: fixed the STI Index PDF and Report Assets stopping with a `TypeError` in the trends figure when "Include
  forecast 2024 STI values" is off: `sti_forecast.bands` now returns numeric columns when it is empty. No number or hash
  changes; released as 2.1.1 at Seth's instruction after Seth checked the export. New test in `tests/test_sti_forecast.py`. Full suite: 539
  passed, 1 skipped.

**Next action:** Seth asks the planner about ten more questions in Seth's own words, data questions included; any it gets wrong
go into the practice set. (Still open from before: Seth names the last step of the 2.0.0 series.)

## Open questions for Seth

0. Which domain should serve the data release in production (r2.dev is development-only)? It needs a domain on
   Cloudflare, shared with Shiny-TDA. And should the data release carry a licence (Shiny-TDA's is CC BY 4.0)?
1. D-15: should the forecast report keep recording the STI Index regions "for completeness", or only when the index
   tab has been used in the session? (Seth reviewing.)
2. ~~Mono County R3 or R4 in "restore paper regions"?~~ Closed 2026-12-04 (D-71): R4, applied in code over the
   JSON, which stays as the R script had it (the data release is unchanged).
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
11. (2026-11-23) Move error-11-23-26.md to resolved/ (see Where we left off)? [Done: it is in resolved/ as of 2026-11-25.]
12. (2026-11-24, D-50) Index OLS uses classical SEs; with Durbin-Watson often away from 2, add Newey-West (HAC) SEs
    as an option, or report them alongside?
13. (2026-11-24, D-50) Also offer a pooled Index OLS (all regions stacked, region fixed effects, common slopes), or
    keep one regression per region as now?
14. (2026-11-24, D-50) Point diameter is strictly proportional to region population, so small regions are dots
    (CA R1 vs R3). Keep, or scale area (sqrt) with a floor?
15. (2026-11-24, D-50) The R template's Index OLS, like the rest of it, has no imputation path (open question 4).
16. (2026-11-24) Run cache (would be D-62, amending D-38; D-52 to D-61 were taken since): save every finished run (Forecasts, specification
    comparison, STI Index, Index OLS, Moran's I) to a git-ignored `cache/` keyed by its full configuration, app version
    and data fingerprint; reuse it when the same configuration is computed again; restore a state's last run when
    switching back to it; restore the last workspace (state, mode, regions, settings, runs) in a new session, by
    loading only. Plus a "Clear cached runs" button. Which symptom did Seth see (page reloaded / "connection lost"
    banner, or a state switch), and go ahead?
17. (2026-11-25, D-52) The prevalence lag enters only the primary diagnoses model. Also add it to the supplemental
    (AR(1)) diagnoses equations, where it would sit beside the diagnoses lag?
18. (2026-11-25, D-52) California's prevalence has the 2015→16 residence-definition break, which enters the lag model
    as the 2017 regressor. With the recommended 2016-2024 prevalence sample the lag model is 2017-2024: 8 years and 3
    residual df. Use 2017-2024 for the lag model, or report 2009-2024 with the break stated?
19. (2026-11-25, D-53) The pooled slope has no year effects, so it is not the scatter's line (M10 gives the exact mix).
    Add a "year fixed effects" switch to the pooled tables, so both can be reported from one pane?
20. (2026-11-25, D-53) For an exact comparison with Index OLS's multi-STI coefficients, also offer the pooled county-year
    regression on all three STI indexes at once? On one sample, single minus multi is the omitted-variable term exactly.
21. (2026-11-27, D-58) The restore fills in the controls but leaves the run to you. Should a restore also start the run
    (one click less, but a CA imputation run starts on paste), or offer a "Fill in and compute" button beside it?
22. (2026-11-27, D-58) Forecast runs get no hash check in the sidebar (their hash depends on the comparison county and
    data-through year chosen after the run). Add one, computed when the forecast run finishes?
23. [Done 2026-11-27, D-59: content fingerprints, stamp 1.6.0.] (2026-11-27, found while testing D-58) `data.data_versions()` stamped each data file with its mtime in the
    computer's local time zone, and the stamps are hashed. Under another time zone the same files give other stamps,
    so every new hash differs from the archived ones (the VM needed TZ=America/Chicago to reproduce the Mac's hashes).
    If the Mac's time zone changes (travel), a restore will report "Data files changed". Stamp in UTC or by content
    (SHA-256 of the bytes)? Either retires every hash once (a HASH_VERSION bump, D-56), so decide before more are cited.
24. (2026-11-27, D-60) The two-way model is reported beside the year-effects model, which stays primary (Table 2,
    the coefficient figure, the summary counts). Should TWFE become the primary specification, or stay a second
    table? A question for Adams with open question 1.
25. (2026-11-27, D-59) STI_Index_v3.1 cites 3a9da21e9bdf. It still identifies its archived report, but a new build of
    that configuration now has a new hash (content fingerprints, two-way record line). Cite the new hash when the
    paper's numbers are regenerated, or keep citing the archived report?
26. (2026-11-28, D-61) Licence scope. (a) If any part of HW5's `cs715-db-shiny.py` (the forecaster's origin) came from
    course starter code, that part is not yours to release under MIT; was it all yours? (b) docs/SOURCES.md calls
    `www/topojson/usa_110m.json` "us-atlas 110m", but its layers (coastlines, countries, lakes, land, ocean, rivers,
    subunits) are those of Plotly's sane-topojson (MIT; built from public-domain Natural Earth data), not us-atlas
    (ISC). Correct the SOURCES row and credit it in the README?
27. (2026-12-03, D-69) The manual's rules use four thresholds the code does not have: imputation share mi_lambda > 0.5,
    Durbin-Watson |DW - 2| > 1, interval coverage < 0.90, VIF > 10 (k = 5 is yours). Keep, change, or move into
    `stif/config.py`?
28. (2026-12-03, D-69) Rules marked **needs new field**: IDX-RGN-04 (regions differ from `default_regions.json`),
    IDX-TRD-03 (which counties enter or leave a region's index, not just how many), IDX-REG-07 (the exclude-mode slope
    kept beside the imputed one), IDX-REG-08 (the other weighting's slope). Add any of these to the run?
29. (2026-12-03) Docs that disagree with the code (code wins; none fixed): (a) the Data & suppression header says the
    toggle chooses exclude or a bound "in every tab" and omits the imputation default (D-44); (b) `config.POP_SOURCES`
    labels atlas_total "(2000-2023)", but the data run to 2024 (2024 carried from 2023); (c) README says about 45
    tests and a minute or two; there are 188 (about 5 minutes); (d) DATA_DICTIONARY's heading "ehe/ (restricted-derived:
    local use only)" and the .gitignore comment "never commit or deploy" predate D-62; (e) `config.py` comments cite
    METHODS "section F / section I", which are now M3 / M5; (f) `index_tab.region_info` warns only for one-county
    regions, but two-county regions also get no interval (D-31). Fix which?
30. [Done 2026-12-03: Seth approved both; `requirements.txt` unchanged.] `ipykernel` and `nbformat` are dev
    dependencies. Through a real kernel all 44 cells run without error and draw their 22 figures (about 5 s);
    `build_manual.py` now validates every notebook it writes with nbformat.
31. ~~(2026-12-03) The California imputation run prints numpy RuntimeWarnings (`stif/imputation.py:114` divide by zero
    in log1p, `:116` invalid value in subtract). Results look unaffected; look into it?~~ Closed 2026-12-13 by D-76:
    they were NaN weights (122 Mac rows drawn as 1), caused by the dispersion step at a boundary estimate.
32. (2026-12-04, D-70) The manual's interpretation rules use six thresholds that are mine, marked "threshold proposed
    here" in the rule tables: IDX-REG-05 (imputation share of a slope's variance > 0.5), IDX-OLS-02 (|DW - 2| > 1),
    IDX-PERF-03 (0 < skill < 0.10 is "slight"), IDX-PERF-05 (fewer than 50 county-years), FC-FCST-03 (fewer than 10
    cases a year), FC-CMP-03 (county interval coverage < 0.90). Keep, change, or drop any?
33. ~~Manual R4 against the app's R3 for Mono County.~~ Closed 2026-12-04 by D-71.
34. ~~(2026-12-12, D-73) The Data Reconstruction Kit: commit it as a folder of this repository (its `.gitignore` and the
    root one keep `inputs/`, `data/` and `secrets.toml` out), or publish it as its own small repository (it is
    self-contained; it would then need its own copy of LICENSE)? Its fallback URL for the EHE extracts is the r2.dev
    address, so open question 0 (production domain) applies to it too.~~ Closed 2026-12-12: a folder of
    this repository (Seth). Open question 0 still applies to its fallback URL.
35. ~~(2026-12-12, D-74) The README no longer names earlier projects, but the app still does in places a user sees:
    the "Paper regions (v2)" button and its tooltip, "Starting assignment: Paper STI Index v2 regions." and "The
    paper's pooled OLS ..." (stif/tabs/index_tab.py), the setting "Pooled OLS on the prior year (paper v2)"
    (`config.STI_FORECAST_METHODS`), "9,999 (paper)" in the bootstrap choices, "as in the EHE dashboard" (Population
    tab), and in Methods "as in TDA-EHE", "as in HW5 and the STI Index paper", "Paper v2 alternative" (stif/methods.py,
    hence every PDF appendix and docs/METHODS.md). Rename them to describe what they are (e.g. "Preset regions (CA)",
    "Pooled OLS on the prior year")? Not checked yet: whether the configuration hash, the reproduction templates or
    the tests quote any of these strings; the methods text is in every report's appendix.~~ Closed 2026-12-12 by D-75
    (Seth: rename them and update the manual); none of them was in a hash, a template or a test.
36. (2026-12-18, D-85) Index LASSO: Seth plans to develop Section 2 in Spring 2027 (time series course). Candidates: first
    differences or a unit-root check before Section 2 (the indexes trend, which favours the last value and inflates the
    F-test), a p-value that allows for the selection step, and an adjustment for the eight F-tests.
37. (2026-12-18, D-85) The R script still has no imputation path (open question 4), so it covers Index LASSO in exclude mode
    only.
38. [Closed 2026-12-19, D-86: the app falls back to 3 counties.] (2026-12-19, D-86) At the default minimum of 5 counties, AZ, MA, MD, NH and WY get no chlamydia suggestion, because joining
    neighbours greedily ends in one region. Accept (the app suggests a smaller minimum), or add a search that can undo a join?
39. [Closed 2026-12-19, D-86: STI rates stay the default; the cost is explained.] (2026-12-19, D-86) STI-drawn regions are unbiased but their standard errors were 1.6 to 1.8 times those of geographic
    regions. Keep "Suggested from STI rates" as the selected source?
40. (2026-12-28, D-88) `scripts/make_report.py` treats suppressed counts as `exclude` unless told otherwise; the app's default is
    `impute` (D-44). The same state gives different numbers from the two. Change the script's default to `impute` for index
    reports, or keep it (old commands keep their results) and say so in its help?
