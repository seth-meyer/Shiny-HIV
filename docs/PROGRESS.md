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
- The tinytable chunks were not rendered in the cloud (its R cannot load current tinytable); the Markdown-fallback
  Typst build was.
- R checks of the reproduction scripts under the Mac's R 4.6 are still pending; D-15 is still open.

- 2026-11-21: multiple imputation is the default (D-44). Built and tested in a VM on the Mac (Linux Python 3.13
  venv outside the project; R is not installed there, so the R parity tests were skipped and the R template's
  imputation path is not written). California base-2010 comparison exclude vs impute in docs/DECISIONS.md D-44.
  Still open from 11-20: the R/PDF rounding cell in `test_r_prints_every_table_exactly_as_the_pdf`.
  Suite in the VM: 70 passed, 4 skipped (3 need R, 1 a headless browser). Report built in the default mode:
  `reports/20261121-194100_sti_index_CA_f8a3c6c67633.pdf` (the 6b3303d839c8 configuration, multiply imputed).
  Fixed on the way: Table 7 column widths; imputed points dark-ringed (the pink edge vanished on R4's pink).
  Memo to Adams (claude.ai doc "Memo to Dr. Adams: suppressed HIV counts now multiply imputed") drafted, not sent.

**Next action:** on the Mac, `uv run pytest` (R parity in exclude mode), then read report f8a3c6c67633's R1
section and the memo, and send the memo to Adams.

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
