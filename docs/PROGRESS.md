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

**Next action:** fix the R/PDF rounding mismatch in `test_r_prints_every_table_exactly_as_the_pdf` (122.9 vs 123.0,
probably a half-way value such as 122.95 that R and Python round differently), so the suite is green. Then, on the
Mac, `install.packages(c("knitr", "rmarkdown", "tinytable"))`, unzip a Minnesota Report Assets zip and run
`quarto render report.qmd`.

## Open questions for Seth

0. parquet_data.zip includes the three restricted `data/ehe` extracts by default (you asked for every parquet). For
   Adams that is fine for local use; for anyone else use `scripts/make_data_zip.py --exclude-restricted`.
1. D-15: should the forecast report keep recording the STI Index regions "for completeness", or only when the index
   tab has been used in the session? (Seth reviewing.)
