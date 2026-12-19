# Work log: Index LASSO (branch `LASSO-lag-switch`, started 2026-12-18)

The state of the work, for picking it up after an interruption: read this file and `git log`, not a conversation.
Instructions: the prompt, the correction (it wins where they differ) and the reporting note, all in this folder.

Reporting note (Seth, 2026-12-18): "If work is interrupted, reconstruct the current state from the work log and Git
history before resuming. Do not assume the conversational context is authoritative. Final report: Return a concise
implementation summary listing changes, commits, test outcomes, methodological decisions, known limitations, and any
outstanding acceptance criteria."

Never from this branch: a deploy to Posit Connect Cloud, or a merge to `main`.

## Acceptance criteria

- [x] A0 Prompt saved in `Changelog/`
- [x] A1 Index OLS archived (not deleted), gone from the tab and from report generation, the note in the documentation
- [x] A2 Section 1: choice of regions and of H, G, C, S; lags t-1 to t-3; LASSO against the last value observed
- [x] A3 One uniform R1-R4 table per series, dashes for regions not run, the "selected by LASSO" sentence beneath
- [x] A4 ACF and PACF plots for each series
- [x] A5 Section 2 locked until HIV and one STI have a lag check; LASSO against last value and regression benchmark
- [x] A6 Rolling-origin evaluation, each test year forecast from earlier years only, in both sections
- [x] A7 Report option "Index LASSO", with the "was not run" sentence
- [x] A8 Python and R reproduction code (rule 8), tested against the app
- [x] A9 Methods (M9 retired, M11 new), user manual, README, Rosetta, DECISIONS, PROGRESS
- [x] A10 Full test suite passes; app checked in a browser

## Log

- Baseline before any change: full suite passes (282 passed, 1 skipped).
- `stif/index_lasso.py` drafted; `stif/ols_tools.py` holds what Index OLS shared with Pooled OLS.
- Index OLS moved to `stif/archive/index_ols/`; pooled OLS and the table exports use `stif/ols_tools.py`.
- Section 2's forecasts first reused the lags chosen on the full series; that let later years in. Now the lags are selected
  again at every origin.
- Tab, report section, record, restore, command line, Python and R scripts, Methods M9 and M11, README, D-85: done.
  `tests/test_index_lasso.py`, `test_restore.py`, `test_codegen.py` pass, with the R script run.
- Commit a7c265e: the code, reproduction scripts, Methods, README and D-85.
- Browser check (headless, New Hampshire, 50 imputations): region and series boxes, both sections, the Section 2 lock,
  exports, the report note, and a change of state all behave; no page errors.
- Manual: page 7 rewritten for Index LASSO with the Index OLS note; rebuilt locally from fresh California runs
  (STI Index 1b5fb1097a49, unchanged; with Index LASSO 7e4a531efac7). The notebook is git-ignored and was not published.
- Full suite: 300 passed, 1 skipped.
- 2026-12-19: merged to `main` on Seth's instruction. Released the same day: app, manual and website live at 1.8.0.
