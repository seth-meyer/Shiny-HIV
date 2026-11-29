# CLAUDE.md: Shiny-HIV (repository Shiny-HIV-Econometrics; Python package `stif`)

Shiny for Python app combining the HW5 forecaster, the Paper STI Index (generalised) and the ehe-dashboard population
features. Seth Meyer, UWM health-economics PhD candidate. README.md is the user guide; docs/DECISIONS.md is binding.

## Working with Seth
- R is home; Python is newer. Every Python docstring carries a `# R:` equivalent; keep docs/R_PYTHON_ROSETTA.md current.
- Graduate-level math with full derivations (stif/methods.py is the single source; export with scripts/export_methods.py).
- Direct feedback. Known error pattern: sign flips and formulas carried into settings where they do not apply; treat
  each sign convention and reused formula as wrong until a cheap test passes (tests/test_signs_and_invariants.py).
- Short status summaries; one recommendation; exactly one "Next action" in docs/PROGRESS.md per session.

## Ground rules
1. Source folders (HW5, Paper STI Index, ehe-dashboard-shiny, TDA-EHE/Shiny-TDA) are read-only. Shiny-TDA is a style guide only:
   never import from it or integrate it.
2. Never fabricate data, crosswalks or results. Cannot find it: stop and ask.
3. `data/ehe/` holds PS21-2102 workbook extracts: public data assembled by Seth (D-62, 2026-11-29, replacing D-19).
   Every data file may be published, but only through the data release (`scripts/data_release.py` -> Cloudflare R2);
   never commit data to git.
   `secrets.toml` holds the Census key: never print or write it.
4. Downloads: name the file, source and size, get Seth's OK; log in docs/SOURCES.md.
5. No heavy compute at app start; long fits run in ExtendedTasks; shared code lives in stif/pipeline.py.
6. Every report records state, counties, regional assignments, base year, weighting, model specification and
   evaluation period (stif/records.py) and carries the mathematical appendix.
7. Git: never commit data/ or reports/ (or parquet_data.zip). Commit only when Seth asks.
8. Reproduction code (stif/codegen.py, stif/repro/): any change to an analysis in stif/ must be made in the Python
   and R templates too; tests/test_codegen.py compares them with the app (Python exact, R to rounding).
9. Reports: add content only through the Builder's methods (h1, p, bullets, equation, figure, table), never by
   appending to b.story directly, or it will be missing from Report Assets (stif/assets.py builds report.qmd from
   the Builder's log). A table whose cells are formatted text must pass num= (tables.NumTable / LongTable) so its CSV
   holds numbers (D-37). Trend lines are solid through reported years and dashed across the years between
   (sti_index.gap_bridges; D-34, D-42); dashed means only that, so model forecasts are dotted, the naive dash-dot.
10. Errors that are identified and logged will be saved into ~/Workshop/Shiny Projects/Shiny-HIV/ and tagged with the relevant date.
	Analyze any errors logged, respond to each, identify the solution and implementation, propose it, execute it when instructed, and then 
	move the error log into Shiny-HIV/resolved/.

## Commands
`uv sync` · `uv run shiny run shiny-hiv-app.py --launch-browser` · `uv run pytest` ·
`uv run python scripts/make_report.py index --state WI --code python r` · `uv run python scripts/make_data_zip.py`

## Session protocol
Start: read this file, docs/PROGRESS.md, docs/DECISIONS.md; run `uv run pytest`; report in ≤ 5 lines.
End: update docs/PROGRESS.md (Where we left off, one Next action, open questions). Decision changes: dated entry in
docs/DECISIONS.md with the reason.
