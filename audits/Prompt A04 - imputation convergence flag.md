# Prompt: imputation model has no convergence signal (audit finding A04, software gap)

*Paste everything below the line into a new Claude Code session opened in the Shiny-HIV repository.*

---

Work in the Shiny-HIV repository (`seth-meyer/Shiny-HIV`, Python package `stif`). Read CLAUDE.md, docs/PROGRESS.md and
docs/DECISIONS.md first, follow the session protocol, and treat docs/DECISIONS.md as binding. The background is in
`audits/Shiny HIV Manual Audit 12-14-26.md` (finding A04) and the Phase A review in the same folder (section 3a).

**The gap.** The multiple-imputation sampler in `stif/imputation.py` fits a negative binomial (NB2) model by IRLS
(`nb_irls`), with log alpha drawn on a grid (D-76) inside a data-augmentation loop (`impute_frame`, around lines
310-356). It has no convergence signal:
- `nb_irls` stops at `maxit = 100` without saying whether it converged.
- `impute_frame` raises nothing beyond an assert that every suppressed cell belongs to an informative county.
- No diagnostic tells the user, the record or the report when a fit or the chain behaved badly.

A non-converged fit would silently feed every imputation and every pooled result.

**Phase A: investigate first, change nothing.**
1. Trace every exit path of `nb_irls` and of the grid draw for log alpha (`log_alpha_density`, `draw_on_grid`):
   - what "converged" means there (tolerance, on what quantity);
   - what happens at `maxit`;
   - what happens on non-finite deviance, weights or coefficients;
   - what happens on a singular or near-singular Z'WZ, including the `_mvn` symmetric square root.
2. Count how often non-convergence actually occurs. Run the sampler (not the app) for every state and region in the
   default configuration, plus California with the preset regions and base year 2010. Record per region x HIV
   measure:
   - iterations used per IRLS call (maximum, and how many hit `maxit`);
   - any non-finite value;
   - the range of the alpha draws, including how often a draw lands at the grid edges -12 or 3.
   Use a throwaway harness outside the repository; do not edit `stif/` for this.
3. Report the results to Seth with file:line evidence, then propose the smallest change that makes non-convergence
   visible. Options to weigh:
   - a `converged` flag and iteration count returned by `nb_irls`;
   - per-region counts in `mi["diagnostics"]`;
   - a line in the record's `imputation` block;
   - a warning in the app and the report.

   For each option, say whether it changes any configuration hash. Recorded keys are hashed (D-56, D-59), so new
   *hashed* keys move every imputation-mode hash; a diagnostic outside the hash does not. Prefer the option that moves
   no hash unless there is a reason.

**Phase B: only after Seth approves a specific option.**
- Implement it in `stif/imputation.py` (and `stif/sti_index.py` if diagnostics travel there).
- Mirror any analysis change in the Python and R reproduction templates (CLAUDE.md rule 8; the R template stops under
  imputation, so say what, if anything, it needs).
- Add tests:
  - a synthetic design that cannot converge in `maxit` sets the flag;
  - a normal design does not;
  - draws are unchanged bit for bit when the flag is off (D-76 reproducibility).
- Update Methods M2 (`stif/methods.py`, export with `scripts/export_methods.py`) and docs/R_PYTHON_ROSETTA.md.
- Add a dated DECISIONS.md entry.
- Confirm that the California manual run's imputations, hashes and slopes are unchanged. Use `scripts/diag_imputation.py`
  and the D-76 checkpoint hashes.
- Do not commit, push or deploy unless Seth asks.

Never guess about behaviour you have not traced; say "not determined" instead.
