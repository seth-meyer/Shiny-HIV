# Audit A04, Phase A: imputation convergence (2026-12-17)

Trace by a Sonnet subagent (harness outside the repository; instrumented draws bit-identical to the original, California draw SHA-256 c358b3f2ee0a). Verified under Opus on 2026-12-17:
- Minnesota's default configuration (base 2019) raises `LinAlgError: SVD did not converge` after 17 s, in unmodified code (`pipeline.run_index(pipeline.default_index_config("MN"))`).
- South Dakota, independent counter on the draw-time fit (`imputation.py:335`): R2 HIV diagnoses 400 of 400 fits stop at maxit = 100, R1 HIV diagnoses 5 of 400, every other frame 0. Matches the trace.
- Code paths re-read: `nb_irls` (`imputation.py:86-110`) returns the last iterate at maxit with no flag; the Cox-Reid term (`:152-154`) takes log of eigenvalues that can be <= 0 by rounding; `_mvn` (`:250-252`) clips negative eigenvalues silently.

Decision pending (Seth). The subagent's report follows unchanged.

---

# A04 Phase A: imputation convergence signal. Report

Nothing in the repository was edited. Harness and outputs: `/private/tmp/claude-501/s/149528317926/scratchpad/a04/`
(`harness.py`, `sweep.py`, `agg.py`, `convergence_by_frame.csv`, `convergence_by_state.csv`, `ca_frames.csv`, `state_*.json`).
Instrumented run is bit-identical to the original on California: SHA-256 of all draws c358b3f2ee0a for both (also c358b3f2ee0a
in the 8-worker sweep, single-thread BLAS).

## Headline
1. Non-convergence is real and silent. 14 of 320 imputation frames (4.4%; all HIV diagnoses, none prevalence) have at least
   one final-draw IRLS (`impute_frame:335`) that hits maxit=100; in 3 of them (MT R2, ND R1, SD R2) every one of 400 draws does.
2. One default-configuration state, Minnesota, crashes with an uncaught LinAlgError in the unmodified code (R1 HIV diagnoses).
3. Cause of both: quasi-complete separation (a year or county effect with all-zero counts drives its coefficient to -infinity). `rank` (line 325)
   covers only structural rank deficiency, not this.
4. California (preset, base 2010): no maxit hit at the fine or final-draw sites, no non-finite value, no draw at the grid edges.

## Step 1. Exit paths (file = stif/imputation.py)

| Path | file:line | What happens | Signalled? |
|---|---|---|---|
| IRLS converged | 100-102 | `max|new - beta| < tol` (sup norm of the coefficient change, absolute, not relative; tol 1e-9 default; 1e-7 on the grid nodes via GRID_TOL, 150) then `break` | No flag |
| IRLS hits maxit | 93, 103 | `for` loop ends; the last iterate `beta = new` is returned as if converged. maxit 100 default; 25 on the coarse grid pass by design (80, 174); 100 on fine pass (178) and on the draw-time fit (335) | No: nothing returned, logged or raised |
| Start values | 89-92 | lstsq of log(max(y,.5)) - off, or the previous node's beta | n/a |
| Linear predictor clip | 94, 104, 337 | eta clipped to [-30, 30], so mu in [e^-30, e^30], w finite, no overflow | No (silent saturation; 19,721 fine and 4,800 draw calls end with |eta|>30 in the sweep) |
| Non-finite y, alpha, beta in IRLS | 99 | NaN or inf reaching `np.linalg.lstsq` raises LinAlgError("SVD did not converge"); no guard before it | Yes, but as a hard crash. Tested directly |
| Singular or rank-deficient weighted Z | 90, 99, 108 | `lstsq(rcond=None)` returns the minimum-norm solution; `pinv` default cutoff drops small singular values. Neither reports rank | No (lstsq rank < p in 10,720 calls of 854,977) |
| Z'WZ near-singular, covariance | 108, 250-252 | V = pinv(Z'WZ); `_mvn` takes eigh of (V+V')/2 and sets negative eigenvalues to 0 (252). Null directions get zero variance | No. Harmless at 1e-16 (MD); real at -5e6 to -1.3e7 in the three frames that never converge |
| Non-finite V into `_mvn` | 250 | eigh raises LinAlgError | Crash |
| Cox-Reid term | 152-154 | `log(ev)` of the `rank` largest eigenvalues of Z'WZ. If the smallest kept one is <= 0 by rounding, log gives NaN (RuntimeWarning "invalid value encountered in log") and l_CR = NaN | Warning only, then NaN propagates (next row) |
| NaN on the grid | 175-179, 331-335 | One NaN node makes `lg - lg.max()` NaN at all 41 nodes. `draw_on_grid` then returns NaN (tested); `np.argmax` of NaN picks the NaN; alpha* = NaN reaches `lstsq` at 335 | Ends as the LinAlgError crash in MN R1 diagnoses. Nothing names the cause |
| Grid edges | 78, 173, 176, 179, 205-214 | Flat prior on [-12, 3] is a hard truncation: coarse nodes -12..3; fine grid ends at the coarse node one step outside the mass, clamped to [-12, 3] (176); the draw is clipped to its segment (214), so it can never leave [-12, 3] | No. Edge-hugging is not reported |
| Truncated-NB weights | 217-240 | D-76 form is finite for mu > 0 and alpha in [0, inf] (226-230). If a row were NaN, comparisons are False and the row draws 1 (240) | No. Zero non-finite rows in the sweep |
| Suppressed rows not in an informative county | 346 | `assert` after the loop | Yes (assert) |
| What is returned | 347-356, 359-382 | `diag` has counts, mean imputed, shares, median alpha, STI coefficient quantiles. No iteration, convergence or edge field | No |

No caller catches anything: `sti_index.compute_mi:264` calls `impute_state` bare.

## Step 2. Counts

Method: monkeypatched `nb_irls` (a faithful copy plus counters), `draw_on_grid`, `log_alpha_density`, `nb_log_marginal`, `_mvn`,
`draw_truncated_nb`, `impute_frame`; each calls the original or an identical copy. Default configuration of every state
(`pipeline.default_index_config(state)`; base year 2019, preset regions where they exist, otherwise k-means), California with
the manual preset (`default_index_config("CA", base_year=2010, weighted=False, pop_source="atlas_13plus", pop_year=2010,
inference="CR2")`, as in `scripts/diag_imputation.py:195`). M = 50, burn 200, thin 4, seed `sti_index.MI_SEED`.

Covered: all 51 states in `data.states_with_data()`. AK, DC, DE have nothing suppressed (no frame). 48 states, 320
frames (region x measure with at least one suppressed cell), 26,697 suppressed county-years, 8 worker processes, 851 s wall
(about 50 min of single-process time; California alone 18 s uninstrumented, 63 s in the loaded sweep). Table:
`convergence_by_frame.csv` (one row per state x region x measure; columns per call site coarse / fine / draw: calls, iterations,
max iterations, hit maxit, last |delta|, non-finite, eta clip, lstsq rank deficiency; alpha-draw range and edge counts;
mode and grid at edges; warnings; crash text) and `convergence_by_state.csv`.

IRLS calls and maxit hits (mean iterations 7.2 coarse, 6.5 fine, 9.2 draw):

| Site | Calls | Max iter | Hit maxit | Frames with a hit |
|---|---|---|---|---|
| Coarse (cap 25 by design) | 204,176 | 25 | 9,999 (4.9%) | 154 |
| Fine grid (tol 1e-7, maxit 100) | 523,201 | 100 | 7,966 (1.5%) | 46 |
| Draw-time fit (`impute_frame:335`, the one that sets beta*) | 127,600 | 100 | 2,062 (1.6%) | 14 |

- The 14 draw-time frames (all HIV diagnoses, 10 states ID KS MI MT ND NE OK SD UT WY), hits of 400 draws: ID R1 1, KS R2 1, MI R1 6,
  MT R2 400, MT R3 6, ND R1 400, ND R2 14, NE R1 20, NE R2 360, OK R1 4, SD R1 5, SD R2 400, UT R3 304, WY R2 141. They hold 479 of 26,697
  suppressed cells (1.8%), 73 more in the MN crash frame.
- Last coefficient change at maxit: up to 3.9 in the draw-time fit (MT R2), 4.5 on the fine pass; not tiny. Only ID R1 (2e-6) and KS R2 (2e-5), one hit each, are under 1e-3.
- 10 of the 14 coincide with a Z'WZ having near-null directions (eigenvalue < 1e-12 of the largest; 16 frames in all, incl. MD R1-R4,
  MT R4, OR R3 which converge), all HIV diagnoses. The other 4 (KS R2, MT R3, ND R2, OK R1) do not: not determined why.
- Persistent frames MT R2, ND R1, SD R2: V has eigenvalues -5.3e6, -1.2e7, -1.3e7 (clipped at 252) in 250 to 398 of 400 draws; median alpha*
  0.72 / 0.09 / 6.2 against 1e-4 to 3e-3 typical. The effect on the pooled slopes is not determined (imputed shares look ordinary:
  MT R2 1/2/3/4 = 62/20/11/6%).
- Non-finite: beta 0, eta 0, w 0, V into `_mvn` 0, truncated-NB rows 0, `_mvn` output 0. One non-finite l_CR (MN R1 diagnoses, first refresh),
  which poisons all 41 fine nodes and then crashes.
- Why MN crashes: in R1 diagnoses a year has all-zero counts, so mu is about 1e-13 for that year and Z'WZ has an eigenvalue of about 1e-14
  (the same size as eigvalsh's rounding noise). One fine node (log alpha -1.875) came out <= 0, its log is NaN, and the Cox-Reid term is noise
  (l_CR is jagged by about 1 unit between neighbouring nodes) even where it stays positive. The same unmodified code crashes on MN with the
  same exception (checked without instrumentation).

Alpha draws (127,601 draws): min -11.99997, max 2.94; none exactly at -12 or 3 (the draw is continuous), but 4,215 (3.3%) within
0.5 of -12, in 218 of 320 frames, and 45 within 0.5 of 3 (5 frames). The fine grid reached -12 in 10,477 of about 12,800 refreshes
(82%) and 3 in 1,427; the posterior mode sits on a fine-grid edge 2,982 times. Near-Poisson frames pile against -12 (as D-76 expects);
this is not signalled. 133 frames have median log alpha below -6, 34 below -9.

California preset (7 frames, 279 suppressed cells): coarse hits 40 of 640 (R1 diagnoses) and 56 of 640 (R4 diagnoses), the by-design cap;
fine 0, draw 0; max draw iterations 7-10; no non-finite values; R1 diagnoses alpha draws -11.9984 to -2.89, 30 draws within 0.5 of -12.
Counts of those: `ca_frames.csv`. One other state, Minnesota: crash above (R4 and the rest converge).

## Step 3. Options and hashes

Hash mechanics (cited): `reports.record_hash` (stif/reports.py:287-297) hashes every key of the record except `NOT_HASHED` (284:
generated, config_hash, pdf, math_appendix, report_sections, hash_version, data_release). `records.index_record:108` puts
`imputation_block(cfg, res)` (records.py:201-217) into the record under `imputation`, which is hashed. `imputation_block` reads
only `mi["M"]`, `mi["note"]` and `dg["n_suppressed"].sum()` from the diagnostics, so extra diagnostic columns are not read. Other
consumers of `mi["diagnostics"]`: `sti_index.mi_table_num:381` (named columns only), `reports.py:606`, `index_tab.py:955`,
`build_manual.py:298-300` (n_suppressed, hiv). `restore.differences` (restore.py:316-324) also skips `NOT_HASHED` keys.

| Option | Change | Hash impact | Effort |
|---|---|---|---|
| A. `converged` and iteration count out of `nb_irls` | Keep the return arity (3-tuple used at 122, 128, 335 and `tests/test_signs_and_invariants.py:272`); add an optional `info` dict argument or a module-level recorder. Loop and arithmetic untouched | None. Not in any record; draws bit-identical | Small |
| B. Per-region counts in `mi["diagnostics"]` (calls, max iterations, hit maxit at each site, non-finite flag, draws within 0.5 of -12 / 3, near-null eigenvalues, `_mvn` clipped) | `impute_frame` builds them (needs A); extra keys in `diag` flow to the DataFrame at `impute_state:373` | None: no record code reads these columns; `res["mi"]["diagnostics"]` is not hashed | Small to moderate |
| C. Line in the record's `imputation` block | New key inside `imputation_block` | Hashed: every impute-mode hash moves, and the hash would then depend on results. D-56 rule, so a new release and HASH_VERSION decision. Avoid | Small, costly |
| C'. Same line as a new top-level record key added to `NOT_HASHED` | One name added at reports.py:284, key written in `index_record` | No existing hash moves (absent key in old records, excluded in new ones); `restore.differences` skips it. Not tested end to end | Small |
| D. Warning in the app and the report | `index_tab.py:955` text and `reports.py` suppression paragraph / `mi_table_num` column read B's columns | None (presentation, D-46); the PDF is not hashed | Small |
| E. Make the MN crash a per-frame fallback instead of an exception | e.g. guard NaN l_CR or non-finite alpha; changes numbers for the frames it touches | Moves hashes only for runs whose imputations change; this is a sampler change (D-56 rule, new decision) | Moderate; needs your approval separately |

## Recommendation

Do A + B + D: a convergence record per call site returned by `nb_irls` without changing its arithmetic, per-frame counts in
`mi["diagnostics"]`, and a short warning and `mi_table_num` column when any final-draw fit hits maxit, any non-finite l_CR occurs, or V has
negative eigenvalues beyond rounding. It moves no hash and changes no draw (verify with the c358b3f2ee0a draw hash on California and the D-76
checkpoint hashes). Add C' only if you want the flag inside the saved record. Treat the MN crash and the 14 non-converging diagnoses
frames (separation) as a separate sampler decision (E): a flag makes them visible but does not fix them, and fixing them moves numbers.

Caveats: counts are per frame under the default configuration (base year 2019, unweighted) in this checkout; other base years or the
Mono-style preset changes in other states were not run. "Hit maxit" is by the code's own tolerance (1e-9 on the last coefficient change at
the draw site), which is stricter than 1e-7 on the fine pass.
