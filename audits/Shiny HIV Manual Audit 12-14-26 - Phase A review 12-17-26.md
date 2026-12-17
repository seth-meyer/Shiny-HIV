# Shiny-HIV manual audit (ChatGPT, 2026-12-14): Phase A review

**Reviewer:** Claude (Opus 5.5). Two Sonnet subagents ran the code traces; Opus checked their results.
**Date:** 2026-12-17
**Status:** review only. Nothing in the app, the manual sources or the data was edited. Seth decides each finding by ID
before Phase B. The final response to the auditor, and the DECISIONS.md entries, come after those decisions.

## 0. Baseline (audit section 1, Phase A step 1)

| Item | Value |
|---|---|
| Branch / commit | `main` at `52e22ae` ("Add audit documentation from ChatGPT ..."); working tree clean before this file was added |
| Tests | `uv run pytest`: 258 passed, 1 skipped, exit 0 (2026-12-17, on the Mac) |
| App release | `config.APP_VERSION` 1.7.0, `HASH_VERSION` 1.6.0 (`stif/config.py:37,43`) |
| Live app | Footer reads "Shiny-HIV 1.7.0 · data release shiny-hiv v1.0.0" (read in a browser, 2026-12-17) |
| Manual | Header reads "Shiny-HIV 1.7.0 · manual built December 13, 2026 · ... · data release: local data folder"; hashes 1b5fb1097a49 (index), 8e88dba5717e (Index OLS), 4d52e36ee18e (pooled OLS), 1482a1fa8a0e (forecasts) |
| Data | All 11 files in `data/` match `Data Reconstruction Kit/release_manifest_v1.0.0.json` by SHA-256 (11 of 11) |
| Landing page | `~/Workshop/website-source/projects/shiny-hiv.qmd` says 1.6.0 (lines 68, 77) |
| Where the audited text lives | Interpretation rules and model sentences: `scripts/manual_pages/*.py` (the manual's generator, D-69/D-70/D-77). They are manual-only: no rule text is emitted by the app. The app's PDF report writes its own summary from `si.summary_facts` / `si.twfe_facts` (`stif/reports.py:532-600`) |

Method: the published wording was read from the built chapter notebooks (`docs/manual_cache/web/site/*.ipynb`, the
deployed copy), then traced to its generator line. Numbers were checked against the cached California run
(`docs/manual_cache/california.pkl`). All 15 DOIs in the audit resolve to the works cited (Crossref titles match).
Resolving a DOI does not show that the paper supports the claim. For the elementary findings the derivation is the
support, and I re-derived each one.

## 1. Register

> **Status 2026-12-17 (after the review with Seth).** Implemented as wording only in release 1.7.1 (D-78): A03, A04
> (three items; convergence flag by separate prompt), A05, A06 (option b: Markov bound and Holm count), A07 (option b:
> selection-adjusted benchmark, about 4.4 of 46), A09, A10, A13, A15, A16, A17. A20 sent to a separate review by prompt.
> Round two, release 1.7.2 (D-79): A01, A02, A08, A11, A12, A18, A19, A21, A22 implemented; A14 settled in round
> one. Every item's decision: `Shiny HIV Manual Audit 12-14-26 - Response 12-17-26.md`.

Disposition terms follow the audit: confirmed / partial / not reproduced / rejected / deferred. Type: D documentation,
S software, M methodological choice, E enhancement.

| ID | Bucket | Disposition | Type | Evidence (source) | Minimal change proposed | Seth |
|---|---|---|---|---|---|---|
| A01 | close quickly | partial | D | Live app and manual both 1.7.0; landing page 1.6.0 (`website-source/projects/shiny-hiv.qmd:68,77`); manual says "local data folder" although the files are release v1.0.0 byte for byte (`build_manual.py:186`, `p00_front.py:28,131`) | Landing page to 1.7.0. Manual header names the data release when local checksums match the manifest (in `build_manual.py`, not `stif/`, so no app fingerprint moves). No manifest system | |
| A02 | elementary | confirmed | D (+S wording) | `p06_index_association.py:339-355` (IDX-TWFE-01/02/03, Q-IDX-11, Q-IDX-65), `:365-368` (write-up, self-check); `p11_wrapup.py:448-450` (CHK-02), `:411`, `:474`; app PDF bullet "Between counties, not over time" (`stif/reports.py:573`) | Report the two slopes and intervals; say the attenuation is *consistent with* persistent county differences; "the data do not establish a within-county association". Chapter 6's own text (line 543 of the chapter) already says the year-effects slope *mixes both*; the rules contradict it | |
| A03 | elementary | confirmed | D | `p10_data.py:567`: "Robust: no value the hidden counts could take overturns it." (`:137` is already properly qualified) | Rewrite the self-check answer: the two uniform settings are two scenarios, not bounds on a slope; stability under both is informative only about those two | |
| A04 | code trace | partial (model sound; documentation gaps) | D (+S small) | Section 3a: censored NB2 by data augmentation, proper MI, Rubin with Barnard-Rubin df; 2024 STI forecasts are imputation covariates; no IRLS convergence flag | State the covariates (including 2024 forecasts), the conditional reading and the two approximations. Sensitivity run without STI covariates: defer | |
| A05 | design | partial | D / M | Limitation acknowledged only in a technical note (`p05_index_basics.py:263`). Every run already fits 2008-2023 and 2008-2024; in the California run both give 10 of 24 intervals excluding zero, median slope change 0.004, largest 0.035. The PDF already reports this (`stif/reports.py:591`); the manual does not | Keep 2008-2024 as the main sample (D-25, D-45). Put the 2008-2023 comparison into chapter 6's write-up. Reword "a 2024 STI value holds no HIV information": it uses no HIV data, but past STI is correlated with HIV | |
| A06 | elementary + sharpen | confirmed | D | `p11_wrapup.py:418` ("so it overstates the problem"), `:441` ("many more, so the count itself carries information"), `p01_start.py:319`, CHK-01 `:445` | Drop "overstates". The independence curve is right for "at least one" and badly wrong for "ten": see section 4. No Holm adjustment by default (design choice, below) | |
| A07 | design + sharpen | confirmed | D | `p01_start.py:254`: "More counties than that lie outside, so California's counties differ by more than chance alone" against 0.05 x 46 = 2.3 | Relabel the 2.3 as a nominal benchmark. Optionally quote the selection-adjusted expectation (4.4; section 4) | |
| A08 | elementary | confirmed (POP-MI-04); partial (POP-MI-03) | D | `p09_population.py:346-349`: POP-MI-04 needs no I > 0 and infers "mostly between the regions" from a significance contrast; POP-MI-03 already carries a power caveat | POP-MI-04: "consistent with ..., does not establish"; add I > 0 to its condition; say what happens when a region has no test (POP-MI-02). POP-MI-03: "no clear evidence that ..." | |
| A09 | code trace | confirmed | D (+E optional field) | Section 3a: LA (never suppressed) has index 2.44-2.88 in 2010 across modes; R3 2011 (0 imputed) moves 5%. DATA-PRO-03 `p10_data.py:298`, DATA-REG-02 `:522`, Q-DATA-12 `:526` | Reword both rules and Q-DATA-12; tighten their conditions. Optional `n_imputed_base` field (separate approval) | |
| A10 | code trace | partial | D | Section 3a: recovery hierarchy in `scripts/build_population.py:41-141`; not described in chapter 3 | One primer paragraph on the denominator hierarchy; rounding effect negligible (at most about 0.1%) | |
| A11 | (not sorted on 12-14) | partial | D | Funnel "pooled rate" is total cases over total population (`fig_start.py:45-49`), so it is correct. IDX-PERF-02 "Population weighting improved the prediction" (`p07_index_models.py:452`) compares skill under two different losses | Reword IDX-PERF-02: the weighted and unweighted skills score different targets. Nothing else | |
| A12 | (not sorted on 12-14) | partial / mostly addressed | D | Chapter 6 already converts index-point slopes to rates (worked example; Q-IDX-61) and warns against comparing panels across regions | One sentence: slope sizes in different regions are in different units; compare after converting to rates | |
| A13 | design | confirmed (wording); E (new field) | D / E | IDX-TRD-02 / Q-IDX-05 (`p05_index_basics.py:311-313, 333`): "part of the change ... comes from which counties are counted" whenever the counts differ. IDX-TRD-03 is marked "needs new field" | "may come in part from". Defer the membership field (IDX-TRD-03) as an enhancement | |
| A14 | elementary | partial | D | Mostly disclosed already: IDX-WIN-01, FC-CMP-01 and the chapter 8 self-check explain "preferred" against naive. Two lines presume the winner beat naive: `p05_index_basics.py:239` ("a model is only worth using if its RMSE beats it. The model with the lowest RMSE wins") and `:268` ("by how much it beat repeating 2023") | Say the winner is the best of the three penalised models; naive is a comparator, not a candidate (D-24, D-45) | |
| A15 | code trace | not reproduced (leakage); partial (validation wording) | D | Section 3b: early-origin forecasts unchanged when later years are perturbed; only the population back-fill (`forecast.py:190`) reaches back, and only into the interval's size group | Document: interpolation-style out-of-fold residuals; winner chosen and reported on the same back-test. Population back-fill: optional one-line fix (forward-fill only), an app change | |
| A16 | elementary (label) + code trace (coverage) | confirmed (label, manual and app `forecast.py:459`); partial (coverage) | D | `p08_forecasts.py:168`, `:496`: "exp(RMSE) - 1 is about the typical percentage miss" | "a multiplicative factor on (1 + rate): about 15% for Los Angeles". "nominal 95%; observed 93% here"; one Methods M3 sentence on the median-type back-transform | |
| A17 | code trace | confirmed | D | Section 3b: 352 scored, 107 suppressed skipped; scored median population 247,660 against 40,657 skipped | State the scored and skipped counts and that headline skill describes mostly larger counties | |
| A18 | elementary | confirmed | D | (a) 279 = 233 diagnoses + 46 prevalence: `build_manual.py:258` sums `n_suppressed` over both HIV measures, but `p10_data.py:401, 444-445, 488` call all 279 "HIV diagnoses". (b) "first cases": `p10_data.py:187` (Q-DATA-04), `:265`. (c) "healthier": `:121`, `:355` (Q-DATA-07). (d) DATA-REG-01 tests >= 0.5 and says "More than half" (`:519`) | Compute per-measure counts. "the reported count became positive (1-4)". Replace "healthier" with "lower diagnosis counts than they had" and drop the implied direction. ">= 0.5" to "at least half" | |
| A19 | elementary | confirmed, and empirically false | D | `p05_index_basics.py:116`: "the rest of the region's counties sit below 1 to balance it". In the cached run, LA's 15-county region has other counties above 1 in 2010 for every measure (HIV diagnoses: Fresno, Kern, Kings, Madera, Orange; prevalence: Fresno, Kern, Monterey, Orange, San Luis Obispo) | "the other counties' average is below 1" | |
| A20 | code trace | confirmed (wording) | D | Section 3a: "wider intervals" at `p10_data.py:5, 514, 526, 542`; CR2 df as low as 1.45 (R2) and 2.5-3.7 (R4) | Replace "wider" with mi_lambda and df. R2's df of 1.45: investigate separately | |
| A21 | elementary | partial | D | Grid text `p11_wrapup.py:411` ("A result that passes only the first check is a between-county pattern"), self-check `:474` | Label the count as a count of different checks, not a grade; route the "between-county" wording through A02 | |
| A22 | close quickly | partial | D | Chapter 12 caveat is good (`p11_wrapup.py:201-210`). The landing page makes no hash-restores-a-run claim, but line 47 says each run comes with "standalone R and Python scripts that reproduce the results without the app". In the default imputation mode the R script stops (`stif/repro/index_template.R:998`), and the Python script pools the bundled imputations rather than re-drawing them | Landing page: name the R limitation | |

## 2. Notes on the resolved buckets

**Elementary math, re-derived:**
- **A03:** enumerating all 16 completions of the toy example reproduces +0.1, +0.1, -0.8 and +1.0. 6 of the 16 give a
  negative slope.
- **A06:** 1 - 0.95^24 = 0.708.
- **A19:** the cache contradicts the sentence, not just its logic.
- **A18:** the 279 mislabel is a generator bug (one fact used under two labels), not a data problem.

**Design choices, my recommendation (Seth decides):**
- **A05:** keep 2008-2024 as main. It is already paired with 2008-2023 in every run, and the two barely differ in
  California. Changing the main sample would amend D-25 and D-45 and move every hash, for no change in conclusions.
- **A06 (Holm):** no adjustment by default. The family is not well defined (24 designs within one run, but users vary
  regions, base years and states). Report the family and the count instead.
- **A07:** relabel now. A calibrated funnel (simulation under the publication rule) is an enhancement; defer it.
- **A13:** wording now, membership field deferred.
- **A04 (sensitivity run without the STI covariates):** defer. It is a new analysis, not a manual correction.

**Close quickly:**
- **A01:** one stale page (the website), plus one label the manual could make exact.
- **A22:** closes once the landing page names the R limitation.

## 3. Findings that need a code trace

### 3b. Forecasting pipeline (A14, A15, A16 coverage, A17)

Traced by a Sonnet subagent; Opus re-read every cited line (`stif/forecast.py:186-194, 244-250, 318-374, 392-395,
428-467`) and accepted the trace.

**A15, temporal leakage: not reproduced (one negligible exception).**
- **One code path.** Both pipelines run through `forecast.run_backtest`; the STI Index forecasts call it via
  `sti_forecast.ml_forecasts`.
- **Training rows.** At origin T only target years < T train (`forecast.py:322`). Lags are per-county shifts.
- **Tuning.** Penalty tuning (Ridge CV, LassoCV, ElasticNetCV) uses GroupKFold by year on the pre-origin rows only
  (`:249, :330`).
- **Preprocessing.** Scaling and imputation sit inside the pipeline. The size-quartile edges come from the training
  rows only.
- **Direct test.** LA's 2022-2023 rates were multiplied by 10 in memory. Every forecast and interval for origins
  2016-2022 was bit-identical, and the tuned penalties were unchanged.
- **The one exception.** `_hw5_population` back-fills population across years (`forecast.py:190`). For 4 California
  counties whose first usable year is late, a later population sets their county-size quartile at earlier origins. It
  affects only which residual group sets the interval width, never the point forecast or the scoring.
- **What the manual should add** (not leakage):
  - The inner year folds are not chronological, so the out-of-fold residuals are interpolation errors within the
    training window, not one-step-ahead errors.
  - The winner and the reported RMSE, skill and coverage come from the same back-test, so the winner's numbers are
    optimistically selected.
  - Per-county picks (chapter 8's Los Angeles example) are chosen on 8 years of that county's own errors.

**A16, coverage and back-transform: partial.**
- **Coverage.** Coverage at origin T is scored on intervals built from pre-T residuals only, so it is a held-out
  check. The 93% (329 of 352, Ridge) reproduces.
- **What is wrong.** "about 95 times in 100" (`p08_forecasts.py`, interval paragraph) reads as observed, but the
  observed figure is 93%, below nominal. The likely cause is that the interpolation residuals are narrower than
  forecast errors. The text should say "nominal 95%; observed 93% in this back-test".
- **Back-transform.** `expm1` with no bias correction (`:394`), so the point forecast is median-type on the rate scale.
  One sentence in Methods M3 is enough.
- **The exp(RMSE) - 1 label** (confirmed above) also appears in the app's own verdict text: "about N% typical error",
  `stif/forecast.py:459`. Fixing it there is an app wording change.

**A17, scoring sample: confirmed (documentation only).**
- **Targets.** Only published rates are targets (`backtest_errors`, `:430`). Imputed or bound values never are, and
  model and naive are scored on identical rows.
- **California** (HIV diagnoses, 2016-2023): 464 forecasts, 357 published targets (66 of them zero), 107 skipped as
  suppressed, 5 dropped by the common mask, 352 scored.
- **Who is scored.** Median 13+ population is 247,660 for scored rows and 40,657 for skipped rows. The headline skill
  and coverage describe mostly larger counties. The manual should give the scored and skipped counts and say this.

**A14, candidate set: confirmed as disclosed above.** `choose_model` ranks Ridge, LASSO and elastic net only. Naive is
read only for the "beats / does not beat" sentence (`:462-465`). Ties within 2% of the best RMSE go to the fit with
fewest non-zero coefficients (`TIE_TOLERANCE` 0.02), so Ridge never wins a tie. This is consistent with D-24 and D-45;
only the two chapter 5 sentences need changing.

### 3a. Suppression, imputation and index (A04, A09, A10, A20)

Traced by a Sonnet subagent. Opus re-read the base and pooling code (`stif/sti_index.py:258-268, 274-309, 412-432`),
the manual rules (`p10_data.py:294-300, 514-542`) and the 13+ denominator build (`scripts/build_population.py:118-128`).
Opus then recomputed the Los Angeles table with its own script (scratchpad `opus/a09_check.py`). Trace accepted.

**A09, imputation-dependent index for a published county: confirmed. This is the most consequential finding.**
- **How the code works.** The region's base is the mean of the region's base-year county rates (`county_index`,
  `:423-430`).
  - Exclude mode drops suppressed base-year counties from that mean.
  - The bound modes put 1, 2.5 or 4 cases into it.
  - Multiple imputation recomputes the base on every completed panel (`:278`). The reported index is the mean of the
    50 per-panel ratios (`:303`), not the mean rate over the mean base.
- **Los Angeles, HIV diagnoses, region R3** (published every year, rate 26.9 in 2010 in every mode):

  | Mode | R3 base, 2010 | LA index 2010 | LA index 2024 |
  |---|---|---|---|
  | Multiple imputation (cached) | 9.651 | 2.789 | 1.773 |
  | Exclude | 10.115 | 2.659 | 1.691 |
  | Lower bound (1 case) | 9.330 | 2.883 | 1.833 |
  | Upper bound (4 cases) | 11.022 | 2.441 | 1.552 |

  The 2010 index spans 2.44 to 2.88, about 17%, from two suppressed base-year counties in R3. Base-year imputed HIV
  diagnosis cells: R1 10 of 19, R2 3 of 18, R3 2 of 15, R4 0 of 6. So every county in R1, R2 and R3 inherits the
  suppression setting through its base. R1's base is 3.39 under imputation against 2.06 in exclude mode.
- **DATA-PRO-03 is false** (`p10_data.py:298-299`: "never suppressed, so its index does not depend on the suppression
  setting").
- **DATA-REG-02 / Q-DATA-12 are false** ("imputation does not affect it", "rests wholly on published counts"). R3 2011
  has `n_imputed` 0 and a region index of 1.076 under imputation against 1.026 in exclude mode.
- **D-44 describes this behaviour** (a suppressed base-year cell is part of the base). The code does what was decided;
  the manual misdescribes it.
- **It sharpens A03.** For a published county, the *upper* bound setting gives the *lowest* index, because the hidden
  counts enter the denominator. The "lower" and "upper" labels describe the hidden counts, not the direction of every
  index.
- **Minimal change, documentation:** DATA-PRO-03 and DATA-REG-02 say the rate is unaffected but the index moves with
  the base, and name the region's suppressed base-year cells. Their conditions also need "no suppressed base-year HIV
  cell in the region".
- **Optional small app change:** a `n_imputed_base` field in `region_index`, so the rule can be evaluated. That needs
  its own approval: it touches `stif/` and so the manual's provenance fingerprint (D-77), but no hash.

**A04, the imputation model: model confirmed sound; documentation partial.**
- **The model.**
  - NB2 with county effects, year effects and the three standardised regional STI indexes, with a log 13+ population
    offset.
  - Suppressed cells are treated as censored on {1,...,4} by data augmentation (`imputation.py:310-356`).
  - Draws come from the truncated NB, always integers 1-4.
  - log alpha is drawn on a grid and beta from N(beta_hat, (Z'WZ)^-1) each iteration, so the imputations are proper:
    parameters vary across imputations.
- **Rubin pooling.** T = Ubar + (1 + 1/M)B with Barnard-Rubin df, per design (`imputation.py:404-422`).
- **What the manual should state:**
  - The 2024 STI covariates in the imputation model are the D-45 forecasts.
  - Conclusions are conditional on the imputation model, and the STI covariates mean imputed HIV values are not
    independent evidence of the HIV-STI link.
  - Two approximations: the alpha density is refreshed only every 10 iterations, and beta is drawn from a Gaussian
    (Laplace) approximation.
- **Software gap (small).** `nb_irls` stops at 100 iterations with no convergence flag.
- **Deferred.** The sensitivity run without the STI covariates is a new analysis.

**A10, rate denominators: partial (documentation).**
- **The HIV denominator** is the AtlasPlus-implied 13+ population.
  - It is recovered as cases / rate x 100,000 over rows with both positive, preferring HIV prevalence and filling with
    diagnoses (`build_population.py:122-126`).
  - It is interpolated log-linearly within a county and carried flat beyond its observed years.
  - A county with no published HIV rate gets the total population times the state's median 13+ share.
  - Zeros and suppressed cells never enter the recovery, and published zeros are never replaced.
- **Census and ACS enter only the weights.**
- **Rounding is not propagated.** Rates are published to 0.1 and denominators come mostly from prevalence rates of
  50 or more, so the relative error is at most about 0.1%. Negligible.
- **Gap:** chapter 3 never states this hierarchy. One paragraph, citing `docs/DATA_DICTIONARY.md` if it has the rules,
  closes it.

**A20, CR2 and imputation intervals: confirmed (wording).**
- **CR2** is Bell-McCaffrey / Pustejovsky-Tipton with a Satterthwaite df per coefficient; fewer than 3 counties gives
  no interval (D-31).
- **Clusters per region:** R1 19, R2 18, R3 15, R4 6.
- **Satterthwaite df is small:**
  - R4 2.5-3.7.
  - R2 as low as 1.45, despite 18 counties; probably one dominant county. Worth a separate look, deferred.
- **mi_lambda** (share of variance from imputation) is at most 0.32 (R1), 0.21, 0.11 and 0.08.
- **What is wrong.** Four sentences in chapter 10 say imputation-heavy regions have wider intervals (`p10_data.py:5,
  514, 526, 542`). Nothing guarantees that: widening comes only from B, which is small when few cells are imputed and
  each is bounded to 1-4. Imputation also moves the estimate through the base (A09).
- **Minimal change:** cite `mi_lambda` and the df instead of "wider", and report df beside CR2 intervals (the worked
  example already does: df 5.4).

## 4. Sharpen: for discussion with Seth

- **A06, independence cuts both ways.** Positive dependence lowers P(at least one rejection) but raises P(many
  rejections). Under independence P(V >= 10 of 24) = 1.0e-7; with identical tests it is 0.05. So for the "10 of 24"
  reading the binomial curve is anti-conservative by orders of magnitude. The manual's "overstates the problem" is
  right only for "at least one".
- **A07, the selection-adjusted benchmark.** I used the manual's own funnel code (`fig_start.limits`, pooled rate 13.56,
  46 published counties, 2024). The exact Poisson expectation of outliers is 2.79 ignoring selection, and 4.42
  conditional on publication (count 0 or >= 5). That treats the pooled rate as known and assumes no overdispersion.
  The nominal 2.3 is off by about 2x, and 25 is still far beyond 4.4. The wording is miscalibrated, but the substantive
  conclusion survives. Script: scratchpad `opus/funnel_cond.py` (to be kept with the response if used).
- **Enhancements framed as findings:** the A01 manifest, the A07 calibrated simulation, the A08 decomposition and the
  A13 field. Each needs its own approval and none is required to correct the manual.
- **DECISIONS.md:**
  - A05 (main sample) and A14 (candidate set) touch D-24, D-25 and D-45. The proposed wording changes are consistent
    with them; a change of sample or candidate set would amend them.
  - A02 sits on D-60; the change is wording only.
