# Shiny-HIV manual audit (2026-12-14): what we decided and changed

For the auditor, from Seth Meyer, 2026-12-17.

Thank you for the audit. All 22 findings (A01–A22) were reviewed on 2026-12-17, and every one is settled and live in
the app, the user manual and the project website (releases 1.7.1 to 1.7.4). Each finding was checked against the code
or recomputed before a decision was taken. We followed your two rules:
- no citation, no implementation;
- approving a wording correction is not approving a change to an estimator, default, sample or result.

Only A04 changed how anything is computed, and it was approved separately.

- **Manual:** https://01a2413a-a7b3-ea15-1ba2-c448fbbb2f87.share.connect.posit.cloud/. Chapter 17, *Audit findings
  and decisions*, lists every finding with its decision, the chapter it changed and your sources.
- **Code and decision log:** https://github.com/seth-meyer/Shiny-HIV. Decisions D-78 to D-82 are in
  `docs/DECISIONS.md`, and the full item-by-item response is in `audits/`.
- **California examples:** the configuration hashes and numbers quoted in the manual are the same before and after
  every release.

## Decisions by finding

| ID | Your finding (short) | Decision | Release |
|---|---|---|---|
| A01 | Release and data provenance did not match everywhere | The website quotes the current release. The manual's front page names the data release only after hashing every file against its manifest. | 1.7.2 |
| A02 | Losing significance with county fixed effects does not show there is no within-county association | The manual now says "consistent with differences between counties" and asks for both slopes and both intervals to be reported. See also the correction below. | 1.7.2, 1.7.3 |
| A03 | The 1-case and 4-case settings do not bound a slope or an index | They are now called scenarios, not bounds; they bracket a rate or a mean of rates only. | 1.7.1 |
| A04 | Imputation is conditional on the model; the fit reports no convergence | The assumptions are stated. Convergence is now checked and the failures fixed; see below. | 1.7.1, 1.7.4 |
| A05 | Forecast 2024 STI values are generated regressors | Stated, and each run's 2008–2023 fit is quoted beside the main result. | 1.7.1 |
| A06 | A count of designs excluding zero is not a test when designs overlap | The overlap is explained, and a Markov bound and the Holm count are reported. A calibrated test is deferred. | 1.7.1 |
| A07 | The funnel's 5% benchmark ignores which counts are published | The benchmark is recomputed given publication: about 4 of 46 expected, against 25 observed. A simulated funnel is deferred. | 1.7.1 |
| A08 | Comparing significance across Moran's I scopes does not locate clustering | The rules now say "consistent with, does not establish" and require I > 0. | 1.7.2 |
| A09 | A published county's index still depends on the suppression setting | Explained, with Los Angeles's index under each setting. | 1.7.1 |
| A10 | How denominators are recovered was not described | The four-step order is explained. | 1.7.1 |
| A11 | Weighted and unweighted skill scores have different targets | The rule is reworded. | 1.7.2 |
| A12 | Slopes from different regions are in different units | The manual now says to compare them only after converting to rates. | 1.7.2 |
| A13 | A regional index can change because its counties change | The composition rules are reworded. A county-membership field is deferred. | 1.7.1 |
| A14 | The preferred forecast model need not beat the naive forecast | The naive forecast is described as a benchmark, not a candidate. | 1.7.1 |
| A15 | Possible look-ahead in the forecast back-test | Tested; no look-ahead was found. The validation folds and the selection rule are now described. | 1.7.1 |
| A16 | exp(RMSE) − 1 is not a percentage error; 95% intervals are nominal | Reworded in the manual, Methods and the app; observed coverage is reported. A smearing correction is deferred. | 1.7.1 |
| A17 | Only published county-years can be scored | The scored and skipped county-years are stated. | 1.7.1 |
| A18 | Counts and terms mixed HIV diagnoses with prevalence | Counts are split by measure and the terms corrected. | 1.7.2 |
| A19 | Not every other county sits below 1 in the base year | Now says "average below 1". | 1.7.2 |
| A20 | CR2 and imputation do not guarantee wider intervals or 95% coverage | Accepted in full; see below. | 1.7.3 |
| A21 | The four-check grid is a tally, not a score | Now labelled a tally of different questions. | 1.7.2 |
| A22 | A configuration hash identifies a run; it is not a reproduction package | The website now says what the R and Python scripts do and do not reproduce. The R imputation path is deferred. | 1.7.2 |

## A20: inference wording (1.7.3)

You were right that the manual promised more than CR2 and multiple imputation deliver.
- **What we found in the California run:**
  - The Satterthwaite df run from 1.5 to 10.9, and 10 of 24 designs are below 4.
  - The lowest, R2 HIV diagnoses on gonorrhea (df 1.47), comes from one county: San Francisco holds 71% of the
    region's within-year variation in the gonorrhea index (df 8.0 without it). It does not come from a shortage of
    counties (the region has 18).
  - A larger imputed share does not mean a wider interval (rank correlation of half-width with λ: −0.50).
- **Changes:**
  - "Wider" and "honest" claims are replaced by what the run reports.
  - A table of df and λ now sits beside every interval, in the app, the PDF and the report assets.
  - A new rule flags df < 4 and names the dominant county.
  - Methods M2's description of the omitted Barnard–Rubin factor is corrected (it would cut df of 2–10 by 15–40%),
    and Methods M6 now says what CR2 does not promise.
- **Coverage check:** we simulated CR2 coverage on the 24 real California designs: 4,000 replicates, three error
  structures, year and two-way specifications.
  - **Result:** 93.5% to 99.9% (median 96.1%), conservative below df 4.
  - **Limits:** complete data only (not the imputation pooling), unweighted, normal errors.
- **Not changed:** the Barnard–Rubin small-sample factor stays omitted, by decision.

**A correction to our own round-two change (A02).** We had written that the two-way fixed-effects interval "is wider"
because it uses only within-county change. In California it is wider in only 8 of 24 designs. We withdrew the
sentence: the manual now says the interval can be wider or narrower, and asks for both to be compared and reported.

## A04: imputation convergence (1.7.4)

Your concern was real, and in places worse than the finding suggested.
- **What a trace of every state's default regions found** (320 imputation models):
  - The IRLS returned its last iterate at the iteration cap without saying so.
  - 14 models had final fits that never converged, 3 of them in all 400 draws.
  - Minnesota's default run crashed.
- **Two mechanisms:**
  1. **Separation.** A suppressed count is always 1–4. So in a year when every fitted county of a region is a
     published zero, the likelihood rises without bound as that year's rate goes to zero: the MLE does not exist,
     and the flat-prior posterior is improper. The IRLS walked to the numerical floor, Z′WZ became singular to
     rounding, and the Cox–Reid term turned into noise, or into a NaN that crashed the run.
  2. **Fisher-scoring cycles at large dispersion.** A row's observed information exceeds its expected information by
     the factor (1 + αy)/(1 + αμ), which reached about 17 in one case. The step can then alternate between two
     points indefinitely.
- **Fix:**
  - Separated published zeros are left out, found by a linear programme (Santos Silva & Tenreyro 2010; Correia,
    Guimarães & Zylkin 2026). This extends the existing rule for counties that are all zeros.
  - A fit that Fisher scoring does not converge restarts by Newton's method with step-halving (Marschner 2011).
  - Year effects require at least as many positive or suppressed county-years as parameters.
  - Every model is checked, and any adjustment or remaining failure is named in the app and the PDF.
- **Verified:**
  - Every state's default regions, plus 59 random region assignments that had produced separation (533 more
    models): no run stops and no fit is left unconverged.
- **Hashes:**
  - California's numbers and hashes are unchanged.
  - The 19 of 48 default state configurations whose numbers the fix changed get new hashes. Each changed run's record
    carries a line saying what changed.

## Deferred, by decision

These five suggestions are separate pieces of work. They are not rejected; they are deferred, and none is needed for
the current claims:
- a simulated funnel (A07);
- a calibrated test of the rejection count (A06);
- a county-membership field (A13);
- a smearing correction (A16);
- the R imputation path (A22).

Questions about any finding or decision can go to Seth Meyer through https://seth-meyer.github.io/ or as an issue at
https://github.com/seth-meyer/Shiny-HIV/issues.
