# Response to the independent methodological audit of the Shiny-HIV user manual (2026-12-14)

**Owner:** Seth Meyer · **Reviewed:** 2026-12-17 · **Releases:** 1.7.1 (D-78) and 1.7.2 (D-79)
**Sources:** the audit (`Shiny HIV Manual Audit 12-14-26.md`), the Phase A review with every code trace and
recomputation (`Shiny HIV Manual Audit 12-14-26 - Phase A review 12-17-26.md`), and docs/DECISIONS.md D-78, D-79.

## How the review was done

Each finding was checked against the code or recomputed from the California runs before it was accepted. The
elementary, quick and design-choice items were checked directly. Two Sonnet subagents traced the code for the
forecasting items (A15–A17) and the suppression/imputation items (A04, A09, A20), and every citation was re-read
under Opus. A09 was also rerun independently, and the numbers matched. Seth decided each item. The audit's rule held
throughout: approving a wording correction is not approving a change to an estimator, default, sample or published
result. After each release, `build_manual.py --refresh` gave the same four configuration hashes (1b5fb1097a49,
8e88dba5717e, 4d52e36ee18e, 1482a1fa8a0e). The results, two-way results, county and region indexes, robustness
checks, imputation draws and back-test forecasts were identical too. Every finding below is therefore a correction to
what the manual *says*, not to what the app *computes*.

## Summary

| | Finding | Verdict | Decision | Release |
|---|---|---|---|---|
| A01 | Release and provenance consistency | Partly confirmed | Fixed: website page, manual names its data release | 1.7.1 site; 1.7.2 |
| A02 | TWFE significance and estimands | Confirmed | Fixed: "consistent with ... does not establish" | 1.7.2 |
| A03 | Uniform endpoints are not estimator bounds | Confirmed | Fixed: "scenarios, not bounds" | 1.7.1 |
| A04 | Imputation assumptions | Partly confirmed | Fixed in text; convergence flag referred | 1.7.1 |
| A05 | Forecast STI regressors | Partly confirmed | Fixed: 2008–2023 fit quoted | 1.7.1 |
| A06 | Multiplicity | Confirmed | Fixed: overlap wording, Markov bound, Holm count | 1.7.1 |
| A07 | Funnel conditioned on publication | Confirmed | Fixed: selection-adjusted benchmark | 1.7.1 |
| A08 | Spatial significance comparisons | Confirmed | Fixed: POP-MI-03/04 reworded, I > 0 required | 1.7.2 |
| A09 | Published numerators, imputed denominators | Confirmed | Fixed: the index moves with the setting | 1.7.1 |
| A10 | Denominator recovery | Partly confirmed | Fixed: hierarchy explained | 1.7.1 |
| A11 | Weighted rates and targets | Partly confirmed | Fixed: IDX-PERF-02 reworded | 1.7.2 |
| A12 | Slope comparability across regions | Mostly addressed | Fixed: one sentence added | 1.7.2 |
| A13 | Changing contributing counties | Confirmed (wording) | Fixed in wording; membership field deferred | 1.7.1 |
| A14 | Forecast winner versus benchmark | Partly confirmed | Fixed with A15 | 1.7.1 |
| A15 | Temporal leakage | Not reproduced | No leakage; validation wording fixed | 1.7.1 |
| A16 | Forecast metrics and coverage | Confirmed (label) | Fixed in manual, Methods M3 and the app | 1.7.1 |
| A17 | Selected scoring sample | Confirmed | Fixed: scored vs skipped stated | 1.7.1 |
| A18 | Counts and terminology | Confirmed | Fixed: per-measure counts and wording | 1.7.2 |
| A19 | Base-year worked example | Confirmed, empirically false | Fixed | 1.7.2 |
| A20 | CR2 and MI interval guarantees | Confirmed (wording) | Referred to a separate inference review | open |
| A21 | Four-check figure | Partly confirmed | Fixed: a tally, not a grade | 1.7.2 |
| A22 | Hash versus reproducibility | Partly confirmed | Fixed: website names the R limitation | 1.7.2 site |

## Item by item

**A01: release and provenance.** The live app and manual agreed (1.7.0), but the website's project page still said
1.6.0. The manual also called its data "local data folder", although all 11 files match release v1.0.0 byte for byte.
*Decision:* the project page now quotes the current release and is published with every release. That is now a
standing step in docs/DEPLOYMENT.md. The manual's header names the data release when every file matches the release
manifest by SHA-256, and otherwise says how many files differ (`build_manual.release_label`). No manifest system was
added.

**A02: two-way fixed effects.** The rules said an association that fades with county effects "holds between counties
... but not within counties over time". Chapter 6's own text says the year-effects slope mixes both, so the rules
contradicted it. *Decision:* the rules, questions, write-up, model sentence, the chapter 13 rule CHK-02 and the app's
PDF bullet now say that a fade is *consistent with* lasting differences between counties. They say that the data do
not establish an association within counties (the two-way interval is wider, because it uses only within-county
change), and they ask for both slopes to be reported.

**A03: endpoints are not bounds.** Confirmed with a toy example: endpoint completions (1,1) and (4,4) give a positive
slope, but 6 of the 16 completions give a negative one (tests/test_audit_semantics.py). *Decision:* the 1-case and
4-case settings are now called two *scenarios*. They bracket a rate or a mean of rates, not a slope or an index. The
"Robust" self-check now says "stable in those two scenarios, and no more".

**A04: imputation assumptions.** The model is sound: censored NB2 with data augmentation, proper multiple
imputation, and Rubin's rules with Barnard–Rubin degrees of freedom. *Decision:* chapter 10 now states three things.
The model's 2024 STI inputs are forecasts. Results are conditional on the model, and imputed values are not
independent evidence. The sampler uses two approximations (a grid for log α, a normal approximation for β). `nb_irls`
has no convergence flag; that is referred to its own session (`Prompt A04 - imputation convergence flag.md`).

**A05: forecast STI regressors.** *Decision:* the manual says a 2024 forecast STI value uses no HIV data but is not
independent of HIV, and that the 2024-inclusive standard errors ignore forecast error. It now quotes the 2008–2023
fit that every run already makes. For California, both samples give 10 of 24 designs excluding zero; the median slope
change is 0.004, at most 0.035.

**A06: multiplicity.** Overlap between designs makes "at least one" false alarm *less* likely than independence
suggests, but "many" *more* likely. A count of 10 of 24 is therefore not a test. *Decision (option b):* the manual
says so, gives the bound valid under any overlap (P(10 or more) ≤ 0.05 × 24 / 10 = 12%), and reports Holm's
correction over the designs (1 of 10 remains). The Holm count is reported beside the results; it is not a new default.

**A07: funnel plot.** The benchmark of 5% × 46 = 2.3 ignores whole-number counts and the fact that CDC shows a count
only when it is 0 or at least 5. *Decision (option b):* the manual gives the selection-adjusted figure: about 4.4 of
the 46 published counties would lie outside by chance (`fig_start.chance_outside`; pooled rate taken as known, no
over-dispersion). 25 lie outside, 11 of them among the 15 counties of 500,000 or more people, which always publish.
The conclusion stands; the benchmark is corrected. A simulated funnel is deferred.

**A08: Moran's I comparisons.** POP-MI-04 inferred "mostly between the regions" from a contrast in significance, and
did not require I > 0. *Decision:* the rule now requires I > 0, names regions too small to test, and says "consistent
with ..., does not establish", because each region's test has little power. POP-MI-03 now says "no clear evidence
that". The chapter 9 write-up and Q-POP-08 are corrected to match.

**A09: published numerators, imputed denominators.** Confirmed by code trace. Los Angeles publishes every year, yet
its 2010 HIV-diagnoses index is 2.88, 2.79, 2.66 or 2.44 depending on the suppression setting, because the region's
base-year average includes suppressed counties. *Decision:* chapter 10 explains this, and for a never-suppressed
county the 4-case setting gives the *lowest* index. DATA-PRO-03, DATA-REG-02 and Q-DATA-12 are corrected.

**A10: denominator recovery.** *Decision:* chapter 3 now explains the order used when a year cannot supply its own
denominator: implied, then interpolated, then carried, then state share (`scripts/build_population.py`). It also
covers the rounding error and Alaska's missing 13+ denominator.

**A11: weighted rates and targets.** The funnel's pooled rate is total cases over total population, which is
correct. IDX-PERF-02 ("population weighting improved the prediction") compared skills scored on different targets.
*Decision:* it now says that the weighted skill is higher, that the two score different targets, and that the STI
index adds more when large counties count for more.

**A12: slope comparability.** Mostly addressed already (the worked conversion to rates, Q-IDX-61). *Decision:* one
sentence added: slopes from different regions are in different units, so compare them only after converting to
rates.

**A13: contributing counties.** *Decision:* the composition rules now say a jump "may come from" which counties are
counted, and ask the reader to compare the counties present in both years. The audit's proposed membership field is
an enhancement, deferred.

**A14: forecast winner versus benchmark.** *Decision:* done under A15. The winner is the best of the three penalised
models, and the naive forecast is a benchmark, not a candidate (D-24, D-45).

**A15: temporal leakage.** Not reproduced. A perturbation test multiplies Los Angeles's 2022–23 values by 10; every
earlier-origin forecast is unchanged (tests/test_audit_semantics.py). Only a population back-fill reaches back, and
it affects county-size bins only. *Decision:* the manual and Methods M3 now say that cross-validation runs over the
years before the origin, with whole years held out and folds not in time order. They also state the winner rule
(ties within 2% go to the fewest inputs) and that the winner's RMSE is the one that chose it, so it is slightly
optimistic.

**A16: forecast metrics.** The label "typical error" for exp(RMSE) − 1 was confirmed, in the manual and in the app's
verdict. *Decision:* it is now a rough factor on (1 + rate), not a percentage error, in the manual, in Methods M3 and
in the app (`stif/forecast.py`). Intervals are labelled nominal 95%, with observed held-out coverage reported (93% in
California). The point forecast exp(ẑ) − 1 is median-type. Whether to add a retransformation (smearing) correction
stays an open question (PROGRESS, question 9).

**A17: selected scoring sample.** *Decision:* chapter 8 states which county-years are scored. In California, 352 of
464 forecasts were scored: 107 were skipped because their values were suppressed, and 5 had no naive comparison. The
scored county-years are mostly larger counties (median population 247,660 against 40,657).

**A18: counts and terminology.** All four sub-items were confirmed. *Decision:*
- The 279 imputed county-years are now split by measure (233 diagnoses, 46 prevalence) wherever one measure was
  named.
- "First cases" becomes "the reported count became positive (1 to 4)".
- "Healthier" becomes "lower diagnosis counts than it had".
- DATA-REG-01's "more than half" becomes "at least half", matching its ≥ 0.5 test.

**A19: base-year example.** "The rest of the region's counties sit below 1" is false for California: Fresno, Kern,
Kings, Madera and Orange are above 1 in 2010. *Decision:* "the other counties' indexes average below 1 (some of them
can still be above 1)".

**A20: interval guarantees.** The "wider intervals" wording, the CR2 degrees of freedom (as low as 1.45 in R2) and
the coverage of CR2 with few clusters under multiple imputation need a dedicated review. *Decision:* referred to a
separate review (`Prompt A20 - inference review.md`). The manual's wording is unchanged until it reports.

**A21: four-check figure.** *Decision:* the manual now calls the count a tally of four *different* questions, not a
grade. The checks differ in strictness and are not independent, so read which checks a design passes. Its
"between-county" wording now follows A02.

**A22: hash versus reproducibility.** The chapter 12 caveat is good. The website said every run comes with R and
Python scripts that reproduce it without the app; in the default imputation mode the R script stops. *Decision:* the
website now says the Python script reproduces every run (it pools the bundled imputations rather than drawing new
ones), and the R script reproduces forecasts and the exclude or 1/2.5/4-case index runs. The R imputation path is
still open (PROGRESS, question 4).

## Still open from this audit

- A04: a convergence flag for `nb_irls` (separate session; prompt in audits/).
- A20: inference wording and the few-cluster CR2 df (separate review; prompt in audits/).
- Deferred enhancements, each needing its own approval: a simulated funnel (A07), a calibrated global test of the
  rejection count (A06), a county-membership field for regional indexes (A13), a smearing correction (A16), and the R
  imputation path (A22).

## Addendum 2026-12-17 (later): A20 settled, release 1.7.3 (D-80)

**A20, decided.** Phase A review (subagent trace, every number rerun under Opus):
- **"Wider" is not guaranteed.** Pooling widens a design's interval relative to the same design without the
  between-imputation variance, by 0-50%. It does not make imputation-heavy designs wider than others: the rank
  correlation of half-width with λ is −0.50.
- **R2's df of 1.47 comes from San Francisco**, which holds 71% of the region's within-year gonorrhea-index
  variation; dropping it gives df 8.0.
- **Pustejovsky & Tipton (2018) simulate no fewer than 15 clusters**, so the literature gives no evidence for R4's
  6 counties.

*Decision (Seth: "I approve your suggestions"):*
- The wording reports λ and df instead of promising wider or "honest" intervals.
- A table of df and λ sits beside Table 2 in the app, the PDF and Report Assets.
- A new rule, IDX-REG-12, flags df < 4 and names the dominant county.
- Methods M2's figure is corrected to 15–40%, and M6 says what CR2 does not promise.
- A design-based coverage simulation on the 24 California designs (`scripts/audit_cr2_coverage.py`) finds 93.5–99.9%
  coverage, conservative below df 4. It covers complete data and unweighted runs only.
- The Barnard–Rubin small-sample factor stays omitted (Seth: no).

**Correction to D-79 (A02).** Round two said the two-way interval "is wider" because it uses only within-county
change. In California it is wider in only 8 of 24 designs. The sentence is withdrawn: the manual and the PDF now say
the two-way interval can be wider or narrower, and ask for both to be compared and reported.

**Manual page 17**, *Audit findings and decisions*, now lists every finding with its decision, the chapter, the record
and the sources the audit cited. It also asks readers with questions to contact Seth.

**A04 (convergence flag).** Phase A trace in progress; see the next addendum.

## Addendum 2026-12-17 (later still): A04 convergence (D-81)

Seth approved option 1: a convergence and separation check on every imputation model, with failures shown in the app
and the PDF, and a plain-words stop when a model has no finite fit. It changes no number. For option 2, he asked for
the exact mechanism and a global fix that holds for any region assignment. See *A04 mechanism and fix 12-17-26*.
That document finds:
- separation: a year in which every county of the region is a published zero;
- Fisher-scoring cycles at large dispersion.

It recommends dropping separated zeros, a Newton fallback, and optionally a positives-based rule for year effects.
That recommendation is pending Seth's decision.

**A04 settled (D-82, release 1.7.4).** Seth: "Implement E1,2,3. Hold option 1 and release it with the fix." The
release has the following parts:
- **Checks:** every imputation model is checked (D-81).
- **Separation:** published zeros that only a zero rate fits are left out.
- **Convergence:** a fit that Fisher scoring does not converge is redone by Newton's method with step-halving.
- **Year effects:** they need at least as many positive county-years as parameters.
- **Reporting:** the app and the PDF name every adjusted model.
- **Hashes:** runs the fix does not touch, all of California included, keep their numbers and hashes.

Minnesota's default run, which crashed, now completes.


**Residual notes R01–R06 settled (D-83, release 1.7.5).** The auditor's six notes on the summary all held when
checked; Seth: "Fix and release." All are wording and labels: M2's bracketing, linearity and congeniality claims
(R01–R03), the dependence ordering in D-78 and the manual (R04), the λ label (R05) and the README's reproduction
claims (R06). A new test confirms the pooling order. No number or configuration hash changes. Details in the
residual-notes file.
