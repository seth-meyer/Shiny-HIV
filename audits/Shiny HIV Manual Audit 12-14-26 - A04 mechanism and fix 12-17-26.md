# Audit A04: why imputation models fail, and a global fix (2026-12-17)

Seth (2026-12-17): "Approve 1. For 2, I want to understand the exact mechanism of failure and how to catch it for
every state. Defaults aren't good enough when the regions are customizable. Examine minnesota to understand the
conditions of failure and recommend a global fix."

Option 1 (the convergence flag) is implemented as D-81 and is not yet committed; it leaves every number unchanged.
This note covers option 2: the mechanism and the fix. Nothing below is implemented in `stif/`. The scratch harness
is in the session scratchpad (`mn/`).

## 1. Minnesota

The failing model is MN R1, HIV diagnoses, in the default configuration: base year 2019 and four k-means regions.
- **The data.** 17 counties, 14 of them fitted (3 are only published zeros and are left out, as the code already
  does). Not one county-year has a published positive count: 165 published zeros and 73 suppressed. In 2008, all 14
  fitted counties are published zeros.
- **Why that matters.** A suppressed count is always 1–4, so in the completed data a row is positive exactly where it
  is suppressed. 2008 is the reference year. Move every county effect down by t and every later year effect up by
  t. That changes only the 2008 rows, where μ → 0 and the likelihood of a zero rises towards 1. The likelihood
  increases without bound along this direction: this is **separation**, and the maximum likelihood estimate does not
  exist.
- **What the code does with it.**
  1. The IRLS walks along that direction until η reaches the e^−30 clip. After 100 iterations, the county effects are
     near −40 and the year effects near +30, and it is still moving.
  2. Z′WZ has an eigenvalue of 3·10⁻¹⁵ against a largest of 419 (condition 10¹⁷). The Cox–Reid term −½ log det
     Z′WZ is therefore rounding noise.
  3. At one fine-grid node that eigenvalue comes out ≤ 0. l_CR is then NaN at every node, α\* is NaN, and `lstsq`
     raises "SVD did not converge".
- **A flat prior does not rescue it.** The posterior along the separating direction is improper.

## 2. Two separate failure mechanisms

**(a) Separation** (13 of 320 default models; all HIV diagnoses):

| Model | Separated years |
|---|---|
| MN R1 | 2008 |
| MT R2 | 2008, 2009, 2011, 2016, 2018, 2021 |
| MT R4 | 2014 |
| WY R2 | 2014, 2015 |
| OR R3 | 2016 |
| UT R3 | 2009, 2016, 2020 |
| ID R1 | 2013 |
| MI R1 | 2009 |
| ND R1 | 2008, 2010 |
| NE R1 | 2011, 2015 |
| NE R2 | 2009, 2013, 2015, 2023 |
| SD R1 | 2009 |
| SD R2 | 2008, 2010, 2011, 2018 |

- **Condition.** With year effects, a model is separated exactly when some year has every fitted county at a
  published zero. This held in all 13 default cases and all 93 random-assignment cases. With a linear trend, a zero
  year does not separate the model (124 cases); the linear programme still found one degenerate case, a one-county
  region.
- **Symptoms vary.** Depending on how far the IRLS walks and where rounding lands, separation shows up as:
  - a crash (MN R1);
  - fits that never converge, with covariances whose eigenvalues reach −10⁷ (MT R2, ND R1, SD R2);
  - occasional non-convergence (ID R1, MI R1, NE R1, SD R1, UT R3, WY R2, NE R2);
  - fits that *report* convergence because they stall at the clip (MT R4, OR R3).

  A convergence flag alone misses the last group. The separation check catches every case.

**(b) Fisher-scoring cycles at large dispersion.** This explains the four non-converging models without separation:
KS R2, MT R3, ND R2 and OK R1.
- **Why it happens.** The IRLS uses the expected information. For NB2 with a log link, a row's observed information
  is larger by the factor (1 + αy)/(1 + αμ). At α between about 1.4 and 11, with small μ and y = 1–4, that factor
  reaches about 17, so the steps are badly mis-scaled.
- **What it looks like.** Campbell County, SD (12 published zeros, 1 suppressed, α = 8.1) falls into an exact
  2-cycle: the county effect alternates between −9.45 and −10.77, and the log-likelihood drops on every other step.
- **Why Newton fixes it.** The NB2 log-likelihood is strictly concave in β, so Newton's method with step-halving
  (observed information) converges.

## 3. With customizable regions

The same check ran on 480 random assignments: 2–6 regions, two seeds each, in every state with data. That gave
3,210 models, of which 94 (2.9%) were separated. The rate depends on region size and the number of regions:

| Group | Separated |
|---|---|
| Models with 4–6 fitted counties | 12% |
| Models with 7–10 fitted counties | 7% |
| Models with more than 20 fitted counties | 0.1% |
| 2 regions | 1.5% |
| 6 regions | 4.2% |

- 93 of the 94 are HIV diagnoses.
- In 13 of the 48 states, at least one assignment produced separation.

Defaults are therefore not enough, as you said: the check has to run on every model the user builds. It is a linear
programme that takes milliseconds.

## 4. Recommended global fix (approved 2026-12-17: "Implement E1,2,3"; D-82, release 1.7.4)

**E1. Drop separated published zeros before the fit.**
- This generalises the rule the code already has for counties that are only published zeros.
- *Why it is exact.* A separated row's fitted mean is 0 in the limit, and the estimates of everything the data
  identify are unchanged by dropping it (Santos Silva & Tenreyro 2010; Correia, Guimarães & Zylkin 2021).
- *Why the imputations are unaffected.* A suppressed row is never separated, and its linear predictor does not move
  along a separating direction. So the imputations depend only on what the data identify.

**E2. Newton steps with step-halving, as a fallback only.**
- When Fisher scoring has not converged after 100 iterations, the fit restarts from the same start with the observed
  information and halves any step that lowers the log-likelihood.
- The fixed point is the same.
- The covariance stays the expected-information (Z′WZ)⁺, as D-76 specifies.

**E3 (optional). Count positive county-years, not rows, when choosing year effects.**
- Today the rule uses year effects when rows ≥ 3 × parameters, counting published zeros. E3 would use them only when
  positive (published or suppressed) county-years ≥ the number of parameters, and otherwise a linear trend.
- It switches 4 default models (MT R2, NE R2, SD R2, UT R3; none in California) and 35 of 2,785 random ones.

**Results:**

| Test | Current code | E1 + E2 |
|---|---|---|
| 17 affected default models (13 separated, 4 cycling) | 1 crash; 2,062 unconverged final fits; 431 indefinite covariances | No crash; 0 unconverged fits (draw and grid); 0 indefinite covariances |
| 533 models of the 59 separated random assignments | 1 crash; 97 models with unconverged fits (19,549 fits); 18 with indefinite covariances | 0 crashes; 0 indefinite covariances; 1 model with unconverged fits |
| California, all 7 models | — | Bit-identical draws |

The one remaining model is SD, 6 random regions, R2:
- 6 counties, 9 years, 9 positive county-years against 17 parameters.
- α is pinned at the prior's upper bound, and 114 of 400 fits fail to converge.
- With E3's linear trend it gives 0 of 400 unconverged and α = 2.6.
- E1 + E2 + E3 together have **not** yet been rerun over the whole stress set; that would be part of the
  implementation.

**Hashes (D-56 rule).**
- Every run that converges and has no separation today is unchanged by construction: E1 drops nothing, E2 never
  triggers and E3 does not switch. This covers all of California, so the manual's numbers and configuration hashes
  stay.
- A run whose numbers change gets a hashed record key saying what was applied (separated rows dropped, Newton
  fallback, trend), so it gets a new hash and its record says why.

**Backstop.** The D-81 checks stay in place. Any model that still fails is named in the app and the PDF, and a model
with no finite fit stops the run with a plain message.

## 5. Verified (2026-12-17, the released code)

every state's default regions (48 states, 320 models): no run stops, 0 of 128,000 final fits and no grid fit
  unconverged, no indefinite covariance (before: Minnesota crashed, 2,062 final fits unconverged in 14 models, 431
  indefinite covariances); 9 models leave out 125 separated zeros, 4 switch to a trend (MT R2, NE R2, SD R2, UT R3),
  44 use the Newton fallback, mostly on the dispersion grid, where Fisher scoring had silently stopped unconverged
  in 46 models. So 19 of 48 default configurations get a new hash; California and 28 others keep theirs. The 59
  random assignments that produced separation (13 states, 533 models): no run stops and nothing unconverged (before:
  1 crash, 19,549 unconverged final fits); all 59 are adjusted. Minnesota end to end: runs, no warning, its record
  lists the adjustments.

## Sources

- Santos Silva, J. M. C., and S. Tenreyro (2010), "On the existence of the maximum likelihood estimates in Poisson
  regression", *Economics Letters* 107(2), 310–312.
- Correia, S., P. Guimarães, and T. Zylkin (2026), "Verifying the existence of maximum likelihood estimates for
  generalized linear models", *Econometric Reviews* 45(9), 1270–1305, doi:10.1080/07474938.2026.2673989
  (arXiv:1903.01633, 2019).
- Marschner, I. C. (2011), "glm2: Fitting generalized linear models with convergence problems", *The R Journal* 3(2),
  12–15 (step-halving when the deviance rises).

Checked 2026-12-17 against Crossref, arXiv and The R Journal: Santos Silva & Tenreyro
doi:10.1016/j.econlet.2010.02.020; Marschner doi:10.32614/RJ-2011-012 (end page 15 from a secondary Crossref record).
