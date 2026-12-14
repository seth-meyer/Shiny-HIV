# Shiny-HIV — Independent methodological and documentation audit

**Prepared for:** Seth Meyer, project owner; Claude, independent reviewer and prospective implementer  
**Auditor:** ChatGPT  
**Date:** 2026-12-14  
**Status:** Findings submitted for review. No changes authorized or performed.  
**Scope:** Public user manual, project landing page, worked California examples, and interpretation-rule templates. This is not an independent reproduction of the numerical results or a certification of the application.

## 1. Instructions for the reviewer and implementer

The auditor and implementer have different responsibilities. The purpose of this document is to give Claude a falsifiable set of findings, not a mandate to agree with ChatGPT or to rewrite the manual wholesale. Seth retains authority over methodological choices and release decisions.

**No citation, no implementation. No owner approval, no implementation.** A citation must actually support the proposed claim or change; an unrelated paper, a citation to the current manual alone for a disputed statistical proposition, or an unverified AI-generated reference is insufficient. The original source, a relevant equation or section, and the connection to the specific correction must be recorded. For elementary mathematical or editorial corrections, the explicit derivation or directly conflicting primary project evidence is part of the justification; a general methodological citation is supplied where appropriate. Do not manufacture a literature citation for project-specific arithmetic or software behavior.

### Phase A — Review only

1. Locate the current authoritative source files (including the manual generator, source rule tables, methods documentation, and cached runs), record branch, commit, working-tree status and data fingerprint. Do not edit anything yet. Use the public manual as evidence of published wording, not as proof of actual code behavior.
2. For each finding, reproduce or refute the evidence at the current commit; record exact file, line, rule ID, and output. Verify every cited source independently. Where only an abstract or publisher record was available to the auditor, inspect the full paper as necessary before accepting a nontrivial methodological claim.
3. Classify each finding as **confirmed**, **partially confirmed**, **not reproduced/already fixed**, **rejected with reasons**, or **deferred pending evidence**. Distinguish documentation error, software defect, methodological choice, and proposed enhancement.
4. Return a review report to Seth including the statistical reasoning, the strongest counterargument, what the citation actually establishes, a proposed minimal change, alternative remedies where appropriate, expected scope and tests. Disagreement is encouraged when supported by evidence. Do not treat the prior California results as a target to preserve or a target to overturn.
5. Obtain explicit approval by finding ID before Phase B. An approved wording correction is not approval to change an estimator, default, sample, or published result.

### Phase B — Only approved work

Make the smallest approved source-of-truth change, regenerate dependent pages/notebook/rule registry where appropriate, and test the affected outputs. Preserve pre-change artifacts, record the diff and test evidence, and disclose any changed empirical results or configuration hashes. If a proposed correction expands into a model redesign, stop and seek separate approval. Do not silently edit generated HTML in place if a generator owns it. Do not push or publish without the owner's separate authorization.

## 2. Evidence and audit boundaries

### Public primary project evidence

The links below are the public pages examined or rechecked on December 14, 2026. Chapter references throughout the report point to these pages and searchable section headings/rule IDs. Page line numbers from the browser are not stable source-code line numbers.

| ID | Published source |
|---|---|
| P0 | [Project landing page](https://seth-meyer.github.io/projects/shiny-hiv.html) |
| P1 | [Manual front matter and contents](https://01a2413a-a7b3-ea15-1ba2-c448fbbb2f87.share.connect.posit.cloud/) |
| P3 | [Chapter 3 — Surveillance data primer](https://01a2413a-a7b3-ea15-1ba2-c448fbbb2f87.share.connect.posit.cloud/03-a-primer-reading-county-hiv-and-sti.html) |
| P5 | [Chapter 5 — Index construction and trends](https://01a2413a-a7b3-ea15-1ba2-c448fbbb2f87.share.connect.posit.cloud/05-sti-index-i-regions-the-index-and-its-trends.html) |
| P6 | [Chapter 6 — Association regressions](https://01a2413a-a7b3-ea15-1ba2-c448fbbb2f87.share.connect.posit.cloud/06-sti-index-ii-do-hiv-and-sti-indexes-move.html) |
| P7 | [Chapter 7 — Index performance](https://01a2413a-a7b3-ea15-1ba2-c448fbbb2f87.share.connect.posit.cloud/07-sti-index-iii-yearly-models-the-prediction.html) |
| P8 | [Chapter 8 — Forecasts](https://01a2413a-a7b3-ea15-1ba2-c448fbbb2f87.share.connect.posit.cloud/08-forecasts.html) |
| P10 | [Chapter 10 — Data and suppression](https://01a2413a-a7b3-ea15-1ba2-c448fbbb2f87.share.connect.posit.cloud/10-data-suppression.html) |
| P12 | [Chapter 12 — Reports and reproducibility](https://01a2413a-a7b3-ea15-1ba2-c448fbbb2f87.share.connect.posit.cloud/12-reports-and-reproducibility.html) |
| P13 | [Chapter 13 — Interpretation checklist](https://01a2413a-a7b3-ea15-1ba2-c448fbbb2f87.share.connect.posit.cloud/13-putting-it-together-an-interpretation.html) |
| P14 | [Chapter 14 — Interpretation rules](https://01a2413a-a7b3-ea15-1ba2-c448fbbb2f87.share.connect.posit.cloud/14-reading-results-correctly-every-interpretation.html) |

**Limits.** The auditor did not run the app, inspect the authoritative local repository, reproduce the estimators, retrieve raw counts, or verify all generated artifacts. Chapter 4 was inaccessible during the original audit. The linked methodological references were researched through public publisher records, abstracts, authoritative documentation and available text; this is not a representation that every article was read in full. All code-path questions below are conditional until tested. No new methodology is represented as already implemented. The document uses English as the working language for the implementation handoff.

**Correction to the original chat audit:** On rechecking, P1 identifies manual version 1.7.0, built December 13, and the four hashes `1b5fb1097a49`, `8e88dba5717e`, `4d52e36ee18e`, `1482a1fa8a0e`. The later chapters agree where checked. The earlier claim of a currently mixed manual front matter is withdrawn; cached or changed public responses may explain it. P0 still identifies version 1.6.0, so the narrower cross-publication discrepancy remains. The original audit also overstated the implication of an unsuppressed sample and the strength of the two-point slope example; this report uses a stronger counterexample and explicitly conditions every bound on denominator validity.

### Finding register (initial auditor assessment, not final adjudication)

| ID | Finding | Type | Priority | Initial status |
|---|---|---|---|---|
| A01 | Release and provenance consistency | Documentation | High | Narrowed; recheck live release |
| A02 | TWFE significance and estimands | Statistical interpretation | High | Published wording confirmed |
| A03 | Uniform endpoints are not estimator bounds | Mathematical | High | Contradictory wording confirmed |
| A04 | Imputation assumptions and circular evidential reading | Methodological clarification | High | Model description confirmed; adequacy untested |
| A05 | Forecasted STI regressors and inference | Methodological clarification | High | Limitation explicitly acknowledged |
| A06 | Multiplicity and rejection-count interpretation | Statistical interpretation | High | Independence overstatement confirmed |
| A07 | Funnel plot conditioned on publication | Statistical interpretation | High | Published wording confirmed; calibration untested |
| A08 | Spatial significance comparisons | Statistical interpretation | High | Rule confirmed |
| A09 | Unsuppressed numerators, imputed denominators | Mathematical | High | Rule confirmed; implementation conditional |
| A10 | Rate denominator recovery | Documentation | High | Gap in primer; code untested |
| A11 | Weighted rates and target populations | Documentation | Medium | Clarification proposed |
| A12 | Base-year rescaling and slope comparability | Documentation | Medium | Clarification proposed |
| A13 | Changing contributing counties | Documentation / enhancement | Medium | Existing proposed rule; revise its logic |
| A14 | Forecast winner versus benchmark | Documentation | Medium | Published wording confirmed |
| A15 | Temporal leakage and nested validation | Verification only | High | Not established |
| A16 | Forecast metrics and coverage | Statistical interpretation | Medium | Log-scale issue confirmed; calibration untested |
| A17 | Selected forecast-scoring sample | Documentation | Medium | Selection acknowledged; scope clarification |
| A18 | Suppressed counts and diagnosis terminology | Editorial / arithmetic | Medium | Published wording confirmed |
| A19 | Base-year worked example | Mathematical wording | Low | Generalization confirmed; actual county values untested |
| A20 | CR2 and imputation interval guarantees | Statistical interpretation | Medium | Verify all occurrences |
| A21 | Composite four-check teaching figure | Interpretation | Medium | Figure confirmed; clarification proposed |
| A22 | Hash identifier versus reproducibility | Documentation | Medium | Chapter caveat already present; external copy review |

All entries await owner approval. High priority means review before publication or automated interpretation; it does not mean that an unverified software defect exists.

---

## 3. Findings and proposed corrections

### A01 — Synchronize release provenance without conflating distinct releases

**Evidence:** P0, Data, versions and citation; P1, first line and California configuration block; P12 and P13. The website lists app 1.6.0 and dataset `shiny-hiv` v1.0.0; the manual identifies app 1.7.0 and a local data folder. P1's current hashes are internally consistent where rechecked. Different app, data and manual versions can legitimately coexist, but the user must know which executable and data produced the worked examples. The live app's deployed version was not independently verified.

**Proposed correction:** Distinguish deployed app version, manual source version, worked-example app commit, data-release identifier/content fingerprints, and cache build timestamp. Where the website intentionally documents a different deployment, label the distinction instead of forcing identical version strings. Generate shared metadata from a manifest when appropriate; do not invent a published data version for a local build.

**Support:** National Academies of Sciences, Engineering, and Medicine (2019), *Reproducibility and Replicability in Science*, [Summary and definitions](https://www.nationalacademies.org/read/25303/chapter/3), doi: [10.17226/25303](https://doi.org/10.17226/25303). Reproducibility requires identifying inputs, computation and conditions; the project pages establish the actual discrepancy. The manifest is an engineering recommendation, not a requirement of the report.

**Acceptance:** Verify exact live version and deployment dates; produce a cross-publication table of provenance fields and their source. Validate against cached record values. Keep the archived November configuration separate from the December rerun. If differences are intentional and clearly identified, close the finding without forced synchronization.

### A02 — County/year fixed effects do not prove absence of a within-county association

**Evidence:** P6, Two-way fixed effects, `IDX-TWFE-01`, `IDX-TWFE-02`, `IDX-TWFE-03`, `Q-IDX-11`, `Q-IDX-65`; P13–P14. The manual's rules sometimes infer a between-only or within-only relationship from differing zero-exclusion classifications. The worked comparison reports 10 of 24 year-FE intervals excluding zero and none for the TWFE specification. These are reported figures, not independently reproduced results.

**Reasoning:** Let D be the year-indicator matrix and C the county-indicator matrix. With fixed observations and positive weights W, the Frisch–Waugh–Lovell theorem gives the coefficient after residualizing both x and y against the respective fixed effects:

$$\hat\beta_Z=(x'M_Z'WM_Zx)^{-1}x'M_Z'WM_Zy,$$

where $M_Z=I-Z(Z'WZ)^+Z'W$. Compare $Z=D$ and $Z=[D,C]$. Year FE alone generally leave both persistent cross-sectional differences and within-county variation. They do not isolate a pure between estimator; TWFE remove time-invariant county differences and common year effects. The change in point estimate can reflect composition, weighting, heterogeneity, reduced signal or measurement error, and the change in significance also reflects precision. Overlapping or nonoverlapping individual intervals are not a general test of coefficient equality.

The attenuation is meaningful descriptive evidence but not definitive proof of no within-county association. Measurement error is a possible explanation, not an established feature of these data. If the goal is to establish a practically negligible within effect, prespecify a substantively meaningful equivalence margin and use appropriate inference rather than treating failure to reject zero as equivalence.

**Proposed correction:** State the two estimated coefficients, confidence intervals, and sample. Describe the observed attenuation as consistent with a large contribution from persistent county differences. For `IDX-TWFE-02`, e.g., "The year-effects estimate is distinguishable from zero at the stated level; the county-and-year-effects estimate is not. The data do not establish a within-county association under this specification." Apply symmetric reasoning to rule 03 and the sign-flip rule; do not call a sign flip definitive if uncertain. Verify same-sample estimates before comparing. No estimator change requested.

**Support:**

- Lovell, M. C. (1963), Seasonal Adjustment of Economic Time Series and Multiple Regression Analysis, *JASA* 58, 993–1010, [doi:10.1080/01621459.1963.10480682](https://doi.org/10.1080/01621459.1963.10480682): residualization/partial regression, with the weighted identity above derived by premultiplication by $W^{1/2}$.
- Gelman, A. & Stern, H. (2006), The Difference Between “Significant” and “Not Significant” is not Itself Statistically Significant, *The American Statistician* 60, 328–331, [doi:10.1198/000313006X152649](https://doi.org/10.1198/000313006X152649): different significance classifications are not themselves evidence of a difference.
- Altman, D. G. & Bland, J. M. (1995), Absence of evidence is not evidence of absence, *BMJ* 311, 485, [doi:10.1136/bmj.311.7003.485](https://doi.org/10.1136/bmj.311.7003.485).
- Griliches, Z. & Hausman, J. A. (1986), Errors in variables in panel data, *Journal of Econometrics* 31, 93–118, [doi:10.1016/0304-4076(86)90058-8](https://doi.org/10.1016/0304-4076(86)90058-8): within transformations can magnify the relative importance of measurement error.

**Acceptance:** Reproduce reported slopes and intervals; compare N, counties, years, weights and imputation rules. Construct a case where slopes are similar but one interval crosses zero, and a case with an imprecise sign flip. Rules and model sentences must not report a demonstrated difference or absence. Optional formal comparison or equivalence analysis needs separate approval and justification.

### A03 — Uniform endpoint scenarios do not bound regression coefficients or conclusions

**Evidence:** P10, early discussion and the suppression-toggle self-check properly qualify the two extreme scenarios. The final self-check, question 2, instead asserts that no admissible hidden count can overturn a conclusion surviving both. That universal statement is false for general estimators.

**Counterexample (fixed equal population, rates proportional to counts):** Two suppressed observations and two observed positive counts. Take x = (0,1,2,3); the observed counts at x=1 and x=2 are fixed at 5 and 6 respectively (consistent with the stated small-count publication rule). The hidden counts at x=0 and x=3 are a,b in {1,2,3,4}. With an intercept, the OLS slope is

$$\hat\beta=\frac{\sum(x_i-1.5)y_i}{\sum(x_i-1.5)^2}=\frac{0.5+1.5(b-a)}{5}.$$

| Completion | a | b | Slope |
|---|---:|---:|---:|
| All lower | 1 | 1 | +0.1 |
| All upper | 4 | 4 | +0.1 |
| Mixed | 4 | 1 | -0.8 |
| Mixed | 1 | 4 | +1.0 |

Thus even the sign can reverse despite both uniform endpoints yielding a positive association. This is not a claim that any particular Shiny-HIV regression does reverse.

**General result:** For a single coefficient with fixed design and fixed positive weights, write the residualized regressor as z. Then $\hat\beta=\sum_i w_i z_i y_i / \sum_i w_i z_i^2$. For a suppressed outcome rate $y_i=100000 c_i/N_i$ with fixed positive N, the coefficient is affine in each hidden count. The minimizer uses the lower endpoint where the coefficient multiplying c is positive, and the upper endpoint where it is negative; the maximizer reverses those assignments. The result does not immediately apply if the regressor, normalizing denominator, sample or weights change with completion. Even true coefficient bounds would not automatically bound p-values or skill. For m hidden cells, two uniform completions explore just two of $4^m$ assignments (before imposing any cross-cell constraints).

**Proposed correction:** Retain rate bounds and fixed nonnegative-weight mean bounds conditional on valid fixed denominators, identical membership and known count ranges. Call the two settings *uniform-endpoint sensitivity scenarios* when interpreting derived statistics. Say that stability under them is informative about these two scenarios only; do not assign a probability of robustness without a model. Do not claim exclusion is a bound or that the midpoint is an actual integer count. No demand to compute sharp identified sets; that would be separate research.

**Support:** Lovell (1963), [doi:10.1080/01621459.1963.10480682](https://doi.org/10.1080/01621459.1963.10480682), supports the partial regression identity; the counterexample and affine optimization above prove the specific claim. The distinction between admissible completions and a valid identified bound is also consistent with partial-identification reasoning; no additional theorem is necessary for this elementary counterexample.

**Acceptance:** Independently enumerate all 16 completions in the toy example; verify the four values above. Search all manual and automatic-rule texts for universal lower/upper robustness claims. Positive fixed-weight means must still be described correctly. If actual normalized index bounds are proposed, provide a separate derivation and verify across imputation draws and zero-base cases.

### A04 — Imputation with STI covariates requires transparent conditional interpretation

**Evidence:** P10, imputation draws, technical note and worked sentence. The manual describes a negative binomial model with county and year effects and regional STI indexes, 50 draws constrained to the small-count range, and pooling via Rubin's rules. The exact likelihood, parameter-draw procedure, fallback behavior, and relation of regional STI predictors to the substantive regressors were not independently checked.

**Reasoning:** If the exact release rule is suppression of counts 1–4, the interval is informative about the latent outcome, not ordinary missing-at-random outcome missingness. Under a count model with probability mass f, a suppressed contribution to a coarsened-data likelihood is $\sum_{k=1}^4 f(k\mid X,\theta)$. A draw conditional on suppression has mass $f(k\mid X,\theta)/\sum_{j=1}^4 f(j\mid X,\theta)$ for k=1,…,4. If fitting only on visible counts, the fitted sample is selected by the outcome; ignoring this may distort parameters. A model may account for this in other defensible ways. Do not assume the app uses the naive likelihood.

Including analysis predictors in an imputation model is often appropriate; omission can attenuate a real association. It is not, by itself, circular reasoning or data leakage. Nonetheless, imputed outcome values conditioned on STI predictors are not independent empirical validation of the STI–HIV relationship. Rubin pooling uses $\bar Q=M^{-1}\sum Q_m$, $\bar U=M^{-1}\sum U_m$, $B=(M-1)^{-1}\sum(Q_m-\bar Q)^2$, and $T=\bar U+(1+1/M)B$ under appropriate conditions. Pooling does not repair a misspecified imputation model or automatically ensure nominal coverage when the models are uncongenial.

**Proposed correction:** Document the count likelihood and suppression conditioning, treatment of completely unavailable cells, parameter uncertainty, fallback and convergence, base-index recomputation, and substantive-model compatibility. Label the conclusions conditional on the imputation model. Consider a secondary sensitivity run without STI predictors, plus the published-only and endpoint scenarios; the no-STI specification is a deliberately different imputation assumption, not an inherently more valid analysis, and published-only results are selected. Do not change the default or refit models without approval.

**Support:**

- Rubin, D. B. (1976), Inference and missing data, *Biometrika* 63, 581–592, [doi:10.1093/biomet/63.3.581](https://doi.org/10.1093/biomet/63.3.581): conditions under which missingness may be ignored.
- White, I. R., Royston, P. & Wood, A. M. (2011), Multiple imputation using chained equations: Issues and guidance for practice, *Statistics in Medicine* 30, 377–399, [doi:10.1002/sim.4067](https://doi.org/10.1002/sim.4067): imputation-model specification, inclusion of relevant predictors and checking. This paper is general guidance, not validation of the particular negative binomial model.
- Meng, X.-L. (1994), Multiple-Imputation Inferences with Uncongenial Sources of Input, *Statistical Science* 9, 538–558, [doi:10.1214/ss/1177010269](https://doi.org/10.1214/ss/1177010269): conditions and problems of uncongenial inference. DOI and article should be checked in full by Claude before acceptance.

**Acceptance:** Trace fitting rows and conditional likelihood, check all draws are legal integer counts, confirm whether model parameters vary across imputations and pooling includes between-imputation variance, and inspect the handling of fully unreported counties. Provide a diagram of the information flow. If sensitivity runs are approved, hold configuration fixed otherwise and report all results without selecting the favorable one.

### A05 — Forecasted STI values in association regressions are generated covariates

**Evidence:** P5, 2024 STI forecast models, technical note acknowledges regression standard errors ignore forecast error. P1/P6/P13 should communicate this consistently when reporting 2008–2024 inference.

**Reasoning:** For the extended analysis, $x_{it}^{*}=x_{it}$ through 2023 and $x_{i,2024}^{*}=\hat x_{i,2024}$. A regression on x* conditional on fitted inputs has a different inferential target from a regression using the unobserved true 2024 x. The uncertainty of fitted forecasting parameters and future realization errors may affect inference, particularly if shared across counties. CR2 addresses clustered second-stage errors under its assumptions, not all first-stage uncertainty automatically. The direction and size of bias or variance error is not determined without further assumptions; there is no universal attenuation or guaranteed understatement of standard errors. The mere exclusion of HIV from the forecasting model does not imply predicted STI is statistically independent of HIV.

**Proposed correction:** Place the caveat next to reported coefficients/intervals and model sentences, not only in a technical note. Identify exactly which panels include predicted inputs. Recommend an observed-STI-window (2008–2023) comparison, labeling 2024-inclusive results as conditional on forecast inputs. The original auditor recommended making the observed window primary; that is a scientific-design choice for Seth, not an automatic correction. Changing the default sample or using joint bootstrap/forecast simulation requires separate approval and a validated method for uncertainty propagation.

**Support:** Murphy, K. M. & Topel, R. H. (1985), Estimation and Inference in Two-Step Econometric Models, *JBES* 3, 370–379, [doi:10.1080/07350015.1985.10509471](https://doi.org/10.1080/07350015.1985.10509471): two-step estimation and generated-regressor uncertainty; their specific analytic correction is not automatically valid for model-selected penalized forecasts or prediction error. Pustejovsky & Tipton (2018), [doi:10.1080/07350015.2016.1247004](https://doi.org/10.1080/07350015.2016.1247004): scope of small-sample cluster-robust inference.

**Acceptance:** Verify year filters, whether the STI forecasts also enter imputation, and which standard errors condition on fitted values. Toggle 2024 on/off and compare sample/results if approved. Every 2024-inclusive inferential sentence should communicate the limitation; no claim that uncertainty has been propagated unless tests establish it.

### A06 — Multiplicity: expected rejections are not a calibrated global test

**Evidence:** P3 §3.7, P6, P13 teaching figure and `CHK-01`, P14. The manual describes 24 overlapping designs and an independent-tests illustration; the claim that independence necessarily exaggerates the problem is not warranted by overlap alone.

**Reasoning:** Under a global null with valid size-0.05 tests, $V=\sum I(p_j<0.05)$ has $E[V]\le 24(0.05)=1.2$ (equality for exact marginal sizes). No independence is required for the expectation. But the distribution of V depends on the joint null distribution. Under independence $P(V\ge1)=1-0.95^{24}\approx0.708$. With identical rejection events it is 0.05; if events collectively cover the sample space it can be 1. More rejections than expected is descriptively suggestive, not an independently calibrated global p-value. For arbitrary dependence, Markov gives $P(V\ge10)\le1.2/10=0.12$; this bound illustrates why the expectation alone does not establish a 5% global rejection. The appropriate inferential family may extend beyond 24 if multiple states/configurations are searched.

**Proposed correction:** Preserve the interactive curve as an independence illustration without claiming it is an upper bound. Report all designs and the family definition; do not present ten rejections as proof chance cannot explain them. Optional Holm familywise adjustment is valid under arbitrary dependence for individually valid p-values. If FDR is desired, justify BH dependence conditions or use a procedure appropriate for arbitrary dependence (e.g., Benjamini–Yekutieli). Do not add an adjustment by default without the owner's choice of family and error criterion.

**Support:** Holm, S. (1979), A Simple Sequentially Rejective Multiple Test Procedure, *Scandinavian Journal of Statistics* 6, 65–70, [JSTOR 4615733](https://www.jstor.org/stable/4615733); Benjamini, Y. & Yekutieli, D. (2001), The control of the false discovery rate in multiple testing under dependency, *Annals of Statistics* 29, 1165–1188, [authors' paper](https://www.math.tau.ac.il/~ybenja/MyPapers/benjamini_yekutieli_ANNSTAT2001.pdf); Wasserstein, R. L. & Lazar, N. A. (2016), The ASA Statement on p-Values: Context, Process, and Purpose, [doi:10.1080/00031305.2016.1154108](https://doi.org/10.1080/00031305.2016.1154108). The expectation and illustrative bounds follow by elementary probability.

**Acceptance:** Test identical, independent and mutually exclusive rejection indicators. Inspect captions, FAQ and summary rules for global-test implications. If adjusted results are approved, verify raw and adjusted p-values and report the family explicitly; never infer adjustment from counts of nominal intervals alone.

### A07 — Published-only funnel plot is not an unconditionally calibrated Poisson diagnostic

**Evidence:** P3 §3.5. It shows 46 counties with published 2024 HIV diagnosis rates and reports 25 outside approximate 95% Poisson limits. It explicitly notes that suppressed counties are not plotted, yet compares 25 with 2.3 expected outside and interprets the excess as evidence beyond chance. The nominal benchmark is the issue, not the pedagogical visualization itself.

**Reasoning:** Under the stated release mechanism, assume $Y_i\sim\mathrm{Poisson}(\mu_i)$ with $\mu_i=N_i\lambda$ and a published observation when $S_i=1\{Y_i=0\text{ or }Y_i\ge5\}$. For a fixed null rate, the distribution conditional on visibility is

$$P(Y_i=k\mid S_i=1)=\frac{P(Y_i=k)1\{k=0\text{ or }k\ge5\}}{P(Y_i=0)+P(Y_i\ge5)}.$$

If A_i is the event outside the displayed limits, the conditional outlier probability is $P(A_i,S_i=1)/P(S_i=1)$, not generally 0.05. For the observed set of visible counties, the conditional expected outlier count with known lambda is the sum of their individual conditional probabilities. For an unconditioned simulation across all counties, simulate visibility jointly with outliers. The fitted pooled center, discreteness, approximate limits, heterogeneous denominator uncertainty, overdispersion and spatial dependence create additional calibration issues. If the pooled center is calculated from published-only counties, it may also differ from the full-data null rate.

**Proposed correction:** Relabel the current plot as an approximate descriptive illustration; remove claims that 2.3 displayed outliers are the properly calibrated expectation or that a specific dot is necessarily unexplained by chance. If an inferential plot is desired, define the null, use the full eligible county population roster, simulate counts, apply the exact publication mechanism and recompute the center and limits as the app does, then report the null distribution of the chosen statistic. Alternatively use an explicitly derived conditional reference distribution, accounting for estimation of lambda. Verify the actual release rules before either route. Preserve the useful illustration of higher count variability in small populations.

**Support:** Spiegelhalter, D. J. (2005), Funnel plots for comparing institutional performance, *Statistics in Medicine* 24, 1185–1202, [doi:10.1002/sim.1970](https://doi.org/10.1002/sim.1970): funnel plots and model-based control limits. Rubin (1976), [doi:10.1093/biomet/63.3.581](https://doi.org/10.1093/biomet/63.3.581): nonignorable observation processes. The conditional law above follows directly from Bayes' rule given the manual's stated selection rule; it is an auditor derivation, not a claimed result from Spiegelhalter. CDC [AtlasPlus tables and release notes](https://gis.cdc.gov/GRASP/NCHHSTPAtlas/tables.html) identify the source system; obtain the archived release-specific cell suppression documentation before implementing a simulation. I did not independently establish that every release/stratum follows the simple threshold.

**Acceptance:** Reproduce published 46/25 counts; inspect exact formula and center. For a synthetic homogeneous Poisson population, compare visible-sample and unconditional outlier probabilities. For any approved simulation, reproduce the entire plot-construction algorithm and report Monte Carlo error, seed, eligible counties and sensitivity to null assumptions. Do not claim the real 25 is explained away; its calibrated significance remains unknown.

### A08 — Statewide and regional Moran's I do not decompose clustering by significance

**Evidence:** P14, `POP-MI-03`, `POP-MI-04`; corresponding Population Dashboard prose. Rule 04 infers a mostly between-region spatial pattern from a significant statewide test and nonsignificant regional tests.

**Reasoning:** Global Moran's I is $I=(n/S_0)\sum_{ij}w_{ij}(x_i-\bar x)(x_j-\bar x)/\sum_i(x_i-\bar x)^2$. Restricting the graph changes n, centering, edges, scaling, weights and permutation distribution. Regional tests can have limited power. Different p-value categories alone cannot identify how much global spatial covariance arises from cross-region edges versus within-region edges or differences in regional means. A negative significant I must not be described as positive clustering; missing regional tests must not silently count as nonsignificant.

**Proposed correction:** Say the pattern is consistent with a between-region explanation but does not establish it; alternatively report the actual statistics without spatial attribution. Revise rule 03 to indicate failure to detect autocorrelation rather than affirm no excess similarity. If a decomposition is wanted, define contributions with a common centering and fixed statewide weights, distinguishing cross-boundary edges from regional mean structure; any formal test needs its own null. Treat local Moran/LISA tests as a separate multiplicity family where applicable (A06).

**Support:** Anselin, L. (1995), Local Indicators of Spatial Association—LISA, *Geographical Analysis* 27, 93–115, [doi:10.1111/j.1538-4632.1995.tb00338.x](https://doi.org/10.1111/j.1538-4632.1995.tb00338.x): decomposition of global spatial statistics into local contributions; Gelman & Stern (2006), [doi:10.1198/000313006X152649](https://doi.org/10.1198/000313006X152649): significance contrasts. Neither establishes a particular California spatial decomposition.

**Acceptance:** Test rule behavior for positive versus negative statewide I, all nonsignificant regions, missing region tests and small region samples. Verify whether weights are restandardized. Require an actual decomposition before any sentence quantifying the between-region contribution.

### A09 — An observed numerator can have an imputation-dependent normalized index

**Evidence:** P10 `DATA-PRO-03` says an unsuppressed county's index does not depend on the suppression setting. `DATA-REG-02` makes a similar statement for a region-year without imputed numerator values. P5 defines the base-year regional average as denominator.

**Reasoning:** With $I_{it}=r_{it}/B_r$ and a base $B_r$ computed over eligible region rates, observed $r_{it}$ can remain unchanged while $B_r$ changes. For a two-county region with base-year rates 20 and an imputed 2 or 8, the unweighted base is 11 or 14. The first county's unchanged rate of 20 yields indexes 1.818 or 1.429. The same applies to a statewide index and a later region-year with no imputed numerators. In MI, mean of per-draw indexes is not generally the ratio of mean numerator and mean denominator; check implementation rather than asserting which is used. In exclusion mode, membership may change as well.

**Proposed correction:** State that published *rates* remain observed and unchanged, but the index can change through base-year normalization. Qualify by actual regional/statewide base computation and MI behavior. If the base is genuinely frozen across suppression modes in a particular panel, retain the narrower independence statement for that panel only.

**Support:** P5, What an index is, and P10's own rate/index distinction are primary project evidence. The displayed quotient and counterexample are a mathematical proof; Solon, Haider & Wooldridge (2015), [working-paper version](https://www.nber.org/papers/w18859), provides context for weighting changes, not the quotient identity itself.

**Acceptance:** Test a synthetic region with an unsuppressed county, a suppressed base-year peer, and a later year with all published observations. Compare raw rates, both base denominators and own-region/state indexes across modes. Confirm behavior with no suppressed base-year cells, exclusion, zero bases and MI. Apply equivalent corrections to region-level rule and FAQ only where dependence is possible.

### A10 — Rate denominator recovery is under-specified for zero and suppressed counts

**Evidence:** P3 §3.1 explains $\hat N=100000C/r$ and says Census/ACS populations are for weighting only. P10 applies count-to-rate bounds using AtlasPlus-implied age-13+ population. The primer does not explain recovery when C or r is zero, suppressed or unavailable.

**Reasoning:** Inversion requires positive observed C and r; zero over zero is undefined. Rounding makes recovery approximate. If published r is rounded to grid width d under ordinary nearest rounding, and r>d/2, then an exact positive count implies a denominator between approximately $100000C/(r+d/2)$ and $100000C/(r-d/2)$, subject to endpoint conventions. A denominator borrowed from another measure/year may be defensible, but the population universe and timing must match or the approximation be stated. For a fixed known positive N, count bounds are $[100000/N,400000/N]$. If N is uncertain, these are conditional on the denominator; absolute rate bounds need denominator bounds as well.

**Proposed correction:** Document the actual recovery hierarchy for positive observations, zeros, suppressed counts, unavailable years and incompatible age universes; identify any cross-measure borrowing, interpolation, extrapolation, fallback, rounding and unavailable-denominator policy. Distinguish population for rate construction from weighting population. Do not assert exact recovery from rounded values or universal exactness of suppressed rate bands without verifying denominators.

**Support:** CDC, [HIV diagnoses, deaths and prevalence release](https://www.cdc.gov/hiv-data/nhss/hiv-diagnoses-deaths-prevalence.html), and [AtlasPlus source system](https://gis.cdc.gov/GRASP/NCHHSTPAtlas/tables.html), distinguish the surveillance measures and populations; the inversion and rounding interval are algebraic consequences of the rate definition in P3. Release-specific denominator and rounding procedures must be checked against archived data documentation; the linked CDC overview does not prove the app's recovery algorithm.

**Acceptance:** Produce a source-code trace for every observation status and test zero, positive rounded rate, suppressed count, absent denominator, and incompatible population universe. Record what is authoritative versus inferred. Never replace a valid published zero merely because denominator reconstruction failed.

### A11 — Mean county rates are not always population-pooled rates

**Evidence:** P3, P5, P7 and P10 use unweighted and weighted summaries; terminology is often correct but should be unambiguous at the point of interpretation. P1 identifies fixed base-year population source options. This is a clarification, not proof that the implementation computes the wrong estimand.

**Reasoning:** For observed rates $r_i=K C_i/N_i$, $\bar r_U=\sum r_i/n$ describes the mean county rate. $\bar r_W=\sum w_i r_i/\sum w_i$ equals $K\sum C_i/\sum N_i$ only if weights are proportional to contemporaneous compatible denominators (or by coincidence). Base-year weights and all-age weights applied to age-13+ HIV rates generally do not yield the pooled resident rate. A weighted regression or scoring loss targets a different object again.

**Proposed correction:** Specify in captions the aggregation unit, weight source/year/universe, included county set, and whether weights apply to base normalization, regression, loss or visual point sizes. Use *pooled rate* only when its formula is appropriate; distinguish mean of county rates from a population-weighted mean. Preserve the designed estimand unless owner approves a change.

**Support:** Solon, G., Haider, S. J. & Wooldridge, J. M. (2015), What Are We Weighting For?, *Journal of Human Resources* 50, 301–316, [NBER working-paper version, doi:10.3386/w18859](https://doi.org/10.3386/w18859), distinguishes descriptive target populations and estimation weighting. The pooled-rate equality follows directly from substitution.

**Acceptance:** Two-county example with unequal current and base-year populations; compute all three summaries by hand and verify captions. Document missing-weight handling and verify that no weight-source label implies a change to the CDC rate if it does not occur.

### A12 — Base-year normalization changes coefficient units

**Evidence:** P5, index definition, low-base example, P6 regression interpretation. The manual already discusses small bases; the proposed addition concerns cross-region and cross-base comparison of slope magnitudes.

**Reasoning:** If X*=X/Bx and Y*=Y/By with Bx,By fixed positive constants for the regression sample, then $\hat\beta^*=(B_x/B_y)\hat\beta$. Under an otherwise identical linear model with scale-equivariant inference, its standard error rescales by the same positive factor, so sign and t ratio are invariant. If bases are re-estimated in a bootstrap or differ by imputation draw, or if base year changes sample, weights, exclusions, or zero-base availability, the simple result need not describe the pooled inferential output. Region-specific scaling in a pooled regression also need not be a single constant transformation.

**Proposed correction:** Explain slopes in normalized units, show raw bases and warn against reading larger slopes in different regions as automatically stronger raw-rate associations. State invariance only with its conditions. Do not change normalizations or prescribe standardized coefficients by default.

**Support:** Lovell (1963), [doi:10.1080/01621459.1963.10480682](https://doi.org/10.1080/01621459.1963.10480682), partial regression framework; the scaling follows algebraically from linear least squares. P5 provides the project-specific ratio definition.

**Acceptance:** Rescale a fixed synthetic regression and compare coefficients, standard errors and t ratios; change the sample or weights separately to show why invariance cannot be asserted there. Verify base-year choices in the actual code and MI outputs before adding any unconditional statement.

### A13 — Track contributing county membership, not merely the count

**Evidence:** P5 `IDX-TRD-03` is explicitly marked as needing a new field. `Q-IDX-05` and related wording infer that composition contributed to a jump when observation counts differ.

**Reasoning:** With $A_t$ eligible counties, $\bar r_t=|A_t|^{-1}\sum_{i\in A_t}r_{it}$. Changing A_t can alter the mean even if all common counties are unchanged. Equal cardinalities do not imply equal sets. Conversely, differing membership does not prove a nonzero contribution to a particular numerical jump: entering/leaving values may balance. Define a common-set comparator or explicit decomposition if quantifying composition. With time-varying weights, weight changes also matter.

**Proposed correction:** Describe possible composition effects, not established contributions without decomposition. If approved, implement membership flags and entered/exited identifiers by region, measure, year, suppression mode and base comparison; report matched-set comparison where useful. Do not replace the all-available-county estimand by a balanced panel automatically.

**Support:** Solon et al. (2015), [doi:10.3386/w18859](https://doi.org/10.3386/w18859), target population and weighting; the set-composition result follows directly from the mean definition. Rubin (1976), [doi:10.1093/biomet/63.3.581](https://doi.org/10.1093/biomet/63.3.581), motivates caution about selected observations.

**Acceptance:** Use two years with identical n but distinct county identities, then a case with changing membership and equal rates. Flag membership both times but do not claim numerical composition effects in the latter. Document how membership is determined for MI. Only implement new output fields if separately approved.

### A14 — Forecast selection: best penalized candidate versus best overall benchmark

**Evidence:** P5 reports two California region-STI selections that lose to persistence (Bay Area gonorrhea: 0.586 vs 0.576; Central gonorrhea: 0.434 vs 0.417). Other wording suggests a winner beat the benchmark. P8 similarly describes Ridge as preferred despite a lower naive RMSE for Los Angeles. The distinction is already partly disclosed.

**Proposed correction:** Specify the candidate set for the winner and state whether naive is eligible, a fallback, or comparator only. Use *best penalized candidate* if naive cannot win. For a negative or zero skill result, say so without implying any improvement. Do not change model selection to include naive without separate approval; benchmarking and deployment selection can legitimately differ. Avoid extrapolating historic performance as guaranteed future superiority.

**Support:** Hyndman, R. J. & Athanasopoulos, G. (2021), *Forecasting: Principles and Practice*, 3rd ed., [forecaster's toolbox](https://otexts.com/fpp3/toolbox.html), benchmark forecasts and genuine forecast accuracy; Hyndman & Koehler (2006), Another look at measures of forecast accuracy, [doi:10.1016/j.ijforecast.2006.03.001](https://doi.org/10.1016/j.ijforecast.2006.03.001). The project tables establish the specific ranking discrepancy.

**Acceptance:** Test candidate better than, tied with and worse than naive; check prose and star labels distinguish all cases. Verify identical scoring rows and scale before comparison. Retain an appropriate no-score status when comparison cannot be made.

### A15 — Temporal leakage and validation hierarchy (investigate; no defect established)

**Evidence:** P5, P7, P8 describe rolling-origin refits, model selection and interval calibration. P8 §How the forecasts are made claims forecasts only see earlier years. The outer refit is described, but its complete information lineage was not verified. The original audit mentioned year-grouped CV; verify the actual split design before asserting its use.

**Reasoning:** For a forecast at origin t, fitting preprocessing, lag filling, imputation parameters, base normalization, feature selection, hyperparameters or calibration using observations available only after t can leak information even if the final model itself is refitted. Grouping by year does not guarantee chronological ordering. Outer backtesting and inner tuning have different roles; a non-forward inner split confined to the outer training set is not itself leakage into the outer test but may be poorly matched to forecasting. Selection of a final winner on the same backtest used to report its performance may yield optimistic selection performance, even when individual candidate forecasts are honest. Using final-vintage historical data instead of actual publication vintages is a separate pseudo-real-time limitation.

**Proposed correction:** First audit actual data flow, not just wording. If chronology is clean, document it and close the leakage finding. If not, propose origin-specific fitting or a defensible time-ordered nested procedure and seek approval before modifying it. Clearly distinguish model tuning, candidate comparison, honest evaluation and interval calibration. Do not indiscriminately replace grouped CV if its role is valid.

**Support:** Hyndman & Athanasopoulos (2021), [time-series cross-validation](https://otexts.com/fpp3/tscv.html), training precedes forecast target; [scikit-learn documentation, Common pitfalls: data leakage](https://scikit-learn.org/stable/common_pitfalls.html), preprocessing fitted only on training data. These sources establish validation principles, not a defect in Shiny-HIV.

**Acceptance:** For each origin and both forecast pipelines, trace maximum source year (and publication vintage if available) for every transform and fitted object. A strong regression test mutates later-year values and verifies unchanged earlier-origin predictions, fitted parameters and interval bounds with deterministic seeds, while permitting intended ex ante known covariates. Inspect feature construction for centered windows or future interpolation. Report exact leakage evidence if found. No code modification based solely on this audit question.

### A16 — Forecast metric scales, log-to-percent interpretation, and interval calibration

**Evidence:** P7 scores rate-scale errors. P8 scores log(1+rate) and describes exp(RMSE)−1 as a typical percentage miss; P8 also describes a range that historically captured roughly 19 in 20 published values. Check the actual calibration/evaluation split and reported coverage.

**Reasoning:** Let e = log(1+forecast)−log(1+actual). Then exp(e)−1 = (forecast−actual)/(1+actual), not the conventional percentage error relative to actual. The log RMSE is the square root of the mean squared log errors; exponentiating it gives a multiplicative error factor on the *one-plus-rate* scale, not an empirical mean/median absolute percentage error. Negative and positive log errors map asymmetrically. At zero actual rate, ordinary percentage error is undefined. Separately, nominal 95% intervals constructed from out-of-fold residuals do not establish 95% prospective coverage; evaluating on the calibration residuals is not an independent validation. Point forecasts after inverse transformation may estimate a median-like rather than mean target depending on method; verify if this matters for stated targets or basket totals.

**Proposed correction:** Label RMSE units in every comparison. Describe exp(RMSE)−1, if retained, as an illustrative multiplicative factor on 1+rate, not a measured typical percentage miss. Label intervals *nominal 95%* unless independent backtest coverage supports a more specific empirical claim. Report actual coverage, sample size, calibration period and scope (published targets), and avoid asserting future coverage. Keep rate-scale and log-scale skill ratios separate. If zero baseline RMSE is possible, define behavior as undefined rather than inventing a finite skill. Do not redesign forecasts without approval.

**Support:** Hyndman & Koehler (2006), [doi:10.1016/j.ijforecast.2006.03.001](https://doi.org/10.1016/j.ijforecast.2006.03.001), limitations and degeneracies of forecast error metrics; Hyndman & Athanasopoulos (2021), [prediction intervals](https://otexts.com/fpp3/prediction-intervals.html), [forecast accuracy](https://otexts.com/fpp3/accuracy.html), and [transformations](https://otexts.com/fpp3/transformations.html). The exact log-error identity is algebra, not an empirical approximation. P8 supplies the actual transformation.

**Acceptance:** Test true rates 0 and 1, a large rate, both error signs, and zero persistence RMSE. Verify labels across narrative and UI. Recompute coverage using a genuinely held-out set if feasible; otherwise label as calibration/sample coverage and qualify. Verify inverse-transform target before proposing any change.

### A17 — Published-only backtests estimate performance on selected targets

**Evidence:** P8 rolling-origin explanation and Back-test explorer explicitly skip suppressed or unavailable targets and use common scoring years. P7 should be checked for the same treatment. This is not a claim that unpublished targets can be scored exactly.

**Reasoning:** Loss on the published subset estimates a conditional target, e.g. $E[L(Y,\hat Y)\mid S=1]$, which is not generally full-population risk when publication depends on Y. It may disproportionately exclude small counties or low positive counts. Using imputed targets as if observed would not solve the validation problem. If genuine count bounds and valid denominators are available, one can bound a fixed prediction's loss over the finite admissible targets, but aggregating skill ratios is not simply comparing two uniform endpoint runs (A03).

**Proposed correction:** Explicitly identify the validation population, number of scored and skipped county-years and coverage by county size/status. Clarify that performance for hidden target outcomes is not empirically measured. Do not generalize conditional skill to every underserved county. Optional masked-data experiments or interval-valued scoring require a separate design and approval.

**Support:** Rubin (1976), [doi:10.1093/biomet/63.3.581](https://doi.org/10.1093/biomet/63.3.581), nonignorable selection; Hyndman & Athanasopoulos (2021), [forecast accuracy](https://otexts.com/fpp3/accuracy.html), definition of held-out errors. The conditional-risk statement follows from the scoring rule in P8.

**Acceptance:** Reproduce common scoring masks for each candidate, count omitted rows and summarize population-size coverage. Verify that imputed values never masquerade as published validation targets. If no code gap exists, a short clarification and sample metadata suffice.

### A18 — Diagnosis/prevalence counts, temporal wording, and health claims

**Evidence:** P10 bounds explorer and imputation write-up label 279 imputed cells as HIV diagnoses, while the diagnosis toggle table and draws section identify 233 diagnosis county-years. The earlier audit identified the remaining 46 as prevalence; that is consistent with 279−233 but must be verified against the actual run. P10 `Q-DATA-04` and status-transition self-check describe zero-to-suppressed as the county's first cases. `Q-DATA-07` uses health-status language for selected counts. The draws example also labels model-derived draw frequencies as data facts without a run hash.

**Reasoning:** A transition from a recorded zero to a positive suppressed count establishes only that the relevant measure is positive in the later year, not the first-ever diagnosis, infection, or case. A suppressed diagnosis count is not incidence or general health. Dropping positive low counts while retaining zeros can change observed distributions, but the direction of bias relative to the full mean is not universally downward because high counts remain too. Example: observed counts 0 and 10 have mean 5; adding a suppressed 1 reduces the full mean to 11/3. For fixed positive N, the effect on a rate summary depends on rates and weights. Model draw frequencies are conditional on a fitted run, not raw surveillance facts.

**Proposed correction:** Generate measure-specific imputation counts from actual rows; distinguish county-measure-year cells from unique county-years and verify 279 aggregate scope. Replace first-ever and healthier implications with precise reported diagnosis or diagnosed-prevalence language. Explain selection without asserting a universal bias direction. Attach run provenance to model-derived imputation summaries; retain raw suppression counts as data facts. Review `DATA-REG-01` threshold wording: >=50% is not always more than half.

**Support:** CDC, [HIV Diagnoses, Deaths and Prevalence](https://www.cdc.gov/hiv-data/nhss/hiv-diagnoses-deaths-prevalence.html), distinguishes surveillance measures; Rubin (1976), [doi:10.1093/biomet/63.3.581](https://doi.org/10.1093/biomet/63.3.581), selection conditions. P10's conflicting counts are direct primary evidence; the mean counterexample and 50% boundary are arithmetic. NASEM (2019), [reproducibility definitions](https://www.nationalacademies.org/read/25303/chapter/3), supports provenance of model-derived results.

**Acceptance:** Count by measure from cache and raw status; verify the figure uses the same filter as its caption. Test histories with earlier positives, a later zero, then suppression; confirm wording never asserts first-ever occurrence. Test both directions of exclusion bias, and exactly 50% imputed. Do not change the raw data to match captions.

### A19 — A regional mean of one does not force every other county below one

**Evidence:** P5, Los Angeles base-year worked example. The prose generalizes that the rest of the region's counties sit below one to offset the high index. The actual individual R3 indexes have not been checked; the implication from normalization is invalid in general.

**Reasoning:** For n counties with unweighted base-year mean index 1, $\sum I_i=n$. If one index is greater than 1, the mean of the other n−1 is below 1, but some of those counties may also exceed 1. Example indexes 2, 1.1, 0.4, 0.5 average exactly 1. The weighted analog applies to a weighted mean with fixed positive weights. Likewise, an extreme observation need not force a majority below 1 absent further distributional information.

**Proposed correction:** Say the remaining counties' average must be below one; if actual R3 membership shows all or most below one, state it as an empirical fact and generate it from the cache. For weighted results use the weighted-average identity.

**Support:** P5 index formula and base-year definition; the identity and explicit counterexample prove the correction. For weighting terminology, Solon et al. (2015), [doi:10.3386/w18859](https://doi.org/10.3386/w18859). No external authority is needed for the arithmetic.

**Acceptance:** Verify actual R3 base indexes; apply the toy example to narrative tests. Check weight and missing-base handling, and avoid changing data or calculations for a wording defect.

### A20 — CR2 and MI do not guarantee wider intervals or correct coverage in every case

**Evidence:** P6 discussion of cluster-robust inference (verify current wording), P1, and P10 `Q-DATA-12` and regional-share self-check imply wider regression intervals associated with imputation share. The California preset includes a region with six counties.

**Reasoning:** CR2 is a bias-reduced cluster-robust variance estimator used with small-sample degrees-of-freedom adjustments; its benefit is improved calibration under relevant assumptions, not guaranteed coverage or a universally larger interval than conventional alternatives. In MI, B is nonnegative for a scalar pooled estimate, so conditional on the same within-imputation variance, adding B increases total variance relative to that component alone. Across distinct samples/models or regions, however, within-imputation variances, between-imputation variances, estimates and degrees of freedom can differ. Higher imputed share alone does not guarantee wider intervals or that an index is unreliable; it is a provenance indicator. A county FE model with few effective clusters or low residual variation may require specific caution even with CR2.

**Proposed correction:** Explain what CR2 corrects and what it cannot guarantee. Describe imputation uncertainty as included through pooling under assumptions, without promising wider intervals than another model or region. Report cluster count and effective degrees of freedom when available. If stronger small-cluster inference methods are proposed, validate against the exact design and request approval; do not substitute a different method automatically.

**Support:** Pustejovsky, J. E. & Tipton, E. (2018), Small-Sample Methods for Cluster-Robust Variance Estimation and Hypothesis Testing in Fixed Effects Models, *JBES* 36, 672–683, [doi:10.1080/07350015.2016.1247004](https://doi.org/10.1080/07350015.2016.1247004); White et al. (2011), [doi:10.1002/sim.4067](https://doi.org/10.1002/sim.4067); Meng (1994), [doi:10.1214/ss/1177010269](https://doi.org/10.1214/ss/1177010269). The variance comparison follows from the pooling formula in A04.

**Acceptance:** Trace actual CR2 adjustment and degrees of freedom, and compare MI versus observed-only samples without assuming ordering. Inspect interval claims in rule registry, manual, FAQs and app. Distinguish warning based on imputed share from a quantified uncertainty measure.

### A21 — Four-check teaching figure is descriptive, not a validated evidence score

**Evidence:** P13, design-check heatmap. Four indicators combine year-FE zero exclusion, TWFE zero exclusion, leave-one-county-out sign stability, and predictive skill against persistence. It reports no design passing all four. These checks are useful but answer distinct questions.

**Reasoning:** The first two concern different projection estimands and their uncertainty; the third concerns sign sensitivity to a specific deletion scheme; the fourth concerns historical prediction performance on a defined sample. Equal weighting of binary checks does not create a calibrated evidence measure or ordinal ranking of scientific worth. A design with a real cross-sectional association and no within-county relationship may legitimately fail the TWFE check yet still answer a spatial-burden question. Conversely, sign stability alone is not proof of robustness to all misspecifications.

**Proposed correction:** Keep the teaching figure but label the count as a descriptive count of heterogeneous diagnostics, not a validated robustness grade. Explain what each check does and does not establish; avoid suggesting that all four are necessary for a useful descriptive association. Ensure any text describing a between-county pattern obeys A02. Distinguish not evaluated from failed.

**Support:** Wasserstein & Lazar (2016), [doi:10.1080/00031305.2016.1154108](https://doi.org/10.1080/00031305.2016.1154108), limits of significance thresholds; Gelman & Stern (2006), [doi:10.1198/000313006X152649](https://doi.org/10.1198/000313006X152649), significance comparisons; Hyndman & Athanasopoulos (2021), [forecast accuracy](https://otexts.com/fpp3/accuracy.html), distinct predictive evaluation. The statement that the composite lacks demonstrated calibration is a project-specific audit observation, not a result those authors tested.

**Acceptance:** Verify the four booleans and missing-data logic. Provide example designs with different combinations of checks and ensure the explanation identifies the specific evidence rather than ranking all combinations by evidentiary strength. No change to the empirical tests required.

### A22 — Configuration hash is an identifier, not a self-contained reproducibility package

**Evidence:** P12 `RPT-ARC-01`, `Q-RPT-09` and the self-check explicitly state that restoration requires the configuration record in a local archive; the public server may not archive reports. P0 describes exported configuration, scripts and data fingerprints. Earlier audit suggested external claims were too broad; no exact contradictory repository sentence has been reverified here. The current Chapter 12 caveat is good and should be preserved.

**Proposed correction:** Review any public-facing claim that implies a hash alone restores a run. Distinguish hash identification, record lookup and actual computational reproduction. Specify needed configuration record, input data/fingerprints, code version, dependency lock, seed or nondeterministic artifacts where relevant, and available scripts. A shortened hash is useful as an identifier but not a substitute for those artifacts. If all public claims already communicate the caveat, close this finding without edits.

**Support:** NASEM (2019), [Reproducibility and Replicability in Science](https://www.nationalacademies.org/read/25303/chapter/3), doi: [10.17226/25303](https://doi.org/10.17226/25303); NIST (2015), FIPS 180-4, [Secure Hash Standard](https://www.nist.gov/publications/secure-hash-standard), establishes the hash as a message digest; project-specific restoration behavior is established by P12, not by NIST.

**Acceptance:** Verify restoration with and without the archive and with changed data fingerprints. Independently reproduce a small archived run using the documented artifacts, if available. Record which artifacts the user actually receives and how to obtain missing ones. No claim of full reproducibility unless tested.

---

## 4. Review record and decision gate

Claude should return one row per finding, including rejected or already-fixed findings. The following is the required format, not a preapproved decision list.

| Finding | Current source location and observed evidence | Reviewer disposition | Citation verified (specific section/equation) | Minimal proposed change / alternative | Tests and impact | Seth decision |
|---|---|---|---|---|---|---|
| A01–A22 (one row per ID) | branch, commit, file:line, rule ID, relevant output | confirmed / partial / rejected / fixed / deferred | direct source + explanation of applicability | wording only / code / design choice / none | tests, data and result changes | approve / reject / defer |

In addition to the table, provide a short methodological memorandum for each disputed or high-priority issue. Do not substitute an assertion that ChatGPT is correct for evidence. Do not use citations as a substitute for reproducing simple counterexamples. If the reviewer rejects a claim, provide a counterexample, correct derivation, exact current source or other evidence sufficient for Seth to adjudicate it.

### Required tests for any approved work

- Source-of-truth test: change the owning manual source or rule template and regenerate all dependent copies; no stale duplicated interpretation text.
- Numerical preservation test: for documentation-only changes, compare cached numerical tables and figure data before/after. Explain any expected artifact hash changes; do not silently change configuration records.
- Semantic regression tests: for each rule whose language changes, include a synthetic case satisfying the old condition but not the old conclusion (e.g., A02, A03, A08, A09, A13). Test the proposed interpretation against positive, negative, boundary and missing-input cases. An estimator can pass numerical tests while its interpretation fails.
- Reproducibility test: record exact commands, versions, commits, seeds, fixtures, outputs and failures. Report skipped tests and why.
- Scope check: separate manual wording edits, UI wording changes, metadata additions, new diagnostics, and methodological changes into distinct proposed changes. Never bundle an estimator redesign with an editorial correction.

## 5. Auditor's concluding assessment

The manual's explicit association/causation distinction, transparent suppression choices, worked examples, and benchmarking are worth preserving. The central audit concern is the conversion of conditional evidence and descriptive diagnostics into stronger categorical language than the calculations warrant. The strongest demonstrated issues are the universal endpoint-robustness claim (A03), the suppression-selected funnel interpretation (A07), significance-based FE and spatial attribution (A02/A08), and the normalized-index dependency claim (A09). A09 is an algebraically valid concern under a changing base; the actual dependency must be checked in the implementation.

Prioritize correction of the interpretation logic over expansion of automated explanations. No finding should force a conclusion about California's HIV–STI associations; that conclusion belongs to the evidence and to the explicitly chosen estimands. This report is the auditor's deliverable. Claude is responsible for independent review and, only after Seth's approval, the corresponding implementation.
