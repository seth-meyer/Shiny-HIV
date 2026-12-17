# Shiny-HIV manual audit: technical summary of the review, 2026-12-14 to 2026-12-17

**Project:** Shiny-HIV (repository `seth-meyer/Shiny-HIV`, Python package `stif`)
**Owner and decision-maker:** Seth Meyer
**Reviewer:** Claude Code (Opus 5.5). Sonnet subagents ran two code traces; Opus checked both.
**Outcome:**
- All 22 audit findings (A01–A22) and the auditor's six residual notes (R01–R06) are settled.
- Five releases went out, 1.7.1 to 1.7.5 (decisions D-78 to D-83, pull requests 5 to 11).
- Each release was deployed to the app, the user manual and the project website, and checked live.

This document records how the work was done: the review, the responses, the code and wording changes, how each
change was checked, committed and released, how everything was tracked, and where Seth's decisions directed it.

---

## 1. Starting point

**The audit.** On 2026-12-14 Seth received an independent methodological audit of the public user manual, written
by ChatGPT. It is filed as `audits/Shiny HIV Manual Audit 12-14-26.md`.
- It raised 22 findings, A01–A22. Each had a severity, a page or section reference, the cited support and a
  suggested fix.
- It sorted them into buckets: elementary math, close quickly, design choices, need a code trace, and sharpen
  (decide together).
- It set two rules, which governed the whole review:
  1. **"No citation, no implementation. No owner approval, no implementation."**
  2. Approving a wording correction is not approving a change to an estimator, default, sample or result.

**Seth's first instruction** was for an initial impression only: "don't start yet". The review itself was set for
Thursday, 2026-12-17. Seth created `audits/` for the original report. He asked that, at the end, a response be
written to the audit documenting each decision, in addition to the entries in `docs/DECISIONS.md`.

**Baseline**, recorded before anything changed (Phase A review, section 0):

| Item | Value |
|---|---|
| Commit | `main` at `52e22ae`, clean working tree |
| Tests | `uv run pytest`: 258 passed, 1 skipped |
| Release | App and manual 1.7.0; `HASH_VERSION` 1.6.0 |
| Data | All 11 files in `data/` match the v1.0.0 release manifest by SHA-256 |
| Website | The project page still said 1.6.0 (became finding A01) |
| California configuration hashes | Index `1b5fb1097a49`, Index OLS `8e88dba5717e`, pooled OLS `4d52e36ee18e`, forecasts `1482a1fa8a0e` |

These four hashes, and the numbers behind them, were the reference for every later release. Section 6 explains how.

---

## 2. Preparing the review report (Phase A)

**Seth's instruction:**

> Run the audit. Where appropriate, deploy no more than two Sonnet subagents at a time. Check their work under
> Opus. If a Sonnet subagent's work is rejected twice, do the same work with Opus. Run through elementary math,
> probably close quickly, and design choices first. You should be able to resolve those yourself. Then, introduce
> me to 'need a code trace'. We'll cover 'Sharpen' in more detail together.

**The output** was `audits/Shiny HIV Manual Audit 12-14-26 - Phase A review 12-17-26.md`. It was a review only:
nothing in the app, the manual sources or the data was edited until Seth decided each finding.

**How each finding was checked:**
1. **Locate the published wording.** It was read from the built and deployed chapter notebooks
   (`docs/manual_cache/web/site/*.ipynb`), then traced to the line that generates it in `scripts/manual_pages/*.py`.
   Every interpretation rule and self-check in the manual is generated there.
2. **Check the numbers** against the cached California run (`docs/manual_cache/california.pkl`).
3. **Check the citations.** All 15 DOIs in the audit were resolved against Crossref, and the titles matched. The
   review notes that a DOI resolving does not show the paper supports the claim. For the elementary findings, the
   derivation was the support, and each one was re-derived.
4. **Record a disposition** in the audit's terms: confirmed, partial, not reproduced, rejected or deferred. Each also
   got a type (documentation, software, methodological choice or enhancement), a source with file and line, and a
   minimal proposed change. The register has a "Seth" column for his decision.

**Order.** The work followed Seth's order:
- The elementary and close-quickly findings came first: A03, A06, A08, A14, A16 (label), A18, A19, A21. Each was
  resolved by derivation or by reading the code.
- The design findings came next: A05, A07, A13.
- The code traces came last, in two traces run by separate Sonnet subagents (never more than two at once):
  - **Trace 3a, suppression, imputation and index** (A04, A09, A10, A20). Opus re-read the base and pooling code
    and recomputed the Los Angeles index table with its own script before accepting the trace.
  - **Trace 3b, forecasting pipeline** (A14, A15, A16 coverage, A17). Opus re-read every cited line. A perturbation
    test checked for leakage: Los Angeles's 2022–23 values were multiplied by 10, and every earlier-origin forecast
    stayed unchanged.
- Both traces were accepted after checking; neither reached the rejected-twice rule.

**What the review found that the audit had not:**
- **A19 is false in the data, not just loosely worded.** Counties other than Los Angeles in its region sit above 1.
- **A15's leakage was not reproduced.** Only the population back-fill reaches back, and it affects only the
  interval's size.
- **A18 miscounted.** The manual called 279 imputed county-years "HIV diagnoses", but they are 233 diagnoses plus
  46 prevalence.
- **A01 was partial.** The live app and manual agreed (1.7.0); only the website lagged.

**"Sharpen" (section 4 of the review).** A06 and A07 were explained to Seth in detail before he chose:
- A06, multiplicity across the 24 overlapping designs;
- A07, the funnel benchmark given which counts CDC publishes.

---

## 3. Responding to the findings: releases 1.7.1 to 1.7.5

Every change was proposed first and carried out only after Seth decided. Each release went on its own branch.

### 3.1 Release 1.7.1: D-78, PR 5 (`7625f34`)

**Seth's decisions, item by item:**

> A05: yes. A06: explain to me (sharpen). A07: explain to me (sharpen). A13: yes. A04: yes. A09: correct to match
> what's happening, and adjust for A03. A15: note the cross-validation folds and the winning model criteria. A16:
> update verbiage. A17: good. A04: draft a prompt to address the software gap, and update the manual to include
> those three items. A10: explain the denominator hierarchy. A20: draft a prompt for a separate review in another
> chat.

After the sharpen discussion: "A06: choose b). A07: choose b)."

**Changes (wording only):**
- **A03 and A09:** the 1 / 2.5 / 4 bound settings are scenarios, not bounds. A published county's index still
  depends on the setting, because the base is a regional average (Los Angeles 2010: 2.88, 2.79, 2.66, 2.44).
- **A06 (b):** the manual reports a Markov bound (at most 12%) and Holm's count (1 of 10).
- **A07 (b):** the funnel benchmark, given which counts are published, is about 4.4 of 46. 25 counties lie outside,
  so the conclusion stands.
- **A04:** the imputation model's assumptions are stated.
- **A05:** the 2008–2023 fit is quoted beside the main result.
- **A10:** the denominator hierarchy is described.
- **A13:** a jump in a regional index "may come from" which counties are counted.
- **A15–A17:** the cross-validation folds and the winner rule are stated; exp(RMSE) − 1 is not a percentage error;
  intervals are nominal 95%; the scored and skipped county-years are given.
- **Prompts filed** for the work Seth sent elsewhere: `audits/Prompt A04 - imputation convergence flag.md` and
  `audits/Prompt A20 - inference review.md`.

**Tests:** 7 in the new `tests/test_audit_semantics.py`. One encodes the A03 counterexample: uniform endpoint
completions do not bound an OLS slope.

**Mid-turn**, Seth asked: "I'd like the current edits pushed and live. We'll go through the remaining 10 and do a
second push when they're answered." 1.7.1 shipped before round two.

### 3.2 Website rule (commit `d087b95`)

Seth: "Merge it, place a note to update website-source to keep pace with manual changes, update website-source, and
list the remaining ten items."
- `docs/DEPLOYMENT.md` now makes updating the website's project page part of every release.
- A memory note (`website-keeps-pace`) carries the rule into later sessions.

### 3.3 Release 1.7.2: D-79, PR 6 (`f0bb862`)

Seth: "Implement all proposed fixes, including website change and update. Add push commit, we're going live
everywhere."
- **A01:** the manual's header names the data release only when every local file matches the manifest by SHA-256.
- **A02:** "consistent with differences between counties".
- **A08:** POP-MI-04 requires I > 0 and says "does not establish".
- **A11:** weighted and unweighted skills score different targets.
- **A12:** compare slopes across regions only in rates.
- **A18:** counts split by measure.
- **A19:** "average below 1".
- **A21:** a tally, not a grade.
- **A22:** the website says what the R and Python scripts reproduce.
- **The audit response was written:** `audits/... Response 12-17-26.md`, with a decision for every item.

### 3.4 Release 1.7.3: D-80, PR 7 (`2115ec0`): A20, inference claims

Seth: "Time to look at A20 and A04", then "I approve your suggestions", plus a manual section to track the audit.

**Phase A trace** (subagent; every number rerun under Opus):
- **Satterthwaite df:** CR2 df run from 1.5 to 10.9.
- **The lowest df:** R2 HIV diagnoses on gonorrhea (df 1.47) comes from one county. San Francisco holds 71% of the
  region's within-year variation in the gonorrhea index (df 8.0 without it).
- **Intervals and λ:** a larger λ did not predict a wider interval (rank correlation −0.50).
- **Two-way intervals:** wider in only 8 of 24 designs.

**Changes:**
- "Wider" and "honest" claims removed.
- A df and λ table beside every interval, in the app, the PDF and Report Assets. It goes through the Builder with
  `num=`, under rules 9 and D-37.
- New rule IDX-REG-12 (df < 4; names the dominant county).
- Methods M2 and M6 corrected.
- **CR2 coverage simulation** (`scripts/audit_cr2_coverage.py`):
  - **Design:** the 24 real designs, 4,000 replicates, three error structures, year and two-way specifications;
    seed 20261217.
  - **Result:** 93.5–99.9% coverage.
  - **Limits stated:** complete data only, unweighted, normal errors.
- **Manual page 17, *Audit findings and decisions*.** One row per finding with its decision, chapter, record and the
  audit's sources. It has a contact note pointing to the website and GitHub issues, and no e-mail address.

**Self-correction.** D-79 had said the two-way interval "is wider". The A20 trace showed that holds in only 8 of 24
designs, so the sentence was withdrawn in D-80 and noted in the response.

**Not changed, by Seth's decision:** the Barnard–Rubin small-sample factor stays omitted.

### 3.5 Release 1.7.4: D-81 and D-82, PR 8 (`13ada6b`): A04, imputation convergence

**Phase A** (`audits/... A04 Phase A 12-17-26.md`). A Sonnet subagent instrumented the fitter outside the
repository; its California draws were bit-identical to the original (SHA-256 `c358b3f2ee0a`). Opus verified the
result independently:
- **Minnesota's default run crashed** (`LinAlgError: SVD did not converge`, after 17 s).
- **South Dakota R2:** 400 of 400 fits hit the iteration cap.
- **No reporting:** the IRLS returned its last iterate without a convergence flag.

Seth asked mid-turn, "What's going on with South Dakota". Then he decided:

> Approve 1. For 2, I want to understand the exact mechanism of failure and how to catch it for every state.
> Defaults aren't good enough when the regions are customizable. Examine minnesota to understand the conditions of
> failure and recommend a global fix.

**Mechanism study** (`audits/... A04 mechanism and fix 12-17-26.md`):
- **Sweeps:**
  - every state's default regions: 51 states, 48 with suppression, 320 models;
  - 480 random region assignments: 3,210 models.
- **Mechanism 1, separation.** In a year when every fitted county of a region is a published zero, the maximum
  likelihood estimate does not exist. The IRLS walks to the numerical floor, Z′WZ becomes singular, and the Cox–Reid
  term turns to noise or NaN. With year effects, separation occurred exactly when there was a year of all zeros, in
  93 of 93 cases.
- **Mechanism 2, Fisher-scoring cycles at large α.** The ratio of observed to expected information, (1 + αy)/(1 + αμ),
  reached about 17.
- **Mechanism 3, too few positive county-years** for year effects.

**Seth's decision:** "Implement E1,2,3. Hold option 1 and release it with the fix."
- **D-81 (option 1):** every model is checked (convergence, an indefinite covariance, separation), and failures are
  warned in the app and the PDF.
- **D-82:**
  - E1: separated zeros are found by a linear programme and left out;
  - E2: a Newton fallback with step-halving runs when Fisher scoring fails;
  - E3: year effects need at least as many positive county-years as parameters.
- **Citations verified against Crossref:** Santos Silva & Tenreyro 2010; Correia, Guimarães & Zylkin 2026; Marschner
  2011.

**Verification with the released code:**
- **Default regions** (320 models):
  - no run stops;
  - 0 of 128,000 final fits unconverged, against 2,062 before;
  - 0 indefinite covariances, against 431 before.
- **The 59 random assignments that had separated** (533 models): no run stops and no fit is unconverged, against
  1 crash and 19,549 unconverged fits before.
- **Minnesota:** the run completes, and its record names its adjustments.

**Hash consequence:** California is unchanged. 19 of 48 default state configurations get new hashes, through a
hashed `model_adjustments` record key added only to the runs the fix changed. This was reported to Seth with
the verification results, and the release went ahead under his instruction to release D-81 with the fix.

**Error caught by the test suite:** a LaTeX `\le` in the new Methods text failed the mathtext parser, which caused
five test failures. It was fixed to `\leq` and the suite rerun clean (277 passed, 1 skipped).

### 3.6 Deferral: PRs 9 and 10 (`a5b8ee8`, `5b0cba0`)

**Five enhancements deferred.** Seth: "I don't think these need to be implemented immediately", then "mark them
deferred in PROGRESS". The five, each separate work: a simulated funnel (A07), a calibrated rejection-count test
(A06), a county-membership field (A13), a smearing correction (A16) and the R imputation path (A22).

**Session end.** Seth: "update PROGRESS and end the session". Each commit was pushed and merged only on his
instruction ("commit and push it", "Merge it").

### 3.7 Release 1.7.5: D-83, PR 11 (`0f09760`): the residual notes

**The summary.** Seth asked for a summary for the auditor (`audits/... Summary for the auditor 12-17-26.md`).

**The reply.** The auditor answered with six residual notes, R01–R06. Seth also asked whether the A04 agent was
still running and consuming tokens:
- The agent had finished hours earlier, and its report had already been used.
- A directory-listing process (`eza`) had hung for about 1 h 40 min. It used no CPU and no tokens.
- I stopped it; the agent then reported complete, after about 179,000 tokens over its life.

**Checks.** Each residual note was checked against commit `5b0cba0`, and all six held. R04 went further than the
auditor noted: the same overstatement was live in manual chapters 1, 6 and 13. The notes and their proposed fixes
were logged (`audits/... Residual notes 12-17-26.md`), following CLAUDE.md rule 10.

**Seth's decision:** "Fix and release."

| Note | Fix |
|---|---|
| R01 | Methods M2 and the PDF: the settings are scenarios, not bounds |
| R02 | Linearity claim removed; the order "analyse each imputed dataset, then pool" is stated. New test: the pooled county index equals the mean of the completed-panel indexes, and in California differs from the index of the mean counts |
| R03 | Congeniality claim withdrawn (Meng 1994; Xie & Meng 2017, checked against Crossref) |
| R04 | No ordering claimed for how overlap affects the count; Markov and Holm kept; D-78's sentence withdrawn |
| R05 | λ labelled the between-imputation variance share and defined beside the table (Barnard & Rubin 1999, checked against Crossref) |
| R06 | README and website: a hash identifies a record; what each script reproduces |

**Error caught before release:** a string built with `repr()` broke an apostrophe and failed to compile. The test
run caught it, and it was fixed.

**Result:** 278 passed, 1 skipped. Numbers and hashes unchanged.

---

## 4. Preparing the audit response

The response was kept as a running record, not written once at the end:

| Document | Purpose |
|---|---|
| `audits/Shiny HIV Manual Audit 12-14-26.md` | The audit as received |
| `... Phase A review 12-17-26.md` | Baseline, register with dispositions and evidence, both code traces, the sharpen discussion |
| `... Response 12-17-26.md` | The formal response: "How the review was done", a summary, an item-by-item decision for all 22 findings, and dated addenda for A20 (1.7.3), A04 (D-81, then D-82) and R01–R06 (1.7.5) |
| `... A04 Phase A 12-17-26.md` | The subagent's A04 trace, under a header listing what Opus verified |
| `... A04 mechanism and fix 12-17-26.md` | The three mechanisms, the sweep tables, the recommendation (marked approved), verification counts, verified citations |
| `Prompt A04 ...`, `Prompt A20 ...` | The prompts for separate sessions Seth requested, kept as written |
| `... Summary for the auditor 12-17-26.md` | The one-page summary sent back to the auditor |
| `... Residual notes 12-17-26.md` | R01–R06, each check, each proposed fix, and the final status |
| `... Technical summary 12-17-26.md` | This document |

**The public record** is manual page 17. It lists A01–A22 and R01–R06, each with its decision, chapter, record and
the audit's sources.

**One correction in the response.** It records D-79's withdrawn sentence about the two-way interval openly, rather
than editing the earlier text.

---

## 5. How everything was tracked

| Mechanism | What it held | Where |
|---|---|---|
| Decision log | One dated entry per release decision (D-78 to D-83): the reason, Seth's words, what changed, what was checked. Earlier entries are amended by new ones, never rewritten | `docs/DECISIONS.md` (binding under CLAUDE.md) |
| Progress log | A checklist per release (v1.7.1 to v1.7.5) in ascending order; dated "Where we left off" entries; deferred items; exactly one Next action | `docs/PROGRESS.md` |
| R equivalents | A section per release mapping each new Python step to R | `docs/R_PYTHON_ROSETTA.md` |
| Audit folder | The audit, review, response, traces, prompts, residual notes, summaries | `audits/` |
| Public register | Every finding and note, with its decision and sources | Manual page 17 (`scripts/manual_pages/p95_audit.py`) |
| In-product record | A04 adjustments named in the app's method note, the PDF, the imputation table and a hashed record key | `stif/records.py`, `stif/reports.py`, `stif/tabs/index_tab.py` |
| Version | One number in six places, checked by a test | `stif/config.py` (×2), `pyproject.toml`, `uv.lock`, the last PROGRESS heading, `docs/DEPLOYMENT.md`; `tests/test_version_and_hash.py` |
| Git | One branch and one PR per release; merge commits on `main`; commit messages list the findings and the test result | PRs 5–11 on `seth-meyer/Shiny-HIV` |
| Session task list | The plan for each request, advanced step by step, with a recap and pending question at the end of each turn | Claude Code desktop app |
| Persistent memory | The audit's status and the website rule, so a later session starts from the current state | `~/.claude/projects/.../memory/` (`manual-audit-2026-12.md`, `website-keeps-pace.md`) |

---

## 6. Mechanisms that kept the numbers honest

**1. Hash preservation (D-56).** A change that alters an existing configuration's numbers must add a hashed record
key or bump `HASH_VERSION`.
- Releases 1.7.1–1.7.3 and 1.7.5 changed no numbers and kept every hash.
- 1.7.4 added `model_adjustments` only to the runs it changed. California kept its hashes; 19 default state
  configurations got new ones.

**2. The preservation check.** After every rebuild, a scratch script (`preserve.py`) compared the four California
hashes, and 11 result sets, against the pre-audit backup: results, two-way results, county and regional indexes,
robustness, imputation draws and back-test forecasts. All matched in every release.

**3. The manual's provenance guard (D-77).** The manual is built only from runs of the checkout's own code. Any
change under `stif/` makes the cache stale, which forces `build_manual.py --refresh`. Late edits to `stif/` (the
`\leq` fix in 1.7.4, the R03 sentence in 1.7.5) therefore each meant a fresh rebuild before deploy.

**4. Tests.**
- Every behavioural claim got a test, in `tests/test_audit_semantics.py` and `tests/test_imputation.py`, among them:
  - the A03 counterexample;
  - the A20 df table and low-df rule;
  - for A04: separation detection, the Newton fallback converging where Fisher scoring cycles, the positives rule,
    and that only changed runs carry the new key;
  - the R02 pooling order.
- A mathtext test checks every Methods formula.
- The full suite ran before every release merge: 258 passed at the baseline, 278 at 1.7.5. PRs 9 and 10 changed
  only `docs/PROGRESS.md`.

**5. Repository rules from CLAUDE.md**, applied throughout:
- rule 2: no fabricated data or results;
- rule 7: never commit `data/` or `reports/`; commit only when Seth asks;
- rule 8: the reproduction templates must match analysis changes (they read `imputations.csv`, so A04 needed no
  template change);
- rule 9: report content only through the Builder;
- rule 10: log errors and propose fixes before executing them;
- `# R:` equivalents in docstrings;
- the Census key never printed.

**6. Verifying citations.** No source was cited until it resolved on Crossref. One correction came from this: the
Correia, Guimarães & Zylkin paper was first cited from memory as a 2021 preprint. Verification found its 2026
*Econometric Reviews* publication, and every mention was corrected.

**7. Counting independently.** Subagent counts were reproduced with Opus's own counters before use. One count in
the mechanism document (1,977) was found wrong and corrected to 2,062.

**8. Checking deployments live.** After each deploy, the app footer was read in a browser, the manual pages were
fetched and searched for the new text, and the website was read with `curl` (GitHub Pages lags about a minute).

**9. Scale verification for A04.** A background harness ran the released code over every state's default regions
and the 59 random assignments that had separated, eight states at a time.

---

## 7. Integration, commits and releases

**Release procedure**, the same each round:
1. Branch from `main`.
2. Edit, and add tests.
3. Bump the version in all six places.
4. Write the DECISIONS entry, the PROGRESS checklist and the Rosetta rows.
5. Run `export_methods.py` if Methods changed, then `build_manual.py --refresh`.
6. Run the preservation check and the full `pytest`.
7. Commit with a message listing the findings and the test result, plus the Co-Authored-By trailer.
8. Push, `gh pr create`, `gh pr merge --merge`, then `git pull` on `main`.
9. Deploy the app (`scripts/deploy_connect_cloud.sh`) and the manual (`scripts/deploy_manual_connect_cloud.sh`) to
   Posit Connect Cloud.
10. Commit and push `website-source/projects/shiny-hiv.qmd`, then `./publish.sh`.
11. Check all three live.
12. Update memory.

| Release | Decision | PR | Merge | Content |
|---|---|---|---|---|
| 1.7.1 | D-78 | 5 | `7625f34` | Round one wording (11 findings) |
| (rule) | — | 5 | in PR 5 (commit `d087b95`) | Website keeps pace with every release |
| 1.7.2 | D-79 | 6 | `f0bb862` | Round two wording (10 findings); response written |
| 1.7.3 | D-80 | 7 | `2115ec0` | A20 inference; df/λ table; coverage simulation; page 17 |
| 1.7.4 | D-81, D-82 | 8 | `13ada6b` | A04 checks and fix; verified over all states |
| — | — | 9 | `a5b8ee8` | Enhancements deferred |
| — | — | 10 | `5b0cba0` | Session end |
| 1.7.5 | D-83 | 11 | `0f09760` | Residual notes R01–R06 |

**Nothing private was committed or published:**
- `data/`, `reports/`, `parquet_data.zip` and `secrets.toml` were checked at every commit.
- Seth's e-mail address appears nowhere public.

---

## 8. Seth's oversight

Seth directed the review at each decision point. No change to the manual, the app or the website was made without
his decision on that item, and nothing was committed, pushed, merged or deployed without his instruction.

| Stage | Seth's control |
|---|---|
| Scope and pace | Set the date; "don't start yet"; created `audits/`; asked for a response and DECISIONS entries |
| Method | Fixed the order (elementary, close quickly, design, then traces); capped subagents at two; required Opus to check them, with an Opus redo after two rejections; kept "sharpen" for joint discussion |
| Item decisions | Decided every finding by ID (1.7.1 list above); chose option (b) for A06 and A07 after asking for explanations |
| Release timing | Split the work into two pushes ("pushed and live ... second push when they're answered") |
| Process rule | Made the website part of every release |
| A20 | Approved the suggestions, the coverage simulation and the audit-tracking page; declined the Barnard–Rubin factor |
| A04 | Approved the flag, then rejected a defaults-only answer: "Defaults aren't good enough when the regions are customizable." This led to the 480-assignment sweep, the third mechanism and fix E3. Then he chose E1–E3 and tied D-81's release to the fix |
| Scope control | Deferred the five enhancements and had them recorded as deferred |
| Git | Each commit, push and merge on his instruction ("commit and push it", "Merge it") |
| Residual notes | Relayed the auditor's notes; asked about the running agent and its cost; "Fix and release" |

**Where his oversight changed the outcome:**
1. **Defaults were not enough.** His insistence that the A04 fix work for any custom region assignment turned a
   one-state fix into a general one. It found the positives rule (E3), which the default regions alone would not
   have shown.
2. **Explanations came first.** Asking for A06 and A07 to be explained, rather than taking a default, chose the
   bound-based options (Markov, Holm, a funnel benchmark given which counts are published) over a bare rewording.
3. **The auditor reviewed again.** Seth sent the summary back to the auditor, which produced R01–R06. Those notes
   found Methods text the first pass had missed (R01–R03) and a claim this review had itself written into D-78 (R04).
4. **Scope was held.** Deferring the enhancements kept every release to wording or to a verified bug fix, which is
   why California's hashes never changed.

---

## 9. Errors made and corrected during the work

Recorded here so the account is complete:
- **D-79** said the two-way interval "is wider". Wrong in 16 of 24 designs; withdrawn in D-80.
- **D-78** said overlap makes "at least one" false alarm less likely and "many" more likely. Not established;
  withdrawn in D-83 (R04).
- **Methods M2** still said the settings bracket the results, that indexes are linear in the counts, and that the
  imputation model is congenial with every analysis. Corrected in D-83 (R01–R03).
- **λ** was labelled "imputed share". Corrected in D-83 (R05).
- **An unverified citation year** (Correia et al.), a **miscount** (1,977 for 2,062), **PROGRESS sections out of
  order**, a **mathtext-incompatible symbol** and a **broken string literal** were all caught by verification or
  tests before release.
- **A first attempt at E2** (step-halving on Fisher scoring) did not stop the cycles. Newton's method with
  step-halving replaced it before release.
- **A hung `eza` listing** made the finished A04 agent look as if it were still running. It was stopped.

---

## 10. State at the end

- **Live:** the app, the manual and the website, all at **1.7.5** (data release shiny-hiv v1.0.0), checked live.
- **Audit:** all 22 findings and 6 residual notes settled.
- **Decisions:** D-78 to D-83.
- **Unchanged:** California's configuration hashes and numbers, from the baseline through 1.7.5.
- **Deferred, by decision:** simulated funnel, calibrated rejection-count test, county-membership field, smearing
  correction, R imputation path.
- **Next action** (`docs/PROGRESS.md`): Seth's read of the Data Reconstruction Kit and the manual.
