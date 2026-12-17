# Prompt: separate review of inference claims (audit finding A20)

*Paste everything below the line into a new Claude Code session opened in the Shiny-HIV repository.*

---

Work in the Shiny-HIV repository (`seth-meyer/Shiny-HIV`, Python package `stif`). Read CLAUDE.md, docs/PROGRESS.md and
docs/DECISIONS.md first, follow the session protocol, and treat docs/DECISIONS.md as binding.

Background:
- `audits/Shiny HIV Manual Audit 12-14-26.md`, finding A20: "CR2 and MI do not guarantee wider intervals or correct
  coverage in every case".
- The Phase A review in the same folder, section 3a.

This is a **review**. Change nothing until Seth approves specific changes by item.

**What is already established** (re-verify, do not assume):
- **CR2.** Inference is CR2 (Bell-McCaffrey / Pustejovsky-Tipton) clustered by county, with a Satterthwaite df per
  coefficient (`stif/inference.py:111-229`). Fewer than 3 counties gives no interval (D-31).
- **Imputation pooling.** Under multiple imputation, results pool by Rubin's rules, T = Ubar + (1 + 1/M)B, with
  Barnard-Rubin df and without the small-sample factor (`stif/imputation.py:404-422`; `stif/sti_index.py:325-337`).
- **California preset run** (base 2010, cached in `docs/manual_cache/california.pkl`):
  - clusters per region: R1 19, R2 18, R3 15, R4 6;
  - Satterthwaite df across the pooled HIV designs: R1 6.2-10.9, R2 1.45-6.0, R3 5.4-9.1, R4 2.5-3.7;
  - mi_lambda at most 0.32, 0.21, 0.11 and 0.08.
- **The manual's "wider intervals" wording.** Chapter 10 says imputation-heavy regions have wider intervals:
  - `scripts/manual_pages/p10_data.py`: the module docstring, the regional-share panel, Q-DATA-12, and a self-check;
  - the bound-settings table in the same file ("Regression intervals widen ...").

  Nothing guarantees this. Widening comes only from B, which is small when few cells are imputed and each is bounded
  to 1-4. Imputation also moves the point estimate through the regional base-year average (audit A09, now documented
  in chapter 10).

**Questions to answer, each with file:line evidence and a test or a worked number:**
1. **Wording.** Find every claim in the manual sources (`scripts/manual_pages/`), the app text (`stif/tabs/`,
   `stif/reports.py`) and Methods (`stif/methods.py`) that:
   - promises wider intervals under imputation or with more imputed values;
   - or implies CR2 guarantees nominal coverage.

   Propose minimal rewordings that cite what the run reports: mi_lambda, df, the number of clusters.
2. **R2's df of 1.45 with 18 counties.** Find which design gives it and why. One dominant county (high leverage in the
   CR2 adjustment) is the likely cause. Show the per-cluster contributions to the Satterthwaite df. Say whether the
   interval is still usable and what a reader should be told.
3. **Coverage with 6 clusters (R4) and with low df generally.** What does the literature (Pustejovsky & Tipton 2018,
   doi:10.1080/07350015.2016.1247004, read the relevant sections) say about CR2 + Satterthwaite coverage at these
   cluster counts, with fixed effects?
   - Optional, and only with Seth's approval: a small Monte Carlo on a synthetic panel shaped like R4 (6 counties,
     17 years, year effects, and with county effects) to estimate actual coverage.
4. **Rubin pooling with Barnard-Rubin df using the CR2 df as the complete-data df.** Is that defensible? Cite the
   source and the equation. Is omitting the small-sample factor documented and harmless here?
5. **Weighted runs.** Do the answers change when weighting is on?
6. **Reporting df and clusters.** Should the app and the manual report df and the number of clusters beside every CR2
   interval? Where is that already done (the manual's worked example prints "CR2, df 5.4")?

**Deliverable:** a review report to Seth, in the style of the audit's section 4 table:
- finding, evidence, disposition (confirmed / partial / rejected), citation actually checked, minimal change, tests;
- the strongest counterargument for each point.

Keep wording changes separate from any change to inference methods; an inference change needs its own approval and a
DECISIONS.md entry. Do not commit, push or deploy unless Seth asks.
