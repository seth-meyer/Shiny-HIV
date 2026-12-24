"""
scripts/manual_pages/p95_audit.py -- page 17: the independent methodological audit of this manual (2026-12-14), its
22 findings, what was decided about each and where the change is. Brief by design: the full review, with every code
trace and recomputation, is in the repository's audits/ folder; the decisions are D-78 to D-83 in docs/DECISIONS.md.
Each finding keeps the sources the audit cited for it.

# R: knitr::kable(audit_register)
"""
from __future__ import annotations

# The audit's own sources, by finding (audits/Shiny HIV Manual Audit 12-14-26.md, section 3, "Support").
NASEM = "NASEM (2019), *Reproducibility and Replicability in Science*, [doi:10.17226/25303](https://doi.org/10.17226/25303)"
LOVELL = "Lovell (1963), *JASA* 58, [doi:10.1080/01621459.1963.10480682](https://doi.org/10.1080/01621459.1963.10480682)"
GS = "Gelman & Stern (2006), *Am. Stat.* 60, [doi:10.1198/000313006X152649](https://doi.org/10.1198/000313006X152649)"
AB = "Altman & Bland (1995), *BMJ* 311, [doi:10.1136/bmj.311.7003.485](https://doi.org/10.1136/bmj.311.7003.485)"
GH = ("Griliches & Hausman (1986), *J. Econometrics* 31, "
      "[doi:10.1016/0304-4076(86)90058-8](https://doi.org/10.1016/0304-4076(86)90058-8)")
RUBIN = "Rubin (1976), *Biometrika* 63, [doi:10.1093/biomet/63.3.581](https://doi.org/10.1093/biomet/63.3.581)"
WRW = "White, Royston & Wood (2011), *Stat. Med.* 30, [doi:10.1002/sim.4067](https://doi.org/10.1002/sim.4067)"
MENG = "Meng (1994), *Stat. Sci.* 9, [doi:10.1214/ss/1177010269](https://doi.org/10.1214/ss/1177010269)"
MT = ("Murphy & Topel (1985), *JBES* 3, "
      "[doi:10.1080/07350015.1985.10509471](https://doi.org/10.1080/07350015.1985.10509471)")
HOLM = "Holm (1979), *Scand. J. Stat.* 6, [JSTOR 4615733](https://www.jstor.org/stable/4615733)"
WL = ("Wasserstein & Lazar (2016), *Am. Stat.* 70, "
      "[doi:10.1080/00031305.2016.1154108](https://doi.org/10.1080/00031305.2016.1154108)")
SPIEG = "Spiegelhalter (2005), *Stat. Med.* 24, [doi:10.1002/sim.1970](https://doi.org/10.1002/sim.1970)"
ANSELIN = ("Anselin (1995), *Geogr. Anal.* 27, "
           "[doi:10.1111/j.1538-4632.1995.tb00338.x](https://doi.org/10.1111/j.1538-4632.1995.tb00338.x)")
SOLON = "Solon, Haider & Wooldridge (2015), *JHR* 50, [doi:10.3386/w18859](https://doi.org/10.3386/w18859)"
CDC = "CDC, [HIV diagnoses, deaths and prevalence](https://www.cdc.gov/hiv-data/nhss/hiv-diagnoses-deaths-prevalence.html)"
FPP = "Hyndman & Athanasopoulos (2021), *Forecasting: Principles and Practice*, 3rd ed., [otexts.com/fpp3](https://otexts.com/fpp3/)"
HK = ("Hyndman & Koehler (2006), *IJF* 22, "
      "[doi:10.1016/j.ijforecast.2006.03.001](https://doi.org/10.1016/j.ijforecast.2006.03.001)")
PT = ("Pustejovsky & Tipton (2018), *JBES* 36, "
      "[doi:10.1080/07350015.2016.1247004](https://doi.org/10.1080/07350015.2016.1247004)")
SST = ("Santos Silva & Tenreyro (2010), *Econ. Lett.* 107, "
       "[doi:10.1016/j.econlet.2010.02.020](https://doi.org/10.1016/j.econlet.2010.02.020)")
CGZ = ("Correia, Guimarães & Zylkin (2026), *Econometric Rev.* 45, "
       "[doi:10.1080/07474938.2026.2673989](https://doi.org/10.1080/07474938.2026.2673989)")
MARSCH = "Marschner (2011), *R Journal* 3, [doi:10.32614/RJ-2011-012](https://doi.org/10.32614/RJ-2011-012)"
XM = ("Xie & Meng (2017), *Stat. Sinica* 27, "
      "[doi:10.5705/ss.2014.067](https://doi.org/10.5705/ss.2014.067)")
BR = "Barnard & Rubin (1999), *Biometrika* 86, [doi:10.1093/biomet/86.4.948](https://doi.org/10.1093/biomet/86.4.948)"
NIST = "NIST (2015), FIPS 180-4, [Secure Hash Standard](https://www.nist.gov/publications/secure-hash-standard)"

# (id, finding, decision, where in this manual, record, sources)
REGISTER = [
    ("A01", "Release and data provenance did not match everywhere.",
     "Website quotes the current release; the front page names the data release when every file matches its "
     "manifest.", "Front page", "D-79", [NASEM]),
    ("A02", "Losing significance with county fixed effects does not show there is no within-county association.",
     "Say \"consistent with differences between counties\"; report both slopes and intervals.", "6, 13",
     "D-79, D-80", [LOVELL, GS, AB, GH]),
    ("A03", "The 1-case and 4-case settings do not bound a slope or an index.",
     "Called scenarios, not bounds; they bracket a rate or a mean of rates only.", "10", "D-78", [LOVELL]),
    ("A04", "Imputation results are conditional on the model; the fit reports no convergence.",
     "Assumptions stated (2024 STI forecasts as inputs; sampler approximations). Every model is checked; "
     "separated zeros are left out, and a Newton fallback and a positives rule for year effects made every "
     "model converge in the configurations tested (Minnesota's default run had crashed).", "10; Methods M2", "D-78, D-81, D-82", [RUBIN, WRW, MENG, SST,
                                                                                            CGZ, MARSCH]),
    ("A05", "Forecast 2024 STI values are generated regressors.",
     "Stated; each run's 2008-2023 fit is quoted beside the main result.", "5, 6", "D-78", [MT]),
    ("A06", "A count of designs excluding zero is not a test when designs overlap.",
     "Overlap explained; Markov bound and Holm count reported.", "3, 6, 13", "D-78", [HOLM, WL]),
    ("A07", "The funnel's 5% benchmark ignores which counts are published.",
     "Benchmark recomputed given publication (about 4 of 46, against 25 observed).", "3", "D-78", [SPIEG, RUBIN]),
    ("A08", "Comparing significance across Moran's I scopes does not locate the clustering.",
     "Rules say \"consistent with, does not establish\" and require I > 0.", "9", "D-79", [ANSELIN, GS]),
    ("A09", "A published county's index still depends on the suppression setting.",
     "Explained, with Los Angeles's index under each setting.", "10", "D-78", [SOLON]),
    ("A10", "How denominators are recovered was not described.",
     "The four-step order is explained.", "3", "D-78", [CDC]),
    ("A11", "Weighted and unweighted skill scores have different targets.",
     "IDX-PERF-02 reworded.", "7", "D-79", [SOLON]),
    ("A12", "Slopes from different regions are in different units.",
     "Compare only after converting to rates.", "6", "D-79", [LOVELL]),
    ("A13", "A regional index can change because its counties change.",
     "Composition rules reworded; a membership field is deferred.", "5", "D-78", [SOLON, RUBIN]),
    ("A14", "The preferred forecast model need not beat the naive forecast.",
     "Naive is a benchmark, not a candidate; said so.", "5, 8", "D-78", [FPP, HK]),
    ("A15", "Possible look-ahead in the forecast back-test.",
     "Not found (tested); validation folds and the selection rule described.", "5, 8; Methods M3", "D-78", [FPP]),
    ("A16", "exp(RMSE) - 1 is not a percentage error; 95% intervals are nominal.",
     "Reworded in the manual, Methods M3 and the app; observed coverage reported.", "8; app", "D-78", [HK, FPP]),
    ("A17", "Only published county-years can be scored.",
     "Scored and skipped county-years stated.", "8", "D-78", [RUBIN, FPP]),
    ("A18", "Counts and terms mixed HIV diagnoses with prevalence.",
     "Counts split by measure; terms corrected.", "10", "D-79", [CDC, RUBIN]),
    ("A19", "Not every other county sits below 1 in the base year.",
     "\"Average below 1\".", "5", "D-79", [SOLON]),
    ("A20", "CR2 and imputation do not guarantee wider intervals or 95% coverage.",
     "\"Wider\" and \"honest\" removed; df and lambda shown beside every interval; low-df rule; coverage simulated "
     "on this run's designs ({cov}).", "3, 6, 10, 13; Methods M2, M6; app", "D-80", [PT, WRW, MENG]),
    ("A21", "The four-check grid is a tally, not a score.",
     "Labelled a tally of different questions.", "13", "D-79", [WL, GS]),
    ("A22", "A configuration hash identifies a run; it is not a reproduction package.",
     "Page 12 names what the R and Python scripts reproduce (first stated on the website).", "12; website", "D-79", [NASEM, NIST]),
]

# The auditor's residual notes on the summary of 2026-12-17 (audits/... Residual notes 12-17-26.md): D-83, 1.7.5.
# (id, note, fix, where, sources)
RESIDUAL = [
    ("R01", "Methods M2 still said the 1 / 2.5 / 4 settings bracket the results (A03).",
     "Scenarios: they bracket a rate or a mean of rates, not a slope or an index.", "Methods M2; PDF", [LOVELL]),
    ("R02", "Indexes are not linear in the counts: each is divided by an imputed base-year average.",
     "M2 says each completed panel is analysed first, then averaged; a test confirms it.", "Methods M2", [RUBIN]),
    ("R03", "Sharing variables does not make the imputation model congenial with every analysis.",
     "The congeniality claim is withdrawn; M2 says only that the model keeps the analyses' variables.",
     "Methods M2", [MENG, XM]),
    ("R04", "Overlap alone does not make many false alarms more likely, or one less likely (A06).",
     "The count's distribution depends on how the designs depend on each other; Markov and Holm kept.",
     "3, 6, 13", [HOLM]),
    ("R05", "Lambda is the between-imputation share of the variance, not the share imputed (A20).",
     "Relabelled and defined beside the table.", "7, 10; app; PDF", [BR]),
    ("R06", "The README's reproduction claims went beyond the A22 decision.",
     "README and website: a hash identifies a record; what each script reproduces.", "README; website", [NASEM]),
]

# The follow-up audit's qualifications of the A04 fix (its section 4.4, 2026-12-17): D-84, 1.7.6.
# (topic, qualification, fix, where, sources)
FOLLOWUP = [
    ("Separation", "Along a separating direction the likelihood approaches a finite supremum that no finite "
     "coefficient attains.", "Corrected in M2 and the code's documentation.", "Methods M2", [SST, CGZ]),
    ("Concavity", "The log-likelihood is strictly concave in the coefficients only when the design has full rank.",
     "Stated; convergence is described as tested, not proved.", "Methods M2", [MARSCH]),
    ("Convergence", "Convergence in the tested assignments does not establish it for every custom assignment; the "
     "coarse dispersion grid is capped at 25 iterations by design.", "\"Always converges\" and \"every model\" "
     "replaced by what was tested; the cap is stated.", "10, 17; Methods M2", [MARSCH]),
    ("Positives rule", "Enough positive county-years for year effects is a rule of thumb, not an identification "
     "condition.", "Stated.", "Methods M2", [SST]),
]

# Zenodo concept DOI of the technical report on the audit (all versions). Also on the website project page.
REPORT_DOI = "10.5281/zenodo.25364020"


def build(M, F, c):
    cov = f"{F['cov_min']:.1%} to {F['cov_max']:.1%} across {F['cov_n']} cases"
    M.page(17, "Audit findings and decisions", source="")
    M.md(f"""
An independent methodological audit of this manual (2026-12-14) raised 22 findings, A01 to A22. Each was checked
against the code or recomputed before a decision, and every decision was made by the project's author. Releases 1.7.1
to 1.7.3 changed only what the manual and the app *say*. Release 1.7.4 (A04) changes how an imputation model is fitted,
but only for models that had failed to converge or could not be fitted; no other estimator, default, sample or
published number changed, and the configuration hashes of the California examples are the same throughout.
Release 1.7.5 corrects the wording behind six residual notes the auditor sent on the summary of these decisions
(R01 to R06, below), and release 1.7.6 adds the qualifications the auditor's follow-up review asked of the A04 fix.
The full review, with the
code traces and recomputations behind each line, is in the repository's `audits/` folder; the decisions are D-78 to D-83
in `docs/DECISIONS.md`, with D-84 for release 1.7.6. The sources are the ones the audit cited for each finding, and for A04 also the three behind
its fix.

A technical report describes how the audit was run and governed: Meyer, S. (2026). *Governing AI-assisted development
of a research instrument: a role-separated methodological audit of Shiny-HIV, releases 1.7.0 to 1.7.6*. Zenodo.
[https://doi.org/{REPORT_DOI}](https://doi.org/{REPORT_DOI}) (all versions; resolves to the latest).

> **Questions about a finding or a decision?** Contact Seth Meyer through
> [seth-meyer.github.io](https://seth-meyer.github.io/) or open an issue at
> [github.com/seth-meyer/Shiny-HIV](https://github.com/seth-meyer/Shiny-HIV/issues).
""")
    head = "| | Finding | Decision | Chapter | Record | Sources |\n|---|---|---|---|---|---|\n"
    rows = []
    for i, f, d, where, rec, src in REGISTER:
        d = d.format(cov=cov)
        rows.append(f"| {i} | {f} | {d} | {where} | {rec} | {'; '.join(src)} |")
    M.md(head + "\n".join(rows))
    M.md("**Residual notes (release 1.7.5, D-83).** After reading a summary of the decisions above, the auditor "
         "sent six further notes. All six held when checked, and all are about wording; no number changed.")
    rhead = "| | Note | Fix | Chapter | Sources |\n|---|---|---|---|---|\n"
    M.md(rhead + "\n".join(f"| {i} | {n} | {fx} | {where} | {'; '.join(src)} |"
                            for i, n, fx, where, src in RESIDUAL))
    M.md("**Qualifications of the A04 fix (release 1.7.6, D-84).** The auditor's follow-up review accepted the "
         "convergence fix for the configurations tested and asked that its description claim no more than that. "
         "All are about wording; no number changed.")
    fhead = "| | Qualification | Fix | Chapter | Sources |\n|---|---|---|---|---|\n"
    M.md(fhead + "\n".join(f"| {t} | {q} | {fx} | {where} | {'; '.join(src)} |"
                            for t, q, fx, where, src in FOLLOWUP))
