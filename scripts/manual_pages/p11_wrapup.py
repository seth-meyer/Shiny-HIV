"""
scripts/manual_pages/p11_wrapup.py -- pages 11-13 of the manual: the Methods map (page 11), reports and
reproducibility (page 12), and the capstone, an interpretation checklist with a worked write-up (page 13).

# R: three child documents of one R Markdown book; the figures are plotly::plot_ly() calls on the cached results.
"""
from __future__ import annotations

from stif.config import SUPPRESSION_MODES

from .common import K_SMALL, bullets, details, qa_table, rule_table
from .p00_front import SOFTWARE_DOI

GLOSSARY = [
    ("Configuration record", "The settings and data fingerprints of a run, saved as JSON beside every PDF; its "
     "SHA-256 gives the configuration hash (D-15)."),
    ("Data fingerprint", "The SHA-256 of a data file's bytes; any change to the file changes it (D-59)."),
    ("Interpretation checklist", "The questions to answer before writing a sentence about a result (page 13)."),
    ("Multiple testing", "Looking at many results and noticing the ones that cross a threshold: some will by chance."),
    ("Design (checks grid)", "Page 13 colours each of the 24 designs by how many of four checks it passes."),
]


def _facts(F, c) -> dict:
    """Numbers only this page needs, computed from the cache (never typed in).
    # R: a named list from the cached run"""
    from . import fig_wrapup as fw
    run = c["run"]
    cfg, res, pc = run["cfg"], run["res"], run["pc"]
    d = fw.design_checks(res, pc)
    ci = res["county_index"]
    la = float(ci[(ci["fips"] == "06037") & (ci["disease"] == "hiv_prevalence") & (ci["year"] == cfg.base_year)]["w"].iloc[0])
    return {"d": d, "cfg": cfg, "la_index": la, "res": res, "pc": pc,
            "mode_label": SUPPRESSION_MODES[F["mode"]], "forecast_kind": cfg.sti_forecast,
            "pass_counts": d["passes"].value_counts().sort_index().to_dict(),
            "n_all4": int((d["passes"] == 4).sum()), "best": int(d["passes"].max()),
            "n_best": int((d["passes"] == d["passes"].max()).sum()),
            "n_loo_ok": int(d["c3"].sum()), "n_skill": int(d["c4"].sum()), "expected": 0.05 * len(d)}


def _add(M, rules, qa):
    """Register page rows with the collected rule and question tables (page 14, 15) and show them behind a click."""
    M.rules += [(M.section, r) for r in rules]
    M.qa += [(M.section, q) for q in qa]
    M.md(details("Reference: interpretation rules and common questions for this page",
                 "**Interpretation rules.**\n\n" + rule_table(rules) + "\n\n**Questions users ask.**\n\n" + qa_table(qa)))


def build(M, F, c):
    """Append pages 11, 12 and 13.
    # R: purrr::walk(list(page11, page12, page13), \\(f) f(M, F, c))"""
    W = _facts(F, c)
    _page11(M, F, c, W)
    _page12(M, F, c, W)
    _page13(M, F, c, W)


# =====================================================================================================================
# 11. Methods
# =====================================================================================================================
def _page11(M, F, c, W):
    M.page(11, "Methods: where every formula lives",
           "The app's **Methods** tab shows every model, assumption and formula, in twelve sections, M1 to M12. The same "
           "text is the mathematical appendix of every PDF (tick **Include the mathematical appendix**) and the file "
           "`docs/METHODS.md`. All three are generated from one source, `stif/methods.py`, so they cannot disagree "
           "(D-16). This manual points to those sections and does not repeat the formulas. This page is a reader's map: "
           "for each section, the question it answers and the pages of this manual that use it.",
           source="Data facts, not a run: no configuration hash.")
    rows = [
        ("M1", "Data, notation and denominators", "What is a rate here, and per what population?",
         "9 (population sources), 10 (data and suppression)"),
        ("M2", "Observation status, censored counts and multiple imputation",
         "What does *suppressed* mean for HIV, and how does each **Suppressed HIV county-years** setting treat it?",
         "10 (the toggle), 5-7 (every STI Index result depends on it)"),
        ("M3", "Forecasting models", "How are Ridge, LASSO and elastic net fitted, tested and compared with the naive "
         "forecast?", "8 (Forecasts); 5 (the 2024 STI values)"),
        ("M4", "Spatial weights and spatial autocorrelation", "Who counts as a neighbour, and are nearby counties more "
         "alike than chance?", "8 (Spatial diagnostics), 9 (Moran's I)"),
        ("M5", "The STI and HIV indexes", "What is an index of 2, a regional index, and what changes with the base year "
         "and weighting?", "5 (Regions, Trends, Levels & map)"),
        ("M6", "Regressions of the HIV index on the STI index", "How is the slope estimated, how is its interval "
         "computed with few counties, and does it survive county fixed effects and dropping a county?",
         "6 (Regressions, Pooled OLS, Two-way fixed effects, Robustness)"),
        ("M7", "Index performance: the predictive check", "Does last year's STI index improve next year's HIV "
         "prediction over carrying last year forward?", "7 (Index performance)"),
        ("M8", "Assumptions and limitations", "What does the app assume, and what can it never say?",
         "13 (checklist and misreadings); every *What it cannot tell you* list"),
        ("M9", "Index OLS (retired)", "What happened to Index OLS?", "7 (Index LASSO)"),
        ("M10", "Pooled OLS by region: county-years, one STI index at a time", "What is the slope with no year "
         "effects, one STI at a time?", "6 (Pooled OLS by region)"),
        ("M11", "Index LASSO: lag selection and prediction of the HIV index", "Which past years predict an index, and do "
         "past STI indexes help to predict the HIV index?", "7 (Index LASSO)"),
        ("M12", "Suggested regions", "How does the app suggest regions, and why are slopes unreliable when the regions "
         "were drawn on HIV rates?", "5 (Choosing regions)"),
    ]
    M.md("**Section by section.**\n\n| Section | Title (as in the Methods tab) | The question it answers | Pages that use it |\n"
         "|---|---|---|---|\n" + "\n".join(f"| {a} | {b} | {q} | {p} |" for a, b, q, p in rows))
    M.callout("How to use it", "Read the matching page of this manual first, then the Methods section when you need "
              "the formula, for a methods paragraph or to answer a reviewer. The sub-headings inside the sections "
              "(for example *CR2 with Satterthwaite degrees of freedom* and *Wild cluster restricted bootstrap-t* in M6) "
              "name the exact procedure a result used.")
    M.code("# The twelve Methods sections and their sub-headings, read from stif/methods.py (what the Methods tab shows)\n"
           "# R: purrr::map(sections, \\(s) tibble::tibble(section = s$title, blocks = length(s$blocks)))\n"
           "import re as _re\n"
           "_src = (ROOT / 'docs' / 'METHODS.md').read_text()\n"
           "pd.DataFrame([(m.group(1), m.group(2)) for m in _re.finditer(r'^## (M\\d+)\\. (.+)$', _src, _re.M)],\n"
           "             columns=['section', 'title'])")
    M.check([("A reviewer asks how the interval of a slope was computed with only six counties in a region. Where do "
              "you look?", "Methods M6, the sub-sections on CR2 with Satterthwaite degrees of freedom and on choosing "
              "the inference method. M8 lists few clusters as a limitation."),
             ("Which section explains why the unweighted and population-weighted indexes are compared on the rate "
              "scale?", "M7, Index performance: the predictive check."),
             ("Does editing `docs/METHODS.md` change the PDF appendix?", "No. The file is generated from "
              "`stif/methods.py`, the single source (D-16); edit the source and regenerate.")])


# =====================================================================================================================
# 12. Reports and reproducibility
# =====================================================================================================================
def _page12(M, F, c, W):
    H = F["h_ix"]
    M.page(12, "Reports and reproducibility",
           "A result is only useful if someone else, or you in a year, can get it back. The app gives every run a "
           "12-character **configuration hash**, writes a PDF with the settings printed in it, and can export the "
           "numbers and the code behind it. This page explains what the hash is, what changes it, and how to "
           "cite and re-create a run.", source=f"Configuration {H}.")
    M.sub("How to cite the software",
          f"Cite Shiny-HIV itself by its Zenodo DOI, [{SOFTWARE_DOI}](https://doi.org/{SOFTWARE_DOI}), with the app "
          f"version printed at the top of this manual. The DOI covers every version and resolves to the latest; "
          f"Zenodo lists each version's own DOI. A result is cited by its run, as below.")
    M.sub("How to cite a run: the configuration hash",
          f"Every PDF carries a **configuration hash** in every page footer and in its PDF metadata (D-15). It is the "
          f"first 12 characters of the SHA-256 of the run's *configuration record*: the settings (state, counties, "
          f"regions, base year, weighting, suppression mode, model specifications, evaluation period) plus a "
          f"fingerprint of every data file. The California example here is **{H}** (app version {F['app_version']}). "
          f"Cite the hash and the app version together, for example: *\"STI Index run {H}, Shiny-HIV {F['app_version']}.\"* "
          f"The same settings on the same data files give the same hash on any computer. The other runs used in this "
          f"manual are {F['h_lasso']} (Index LASSO), {F['h_pool']} (pooled OLS) and {F['h_fc']} (forecasts).")
    M.sub("What changes a hash",
          f"Anything in the record changes the hash: a different base year, suppression mode, regional assignment, "
          f"weighting, population source or inference method, **and** any change to the *contents* of a data file "
          f"(D-59). The record also includes the time of the run and the label of where the data were read from, but "
          f"these are deliberately left out of the hash, so re-running the same settings does not change it.\n\n"
          f"**A new data release gives a new hash.** The same settings were archived as run `3a9da21e9bdf` (app "
          f"1.4.0). Run today with the same settings, it has configuration hash **{H}**. The settings are the same; the hash "
          f"differs because it now fingerprints the contents of every data file (D-59) and records the two-way model "
          f"(D-60). A hash is therefore a statement about settings and data together, not about settings alone. When "
          f"you cite a run, cite its own hash and do not expect an older or newer version of the app to reproduce it.")
    M.code("# The cached run's configuration record: its top-level settings (data fingerprints shortened to 10 characters)\n"
           "# R: tibble::enframe(jsonlite::read_json('record.json')) with the long fields summarised\n"
           "from manual_pages.fig_wrapup import record_table\n"
           "record_table(cache['rec'])")
    M.md(f"**How to read it.** Each row is one field of the record. The row `config_hash` ({H}) is computed from the "
         "other rows except those marked *not hashed*. The `data_versions` row lists the SHA-256 fingerprints "
         "of the data files; if you change one byte of one file, its fingerprint changes and so does the hash. The "
         f"index base year ({F['base']}), the suppression mode (*{W['mode_label']}*) and the regions are the settings "
         "page 13's checklist asks you to state in every write-up. *(Configuration " + H + ".)*")
    M.practice("Choose what changes (`'nothing'`, `'base year'`, `'suppression mode'`, `'weighting'`, `'one data file'`, "
               "`'generation time'` or `'data release label'`) and see whether the hash of this run would change. The "
               "cell uses the app's own hash function on an edited copy of the record; nothing is run or saved.",
               "# P12_CHANGE: edit this to see what changes a hash\n"
               "# R: digest::digest(jsonlite::toJSON(edited_record, auto_unbox = TRUE), algo = 'sha256')\n"
               "P12_CHANGE = 'base year'\n"
               "from manual_pages.fig_wrapup import hash_after\n"
               "_new, _what = hash_after(cache['rec'], P12_CHANGE)\n"
               "_old = cache['rec']['config_hash']\n"
               "print(f'Change: {_what}.')\n"
               "print(f'Hash of the run: {_old}.  Hash after the change: {_new}.')\n"
               "print('The hash changes: this would be a different run (or different data), cited under a different hash.'\n"
               "      if _new != _old else 'The hash does not change: this is not part of what the hash covers.')")
    M.sub("Restoring a run",
          "**Restore a run from its configuration hash** (bottom of the left panel): paste a hash (or a PDF footer "
          "line or file name) and press **Fill in settings**; the app fills in every setting of that run, state "
          "included, so you can press **Compute index** and get it back (D-58). It reads the **local `reports/` "
          "archive only**: the record must have been saved by a copy of the app on *your* computer.\n\nA hash from a "
          "paper or a colleague cannot be restored unless you have their JSON record; the archived `3a9da21e9bdf` "
          "restores only on the computer that archived it. The live public server keeps no archive "
          "(`SHINY_HIV_REPORT_ARCHIVE=off`), but each PDF it builds still carries its record and hash. After a "
          "restore the app compares the data files with the record and says if any differ.\n\n"
          "If you need to share a run, share the PDF (its record is inside) and the reproduction code below, not "
          "the hash alone.")
    M.sub("What you can take away from a run",
          bullets(["**Build PDF report**: the report, with a configuration summary and the full record always included. "
                   "The report areas let you tick sections (*a la carte*, D-46): a section left out is neither computed "
                   "nor drawn, and the hash is the same whichever sections are ticked, except **Index LASSO** and **Pooled OLS**, "
                   "whose own settings enter the record when their results are in the report (D-54, D-85).",
                   "**Report Assets (.zip)**: the same report as Quarto source (`report.qmd`), every figure as a PNG "
                   "and the numbers behind every table as CSV (D-32, D-37). Use it to rebuild or restyle the report "
                   "by hand, or to take a table into your own paper; the CSVs hold numbers at full precision, not "
                   "formatted text.",
                   "**Download reproduction code (.zip)**: standalone Python and R scripts that rebuild the report's "
                   "tables, figures and results outside the app (D-29). They import nothing from the app, check each "
                   "data file against the report's checksum and carry the report's hash.",
                   "**What each language reproduces**: the Python scripts reproduce every run, including the default "
                   "imputation mode, by pooling the imputations that come with the report (`imputations.csv`) rather "
                   "than drawing new ones. The R scripts reproduce forecast runs, and STI Index runs that exclude "
                   "suppressed counts or set them to 1, 2.5 or 4 cases, to rounding. Their imputation path is not "
                   "written yet, so in the default mode they stop and say so.",
                   "**Download parquet_data.zip**: every data file the app reads, which the reproduction scripts need.",
                   "**The command line**: `uv run python scripts/make_report.py index --state CA --code python r` "
                   "builds the same PDF as the app for the same settings, with the same hash (D-21)."]))
    M.callout("A reproducible write-up", f"Send a collaborator the PDF (or Report Assets), the reproduction code and "
              f"parquet_data.zip. They need no copy of the app. In your methods paragraph give: the configuration hash "
              f"({H}), the app version ({F['app_version']}), the base year ({F['base']}), the regions, the suppression "
              f"mode and the inference method.")
    rules = [("RPT-HASH-01", "stif/restore.py check(old, new): every setting equal, hash differs only by data_versions, "
              "hash stamp or regression_twfe", "Every setting of {cited_hash} is reproduced; the new hash {config_hash} "
              "differs because data files are fingerprinted by content (D-59) and the two-way model is now recorded "
              "(D-60).", "stif/restore.py; D-58, D-59, D-60"),
             ("RPT-HASH-02", "stif/restore.py data_changed(rec) is not empty", "These data files differ from the ones "
              "the run used: {files}; results may differ from the cited run.", "stif/restore.py; D-59"),
             ("RPT-ARC-01", "config.REPORT_ARCHIVE is False", "This copy does not archive reports: the PDF carries "
              "its record and hash, but the run cannot be restored from the hash here.", "stif/reports.py archive; D-58")]
    qa = [("Q-RPT-07", "How do I cite a run?", "Give the configuration hash and the app version. The hash covers "
           "the settings and the data files.", "RPT-HASH-01"),
          ("Q-RPT-08", "Why does my re-run not have the hash I cited?", "Every setting of {cited_hash} is "
           "reproduced; the new hash {config_hash} differs because data files are fingerprinted by content (D-59) "
           "and the two-way model is now recorded (D-60).", "RPT-HASH-01"),
          ("Q-RPT-09", "Can I restore a run from its hash on the public server?", "This copy does not archive "
           "reports: the PDF carries its record and hash, but the run cannot be restored from the hash here.",
           "RPT-ARC-01"),
          ("Q-RPT-10", "What do I send a collaborator so they can reproduce my numbers?", "The PDF, the "
           "reproduction code and parquet_data.zip; they carry the same hash.", "RPT-HASH-01")]
    _add(M, rules, qa)
    M.check([("Run `3a9da21e9bdf` was archived on 2026-11-25 and you re-run its settings today. What hash do you get, "
              "and is something wrong?", f"You get {H}. Nothing is wrong: the hash now fingerprints the contents of the data files "
              f"(D-59) and records the two-way model (D-60), so the same settings give a new hash."),
             ("You tick only the *Trends* section before building the PDF. Does the hash change?", "No. The hash "
              "covers settings and data, not which sections are ticked (D-46)."),
             ("A colleague sends you only the hash of their run. Can **Fill in settings** restore it?", "Only if their "
              "record is in your local `reports/` folder. The restore reads that archive and nothing else (D-58).")])


# =====================================================================================================================
# 13. Putting it together
# =====================================================================================================================
def _page13(M, F, c, W):
    H, base = F["h_ix"], F["base"]
    nd = F["n_designs"]
    M.page(13, "Putting it together: an interpretation checklist and a worked write-up",
           "The earlier pages explain each panel one at a time. This page is for the moment you sit down to write "
           "about a result. It gives you a checklist to run first, a table of the most common misreadings, a short "
           "worked results paragraph for California with the reason each sentence is phrased as it is, and a cell "
           "where you practise the same phrasing for any design. Nothing here is new analysis: every number comes "
           "from the run on the earlier pages.", source=f"Configuration {H}.")

    # ---- (a) the checklist ----------------------------------------------------------------------------------------
    M.sub("Before you write a sentence about a result",
          f"Ask these questions in order. The middle column is the answer for the California example "
          f"(configuration {H}).")
    cl = [("Which base year?", f"Base year {base}. An index of 1 means a region's own {base} average.",
           "Page 5, *Trends* and *Regions*; the header line of the app"),
          ("Which regions, and how many counties in each?", f"{F['regions']}; {F['n_assigned']} of {F['n_counties']} "
           f"counties assigned. The smallest region is {F['smallest'][0]} with {F['smallest'][1]} counties"
           + (f", below the manual's small-region line of {K_SMALL} counties." if F["smallest"][1] < K_SMALL else
              f", not below the manual's small-region line of {K_SMALL} counties."),
           "Page 5, *Regions*; rule IDX-RGN-03"),
          ("Which suppression setting, and how much rests on imputation?",
           f"{W['mode_label']} ({F['M']} imputations, {F['n_imputed']} county-years imputed). The largest share "
           f"of a slope's uncertainty that comes from the imputation: {F['max_lambda']}.",
           "Page 10, *What the suppression toggle changes for this measure*; page 6, rule IDX-REG-05"),
          ("Does the 95% interval exclude zero?", f"For {F['n_sig']} of {nd} designs.",
           "Page 6, *Regressions: Slopes and intervals*"),
          ("How many designs were tested?", f"{nd} (4 regions x 2 HIV measures x 3 STIs). At 5% about "
           f"{W['expected']:.1f} would exclude zero by chance alone if nothing were going on.",
           "Page 6; the multiple-testing pane below"),
          ("Does it survive county fixed effects?", f"Intervals that exclude zero: {F['n_sig']} with year effects, "
           f"{F['tw_sig']} with county and year effects; {F['tw_same']} of {F['tw_n']} slopes keep their sign.",
           "Page 6, *Two-way fixed effects: county and year*"),
          ("Does one county carry the result?", f"Dropping one county moves slopes most often for {F['infl']}. "
           + ("One design changes sign when a single county is dropped." if F["ex_loo"] else
              "No design changes sign when one county is dropped."),
           "Page 6, *Robustness*; rule IDX-ROB-01"),
          ("Is it association, or a claim of effect?", "Association only. The app never estimates causal effects; "
           "diagnoses are not incidence.", "Page 13 misreadings below; Methods M8"),
          ("Does it hold in the population-weighted check?", f"Median skill {F['perf']['unw']:+.3f} unweighted, "
           f"{F['perf']['wtd']:+.3f} weighted; weighting improves skill in {F['perf']['better']} of {F['perf']['n']}.",
           "Page 7, *Index performance*"),
          ("Is the 2024 STI value a forecast?", "Yes, when 2024 STI values are included: they are model forecasts, not "
           "measurements, and add no independent information."
           + (f" Here the 2024 STI values are the regional back-test winners ({F['model_counts']})."
              if W["forecast_kind"] == "ml" else " Here they come from pooled OLS on the prior year."),
           "Page 5, *2024 STI forecast models that won*; page 8"),
          ("Does the forecast model beat the naive one?", (f"Not everywhere: {'; '.join(F['naive_wins'])}."
                                                            if F["naive_wins"] else "In every region and STI."),
           "Page 5; page 8, *Model comparison*"),
          ("Which configuration produced the number?", f"{H}, app version {F['app_version']}.",
           "Page 12; every PDF footer")]
    M.md("| # | Question | California example | Where to check in this manual |\n|---|---|---|---|\n"
         + "\n".join(f"| {i} | {q} | {a} | {w} |" for i, (q, a, w) in enumerate(cl, 1)))

    # ---- (b) common misreadings -----------------------------------------------------------------------------------
    M.sub("Common misreadings and the correct reading", "")
    mis = [("An index of 2 means twice as many cases.",
            f"It means the *rate* is twice the region's {base} average rate. Cases, population and rates are different "
            f"things, and the index is relative to {base}, not to last year."),
           (f"Every county's index is 1 in {base}.",
            f"Only the *regional* index is exactly 1 in {base}. Individual counties start wherever they started: some "
            f"are far above 1."),
           ("The slope shows STIs raise HIV.",
            "The slope is a descriptive association: counties with a higher STI index also tended to have a higher HIV "
            "index. The app does not estimate effects (Methods M8)."),
           ("A region with a bigger slope has a bigger HIV problem.",
            "Slopes are in index units. They say how HIV and STI indexes move together, not how large either level is. "
            "To compare levels across regions use the *Statewide base* index on *Levels & map*."),
           ("A suppressed county has zero cases.",
            "Suppressed means 1-4 cases. It is a different status from a published zero, and the suppression setting "
            "decides how it enters the analysis."),
           (f"A significant slope in one of {nd} designs is a finding.",
            f"With {nd} designs tested, about {W['expected']:.1f} would exclude zero by chance if nothing were going on. "
            "Report how many were tested and how many were clear."),
           ("An interval that includes zero means there is no association.",
            f"It means the data cannot tell the direction. A small region (here {F['smallest'][0]} has "
            f"{F['smallest'][1]} counties) gives wide intervals: absence of evidence is not evidence of absence."),
           ("The association holds in Los Angeles, so it holds for people in Los Angeles.",
            "The regressions compare counties. A pattern across counties says nothing about the people in them "
            "(the ecological fallacy)."),
           ("A significant slope with year effects holds within counties over time.",
            f"Year effects compare counties in the same year. Only the county and year (two-way) result speaks to "
            f"change within counties: here {F['tw_sig']} of {F['tw_n']} intervals exclude zero there."),
           ("The forecast model beats the naive forecast.",
            ("Not always: " + "; ".join(F["naive_wins"]) + ". Check the RMSE against the naive forecast before "
             "reporting a model as an improvement.") if F["naive_wins"] else
            "Check RMSE against the naive forecast in every region before saying so."),
           ("The 2024 STI value is a measurement.",
            "It is a model forecast. Report which 2024 values were forecast, and do not treat them as extra data."),
           ("HIV diagnoses measure new infections.",
            "Diagnoses move with testing and reporting as well as transmission; 2020 (COVID-19) disrupted testing "
            "everywhere. They are not incidence.")]
    M.md("| Misreading | Correct reading |\n|---|---|\n" + "\n".join(f"| {a} | {b} |" for a, b in mis))

    # ---- (c) worked write-up ---------------------------------------------------------------------------------------
    M.sub("A worked write-up",
          "Here is a results paragraph a medical researcher could put in a paper, built only from the California run, "
          "followed by the reason each sentence is phrased as it is. Copy the pattern, not the numbers.")
    tw_txt = ("no interval excluded zero" if F["tw_sig"] == 0 else f"{F['tw_sig']} of {nd} intervals excluded zero")
    loo_txt = (f"One design changed sign when a single county was dropped ({F['ex_loo']})."
               if F["ex_loo"] else "No design changed sign when any single county was dropped; the counties whose "
               f"removal moved slopes most were {F['infl']}.")
    para = (f"We described the association between county HIV and STI rates in California ({F['n_assigned']} counties in "
            f"{F['n_regions']} regions: {F['regions']}), expressing each rate relative to its region's {base} average "
            f"(base year {base}). Suppressed HIV counts (1-4 cases; {F['n_imputed']} county-years) were multiply imputed "
            f"({F['M']} imputations). In regressions of the HIV index on one STI index with year fixed effects, the slope "
            f"was positive in {F['n_positive']} of {nd} designs (region, HIV measure and STI) and its 95% interval "
            f"excluded zero in {F['n_sig']} ({F['n_sig_hiv_diagnoses']} for HIV diagnoses, {F['n_sig_hiv_prevalence']} "
            f"for HIV prevalence). The clearest was {F['ex_sig']}. When county fixed effects were added, "
            f"{tw_txt}, and {F['tw_same']} of {F['tw_n']} slopes kept their sign. These associations are consistent "
            f"with lasting differences between counties; the data do not establish an association within counties over "
            f"time. {loo_txt} "
            f"As a predictive check, the lagged STI index improved one-year-ahead HIV predictions over carrying last "
            f"year forward by a small median skill of {F['perf']['unw']:+.3f} ({F['perf']['years']}), and did not do so in "
            f"{F['perf']['neg_unw']} of {F['perf']['n_unw']} designs. These are descriptive associations between "
            f"counties, not estimates of the effect of any infection on another, and HIV diagnoses are not incidence. "
            f"(Configuration {H}, Shiny-HIV {F['app_version']}.)")
    M.md("> " + para)
    why = [f"*\"relative to its region's {base} average (base year {base})\"*: an index has no meaning without its base year "
           "and base.",
           f"*\"({F['n_assigned']} counties in {F['n_regions']} regions: ...)\"*: readers need the regions and their "
           "sizes to judge how stable the intervals are.",
           f"*\"multiply imputed ({F['M']} imputations)\"*: the suppression setting changes the numbers, so it is stated "
           "with the data.",
           f"*\"positive in {F['n_positive']} of {nd} designs ... excluded zero in {F['n_sig']}\"*: says how many designs "
           "were tested and how many were clear, instead of reporting only the clearest.",
           f"*\"The clearest was ...\"*: the best result is named as the best of {nd}, with its interval.",
           "*\"consistent with lasting differences between counties; the data do not establish ...\"*: the "
           "year-effects result compares counties; the two-way result is the one that speaks to change within "
           "counties. A two-way interval that includes zero is why the sentence says *do not establish*, not *there is "
           f"none* (here the two-way interval is wider in {F['tw_wider']} of {F['tw_cmp']} designs and narrower in the "
           "rest).",
           "The leave-one-county-out sentence: tells the reader whether a few counties (large ones such as Los Angeles) "
           "carry the result.",
           "*\"predictive check ... median skill\"*: a modest number, reported as such, with the count of designs where it "
           "did not help; no claim that the STI index forecasts HIV.",
           "*\"descriptive associations ... not estimates of the effect ...\"*: the app never estimates causal effects "
           "(Methods M8); the word *incidence* is avoided because diagnoses are not incidence.",
           "*\"Configuration ...\"*: lets a reader tie every number back to one run (page 12)."]
    M.md("**Why each sentence is phrased as it is.**\n\n" + bullets(why))

    # ---- (d) sentence builder --------------------------------------------------------------------------------------
    M.sub("Practice: the sentence builder",
          "Page 14 lists the *interpretation rules*: a condition the app can check on its own output and the sentence it "
          "would show. The planned **What does this tell me?** button would apply those rules to the design you are "
          "looking at. The cell below does exactly that for one design of the cached California run: it checks "
          "each rule and prints the sentences that fire, filled in with the run's numbers. Change the three settings and "
          "run it again.")
    M.practice("Edit `P13_REGION` (`'R1'` to `'R4'`), `P13_HIV` (`'hiv_diagnoses'` or `'hiv_prevalence'`) and `P13_STI` "
               "(`'chlamydia'`, `'gonorrhea'` or `'syphilis'`). Try R3, HIV diagnoses, gonorrhea (clear with year "
               "effects), then R2, HIV prevalence, chlamydia (wide interval; sign flips with county effects).",
               "# P13_*: the design to write about; prints the rule sentences that apply to it\n"
               "# R: purrr::keep(rules, \\(r) r$condition(design)) |> purrr::map_chr(\\(r) glue::glue(r$template))\n"
               "P13_REGION = 'R3'\n"
               "P13_HIV = 'hiv_diagnoses'\n"
               "P13_STI = 'gonorrhea'\n"
               "from manual_pages.fig_wrapup import sentences\n"
               "_regions = list(cfg.regions)\n"
               "assert P13_REGION in _regions and P13_HIV in ('hiv_diagnoses', 'hiv_prevalence') and \\\n"
               "    P13_STI in ('chlamydia', 'gonorrhea', 'syphilis'), f'region must be one of {_regions}'\n"
               "print(f'Design: {cfg.region_label(P13_REGION)}, {LABEL[P13_HIV]} on {LABEL[P13_STI].lower()}; '\n"
               "      f'index base year {cfg.base_year}.\\n')\n"
               "for _rid, _s in sentences(res, cfg, P13_REGION, P13_HIV, P13_STI):\n"
               "    print(f'[{_rid}] {_s}\\n')\n"
               "print('Write-up reminder: state the base year, how many designs were tested and the configuration hash.')")
    M.md("**How to read it.** Each line begins with the rule that produced it (the ids are the ones in the rule tables on "
         "page 14). One design usually triggers two or three rules: one about the year-effects interval, one about "
         "county fixed effects, sometimes one about a small region or one county. Read them together: a sentence "
         "that says the interval excludes zero, followed by one that says the sign flips with county effects, "
         "is the honest summary of that design. *(Configuration " + H + ".)*")

    # ---- (e) checks grid -------------------------------------------------------------------------------------------
    M.sub("Teaching figure: how many checks does each design pass?",
          f"Each square is one of the {nd} designs. Its colour is the number of four checks it passes: (1) the 95% "
          "interval excludes zero with year effects, (2) it still does with county and year effects, (3) the slope "
          "keeps its sign when any one county is dropped, (4) the lagged STI index beats the naive forecast in the "
          "index-performance check (unweighted). Hover over a square for the list and the slope.")
    M.code("# The 24 designs coloured by the number of checks passed; hover lists each check\n"
           "# R: plotly::plot_ly(z = ~passes, type = 'heatmap')\n"
           "from manual_pages.fig_wrapup import design_checks, checks_grid\n"
           "p13_checks = design_checks(res, pc)\n"
           "checks_grid(p13_checks, cfg, cfg.base_year)")
    pc_ = W["pass_counts"]
    M.md(f"**How to read it.** Darker squares pass more checks. The count is a tally of four *different* questions "
         f"(is the interval clear of zero, does it survive county effects, does it survive dropping a county, does it "
         f"predict), not a grade: the checks are not equally strict, they are not independent, and passing three is "
         f"not three times the evidence of passing one. Read which checks a design passes. "
         f"**What this means for California.** "
         f"{W['n_all4']} of {nd} designs pass all four; the most any design passes is {W['best']} "
         f"({W['n_best']} designs). By number of checks passed: "
         + ", ".join(f"{v} designs pass {k} check{'' if k == 1 else 's'}" for k, v in pc_.items())
         + f". Check 1 is passed by {F['n_sig']} designs, check 2 by {F['tw_sig']}, check 3 by {W['n_loo_ok']} and check "
         f"4 by {W['n_skill']}. A result that passes only the first check is an association in a single specification "
         f"that is consistent with differences between counties: describe it as that, not as a finding about change "
         f"over time. *(Configuration {H}.)*")

    # ---- multiple testing pane ------------------------------------------------------------------------------------
    M.sub("Teaching figure: why the number of designs tested matters",
          "If there were no association at all and each design had a 5% chance of a false alarm, the chance of at least one "
          "design excluding zero would grow quickly with the number of designs tested. The curve assumes the designs are "
          "independent, which they are not (they share counties and years). How many false alarms overlapping "
          "designs give depends on how they depend on each other, so the curve is a reference, not the risk "
          "here. Either way the number tested must be reported. Drag the slider.")
    M.code("# Chance of at least one 'significant' design among n tested when nothing is going on (independent designs)\n"
           "# R: plotly::plot_ly(x = n, y = 1 - 0.95^n, type = 'scatter', mode = 'lines')\n"
           f"p13_nd = {nd}\n"
           "p13_n = np.arange(1, 61)\n"
           "p13_fig = go.Figure(go.Scatter(x=p13_n, y=1 - 0.95 ** p13_n, mode='lines+markers', name='chance of at least one',\n"
           "                               hovertemplate='%{x} designs tested: %{y:.0%}<extra></extra>'))\n"
           'p13_fig.add_vline(x=p13_nd, line_dash="dot", annotation_text=f"this run: {p13_nd} designs")\n'
           "p13_fig.update_layout(height=380, width=760, margin=dict(l=10, r=10, t=40, b=10),\n"
           "                      xaxis_title='designs tested', yaxis_title='chance of at least one false alarm',\n"
           "                      yaxis=dict(tickformat='.0%', range=[0, 1]), title=dict(text='Reporting only the clearest result', x=0),\n"
           "                      sliders=[dict(active=p13_nd - 1, currentvalue=dict(prefix='designs tested: '),\n"
           "                                    steps=[dict(label=str(n), method='relayout',\n"
           "                                                args=[{'shapes[0].x0': int(n), 'shapes[0].x1': int(n),\n"
           "                                                       'annotations[0].x': int(n),\n"
           "                                                       'annotations[0].text': f'{n} designs: {1 - 0.95 ** n:.0%}'}])\n"
           "                                           for n in p13_n])])\n"
           "p13_fig")
    M.md(f"**How to read it.** The dotted line starts at the {nd} designs of this run; the slider moves it and its label "
         f"gives the chance for that many designs. With one design the chance is 5%; with {nd} designs, if they were "
         f"independent, it would be {1 - 0.95 ** nd:.0%}. The {F['n_sig']} designs that excluded zero here compare with "
         f"the {W['expected']:.1f} expected by chance alone. That expectation holds however the designs overlap, but the "
         f"count is not a test: how many exclude zero by chance depends on how the designs depend on each other, so "
         f"without a model of that dependence the "
         f"most it shows is that {F['n_sig']} by chance has a probability of at most {F['markov']:.0%}. Holm's "
         f"correction for the {nd} designs, valid under any overlap, leaves {F['holm']}. The checks grid above asks "
         f"what each of them is worth. *(Configuration {H}.)*")

    rules = [("CHK-01", "si.summary_facts: n_sig > 0 and n_designs > 1", "{n_sig} of {n_designs} designs excluded zero; "
              "at 5% about {expected} would do so by chance alone if there were no association. The designs overlap, "
              "so the count is not a test; {n_holm} remain after Holm's correction. Report all {n_designs}.",
              "sti_index.summary_facts; Holm over the designs (manual); M6, M8"),
             ("CHK-02", "si.twfe_facts: n_sig_twfe == 0 and n_sig > 0", "None of the {n_sig} designs whose interval "
              "excluded zero with year effects keeps it with county and year effects. Describe them as consistent with "
              "differences between counties; the data do not establish an association within counties. Report both "
              "slopes and both intervals.", "sti_index.twfe_facts; D-60"),
             ("CHK-03", "cfg.sti_forecast in {ml, ols} and 2024 STI values included", "2024 STI values are model "
              "forecasts, not observations, and add no independent information; state which were forecast.",
              "sti_index.IndexConfig.sti_forecast; D-25, D-45; M5, M8")]
    qa = [("Q-CHK-01", "How many results is it fair to report?", "{n_sig} of {n_designs} designs excluded zero; "
           "at 5% about {expected} would do so by chance alone if there were no association. The designs overlap, "
           "so the count is not a test; {n_holm} remain after Holm's correction. Report all {n_designs}.", "CHK-01"),
          ("Q-CHK-02", "Can I say the association holds over time?", "None of the {n_sig} designs whose interval "
           "excluded zero with year effects keeps it with county and year effects. Describe them as consistent with "
           "differences between counties; the data do not establish an association within counties. Report both "
           "slopes and both intervals.", "CHK-02"),
          ("Q-CHK-03", "Can I use the 2024 STI values as data?", "2024 STI values are model forecasts, not "
           "observations, and add no independent information; state which were forecast.", "CHK-03")]
    _add(M, rules, qa)
    M.check([(f"A reviewer asks: *\"Your slope for {F['ex_sig'].split(':')[0]} is significant. Does that show the STI increases "
              "HIV?\"* What do you answer?", f"No. It shows that in {F['ex_sig'].split(',')[0]} counties with a higher STI "
              f"index also tended to have a higher HIV index in the same year. "
              f"It is a descriptive association between counties, one of {nd} designs; with county fixed effects "
              f"{tw_txt}."),
             (f"Your table shows an index of {W['la_index']:.1f} for Los Angeles County's HIV prevalence in {base}. A colleague says the regional "
              f"index must be 1. Who is right?", f"Both. The *regional* index is exactly 1 in {base}, because it is the "
              f"average of the county indexes relative to the base-year average; a single county can be far from 1."),
             ("Which two numbers must appear next to every index you report?", f"The base year ({base}) and the base it is "
              f"relative to (the region's own average, or the statewide average)."),
             ("The grid above shows a design passing one check. How do you describe it?", "By which check it passes "
              "and which it does not, not by the count: for example, an interval that excludes zero with year effects "
              "only, consistent with differences between counties in one specification, with the number of designs "
              "tested and the other checks stated.")])
