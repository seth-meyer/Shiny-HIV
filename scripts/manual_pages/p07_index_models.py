"""
scripts/manual_pages/p07_index_models.py -- manual page 7, "STI Index III: yearly models, the prediction check and the
report": the Index LASSO sub-tab (which past years predict each regional index, whether past STI indexes help to predict
the HIV index, and why the last value observed is hard to beat), the
Index performance sub-tab (skill against persistence, unweighted and population-weighted) and the STI Index report
(sections, configuration hash, Report Assets, reproduction code, parquet_data.zip).
Interactive panes: rolling forecasts by region and measure (dropdown); a skill slider; error bars by design (dropdown). Practice cell: P7_REGION, P7_HIV, P7_STI.

# R: the page is an .Rmd section; each pane is a plotly figure with updatemenus over data frames from the cached runs.
"""
from __future__ import annotations

from stif.config import LABEL, POP_SOURCES

from .common import and_list, low

GLOSSARY = [
    ("Persistence", "The simplest prediction: next year's value will equal this year's. The benchmark the Index "
     "performance check must beat."),
    ("Skill", "1 minus the model's typical prediction error divided by persistence's. Above 0: better than persistence; "
     "0: no better; below 0: worse. 0.25 means a typical error a quarter smaller."),
    ("RMSE", "Root mean squared error: the typical size of a prediction error, in the units of the quantity "
     "predicted (here, cases per 100,000)."),
    ("R²", "The share of a series' ups and downs that a model accounts for, from 0 (none) to 1 (all). A high R² "
     "says the fitted line follows the data, not why."),
    ("F-test", "Asks whether the explanatory variables, taken together, track the outcome at all (all their "
     "coefficients zero at once). It can be significant when no single coefficient is."),
    ("Lag", "An earlier year's value of a series: t−1 is last year's, t−2 the year before that."),
    ("LASSO", "A regression with a penalty that shrinks its coefficients and sets some to exactly 0, so it also chooses "
     "which explanatory variables stay."),
    ("AICc", "The score that sets LASSO's penalty: how closely the model fits, plus a charge for every coefficient, "
     "larger when there are few years. Smaller is better."),
    ("ACF and PACF", "Autocorrelation: how strongly a series resembles itself k years earlier. The partial version "
     "removes the part that runs through the years between."),
    ("Regression benchmark", "Ordinary least squares on every lag Section 1 selected, with significance tests. LASSO is "
     "compared with it and with the last value observed."),
    ("Spurious correlation", "Two series that both rise (or both fall) over the years fit each other closely "
     "whether or not they have anything to do with each other."),
    ("Stars", "Marks beside a coefficient: * p < 0.10, ** p < 0.05, *** p < 0.01 (classical standard errors)."),
    ("Index LASSO", "STI Index sub-tab: which past years predict each regional index (Section 1), and whether past STI "
     "indexes help to predict the HIV index (Section 2)."),
    ("Rolling origin", "A prediction check that, for each forecast year, fits the model only on earlier years and "
     "then predicts that year."),
    ("Configuration hash", "A 12-character fingerprint of a run's settings and data files, printed in every footer of "
     "its report; the same hash means the same settings on the same data."),
    ("Report Assets", "A zip with the report's Quarto source, every figure, the numbers behind every table and the "
     "configuration record, so the report can be edited and rebuilt by hand."),
    ("Reproduction code", "Python and R scripts written from a report's configuration that rebuild its tables and "
     "figures from the parquet files in parquet_data.zip."),
]


def _lo_hi(t, d=2) -> str:
    return f"{t[0]:.{d}f} to {t[1]:.{d}f}"


def _facts(F, c) -> dict:
    """Every number this page's prose quotes, from the cached runs (F, c).
    # R: a named list built from fits, coefs, points and pc"""
    from manual_pages import fig_index_models as fm
    from stif import index_lasso as il
    L, run = c["lasso_res"], c["run"]
    cfg, pc = run["cfg"], run["pc"]
    lab = cfg.region_label
    f1, f2 = L["section1"]["fits"], L["section2"]["fits"]
    hiv1 = f1[f1["measure"].str.startswith("hiv")]
    sti1 = f1[~f1["measure"].str.startswith("hiv")]
    name = lambda q: f"{lab(q.region)}, {low(LABEL[q.measure])} with skill {q.skill_lasso:+.2f}"         # noqa: E731
    X = {"M": L["imputations"], "n_hiv": (int(hiv1["n"].min()), int(hiv1["n"].max())),
         "n_sti": (int(sti1["n"].min()), int(sti1["n"].max())), "n1": len(f1), "n2": len(f2),
         "win1": [name(q) for q in f1[f1["skill_lasso"] > 0].itertuples()],
         "win2": [name(q) for q in f2[f2["skill_lasso"] > 0].itertuples()],
         "win_ols": int((f2["skill_ols"] > 0).sum()),
         "med1": f1["skill_lasso"].median(), "med2": f2["skill_lasso"].median(), "med_ols": f2["skill_ols"].median(),
         "sig": [f"{lab(q.region)}, {low(LABEL[q.measure])} (p = {q.p_F_sti:.3f})"
                 for q in f2[f2["p_F_sti"] < 0.05].itertuples()],
         "test_hiv": f"{int(f2['fc_first'].min())}-{int(f2['fc_last'].max())}",
         "n_test": int(f2["n_forecasts"].max()),
         "none": [f"{lab(r)}, {low(LABEL[h])}" for h in ("hiv_diagnoses", "hiv_prevalence") for r in cfg.regions
                  if not il.selected(L["section1"], r, h)]}
    tc = fm.trend_correlations(c)
    X["trend_r"] = {m: (tc[LABEL[m]].min(), tc[LABEL[m]].max()) for m in ("hiv_prevalence", "hiv_diagnoses",
                                                                           "gonorrhea", "chlamydia", "syphilis")}
    X["pop_src"], X["pop_base"] = POP_SOURCES.get(cfg.pop_source, cfg.pop_source), cfg.pop_year_used
    # performance
    u = pc[pc["weighting"] == "unweighted"]
    w = pc[pc["weighting"] == "population-weighted"]
    best = u.sort_values("skill", ascending=False).iloc[0]
    X["perf"] = {"best_u": f"{lab(best['region'])}, {LABEL[best['hiv']]} on {low(LABEL[best['sti']])} "
                           f"(skill {best['skill']:+.2f})",
                 "max_u": u["skill"].max(), "max_w": w["skill"].max(), "min_u": u["skill"].min(),
                 "n_pos_u": int((u["skill"] > 0).sum()), "n_pos_w": int((w["skill"] > 0).sum()), "n": len(u),
                 "n_big_u": int((u["skill"] >= 0.1).sum()), "n_small": int(((u["skill"] > 0) & (u["skill"] < 0.1)).sum()),
                 "n_obs": (int(pc["n"].min()), int(pc["n"].max())), "mi": min(F["M"], 10) if F["M"] else 0}
    # a design where weighting flips the sign of skill
    piv = pc.pivot_table(index=["region", "hiv", "sti"], columns="weighting", values="skill").dropna()
    flip = piv[(piv["unweighted"] > 0) != (piv["population-weighted"] > 0)]
    X["perf"]["n_flip"] = len(flip)
    if len(flip):
        k = flip.index[0]
        X["perf"]["flip"] = (f"{lab(k[0])}, {LABEL[k[1]]} on {low(LABEL[k[2]])}: skill "
                             f"{flip.iloc[0]['unweighted']:+.2f} unweighted, "
                             f"{flip.iloc[0]['population-weighted']:+.2f} population-weighted")
    return X


def build(M, F, c):
    """Append page 7 to the manual M.
    # R: the page's chunks, in order, in an .Rmd"""
    X = _facts(F, c)
    base = F["base"]
    pf = F["perf"]
    H = F["h_ix"]
    pa = X["perf"]
    ey = "-".join(map(str, c["run"]["cfg"].eval_years))  # index-performance forecast years of this run

    M.page(
        7, "STI Index III: yearly models, the prediction check and the report",
        f"This page covers the last three sub-tabs of the STI Index tab that you open after the run: **Index LASSO** "
        f"(which past years predict an index, and do past STI indexes help to predict HIV?), **Index performance** (does last "
        f"year's STI index improve a one-year-ahead HIV prediction?) and **Report** (the PDF and the files that let "
        f"someone else rebuild it). All indexes are relative to the base year, **{base}**: a region's index is 1 in "
        f"{base}. The app describes association and change. It never estimates what one disease does to another, and "
        f"HIV diagnoses are not incidence.\n\n"
        f"The one idea to carry through this page: **next year usually looks like this year.** A region contributes "
        f"one number per year, and its HIV index has only 17 years. Any model that claims to add something has to "
        f"beat the simplest prediction there is, the last value observed.",
        source=f"Configuration {F['h_ix']}.")

    # ---- Index LASSO ------------------------------------------------------------------------------------------------
    M.sub("Index LASSO: what it asks",
          f"The regression tabs on the earlier pages use counties as the data points. **Index LASSO** uses the *regional "
          f"index* (the average of the region's county indexes, {base} = 1): one number per region and year, observed "
          f"years only. It has two sections.\n\n"
          "- **Section 1** takes one index at a time (HIV diagnoses, HIV prevalence, gonorrhea, chlamydia, P&S syphilis) "
          "and asks which of its own last three years help to predict it: last year (t−1), the year before (t−2) or the "
          "year before that (t−3). These earlier values are called **lags**.\n"
          "- **Section 2** takes the lags Section 1 selected and asks whether the *STI* lags help to predict the *HIV* "
          "index.\n\n"
          "Four things to know before reading the tables:\n\n"
          "- **LASSO** is a regression that pays a price for every bit of coefficient. The price pulls coefficients "
          "towards 0 and sets the weakest to exactly 0, so LASSO also chooses which lags stay. The price (the "
          "**penalty**) is the one with the best **AICc**, a score that rewards a close fit and charges for each "
          "coefficient.\n"
          "- **Every forecast uses the past only.** To forecast 2021, the app chooses the lags, the penalty and the "
          "coefficients from the years before 2021. Then it does all of that again for 2022. This is a **rolling "
          "origin**.\n"
          "- **Two references.** The *naive* forecast repeats the last value observed. The **regression benchmark** "
          "(Section 2) is ordinary least squares on every selected lag, with significance tests.\n"
          "- **Skill** = 1 − the model's typical error ÷ the naive forecast's. Above 0 the model wins; below 0 repeating "
          "last year would have been better.")
    M.callout("Index OLS has been retired",
              "The usefulness of Index OLS was not realized, as it needed additional refinement in methodology design to "
              "be useful. It has been replaced by Index LASSO. "
              "Index OLS was part of releases 1.5.0 to 1.7.6. Its code and mathematics are kept in "
              "`stif/archive/index_ols`, and the hash of an older report that includes it can still be checked (D-85).")
    M.panel(
        "Index LASSO, Section 1: which years matter",
        "for each series, one table of the lags LASSO keeps, the list of lags passed on to Section 2, the ACF and PACF "
        "plots, and a table of forecast errors. Every table has four rows, R1 to R4; a region you did not run shows "
        "dashes.",
        ['''# The app's Section 1 table for the HIV prevalence index, and the lags it passes on
# R: the generated R script writes the same numbers to index_lasso_section1_coefs.csv
print("\\n".join(il.script_lines(cache["lasso_res"], 1, "hiv_prevalence")))
il.table_num(cache["lasso_res"], 1, "coef", "hiv_prevalence").display()''',
         '''# The app's ACF (left) and PACF (right) for the same index, one row per region
# R: acf(w); pacf(w)
figures.acf_pacf_fig(cache["lasso_res"], "hiv_prevalence")''',
         '''# LASSO against the last value observed, in years each forecast had not seen
# R: 1 - rmse_lasso / rmse_naive
il.table_num(cache["lasso_res"], 1, "forecast", "hiv_prevalence").display()'''],
        "**LASSO t−1, t−2, t−3** are the coefficients; 0.000 means LASSO dropped that year. **OLS** refits the kept lags "
        "without the shrinkage, with standard errors in brackets. There are no stars: the years that chose the lags "
        "cannot also test them. **Kept (%)** is the share of the imputed versions of the data in which LASSO kept the "
        "lag; half or more selects it. A lag kept less often can still show a small average coefficient. In the **ACF**, "
        "bars that fall slowly are the mark of a trend; in the **PACF**, a single tall bar at lag 1 says that last year "
        "holds most of what the past can tell. Bars inside the shaded band are no larger than chance would give. In the last "
        "table, **Skill** above 0 means LASSO beat the last value.",
        f"LASSO beat the last value in {len(X['win1'])} of the {X['n1']} region-and-series checks"
        + (f": {and_list(X['win1'])}" if X["win1"] else "") + f". The median skill is {X['med1']:+.2f}. Two "
        f"things work against it. The series trend: prevalence moves with the calendar (correlation with the year {_lo_hi(X['trend_r']['hiv_prevalence'])} "
        f"across the regions), and so does gonorrhea ({_lo_hi(X['trend_r']['gonorrhea'])}). LASSO's penalty pulls its "
        "forecast back towards the average of the past, the wrong direction for a series that keeps moving. And the years "
        "are few: with 8 to 20 of them the coefficients themselves are uncertain, while the last value needs none."
        + (f" No lag was selected for {and_list(X['none'])}: there the past values of the index did not help enough to "
           "pay for a coefficient." if X["none"] else "") + f" *(Configuration {F['h_lasso']}.)*",
        ["**Regions** and **Series** → all ticked. H is both HIV measures.",
         "**Run Section 1** → clears Section 2, because its lags may have changed.",
         "The STI Index run itself: regions, base year, weighting and the handling of suppressed counts."],
        [("IDX-LASSO-01", "section1 coefs: selected", "LASSO selected {lags} for {region}'s {measure} index; they are "
          "available to Section 2.", "index_lasso.select_lags; D-85"),
         ("IDX-LASSO-02", "section1 fits: skill_lasso <= 0", "In {region}, LASSO did not predict the {measure} index "
          "better than repeating the last value (skill {skill}).", "index_lasso.rolling_origin; M11"),
         ("IDX-LASSO-03", "section1 coefs: no lag selected", "No earlier year of {region}'s {measure} index was "
          "selected; LASSO's forecast is then the average of the past.", "index_lasso.select_lags; M11"),
         ("IDX-LASSO-04", "section1 fits: bg_p < 0.05", "The leftovers of {region}'s {measure} model follow each other "
          "from year to year (Breusch-Godfrey p = {bg_p}), so its standard errors are in doubt.",
          "index_lasso.bg_test; M11")],
        [("Q-LASSO-01", "Why does LASSO lose to simply repeating last year?", "In {region}, LASSO did not predict the "
          "{measure} index better than repeating the last value (skill {skill}). The index trends, and the penalty pulls "
          "the forecast back towards the past average.", "IDX-LASSO-02"),
         ("Q-LASSO-02", "Why are there no stars in Section 1?", "The same years chose the lags. Testing them on those years "
          "would make them look more certain than they are.", "IDX-LASSO-01"),
         ("Q-LASSO-03", "What does 'none' mean under the table?", "No earlier year of {region}'s {measure} index was "
          "selected. That is a result, not an error.", "IDX-LASSO-03")],
        f"LASSO on three standardised lags, exact path, penalty by AICc; at least 8 usable years ({X['n_hiv'][1]} for "
        f"HIV, up to {X['n_sti'][1]} for the STIs here); rolling origin; under imputation, {X['M']} panels. Methods M11.",
        steps=["Press **Compute index** first, then open the **Index LASSO** sub-tab.",
               "Tick the regions and series. For Section 2 later, tick **H** and at least one of **G**, **C**, **S**.",
               "Press **Run Section 1** and choose a series under **Show**.",
               "Read the lags listed under the table first, then the ACF and PACF, then the Skill column."],
        can=["Which of the last three years carry information about this year's index, in the model with the best AICc.",
             "Whether that beats repeating the last value, in years the model had not seen."],
        cannot=["Why an index moves: a lag is a summary of the past, not a reason.",
                "Much about single years: with so few years, one unusual year (2020) can change the lags chosen.",
                "Anything about counties: each region contributes one number per year."],
        report=(f"Lags of each regional index were selected by LASSO with the AICc penalty from lags of one to three years. In "
                f"rolling-origin evaluation, LASSO had a smaller one-year-ahead error than the last value observed in "
                f"{len(X['win1'])} of {X['n1']} region-series pairs. (Configuration {F['h_lasso']}.)"),
        check=[("A table row shows only dashes. What happened?",
                "That region was not run, or it has too few years; the list under the table says which."),
               ("LASSO's coefficient for t−2 is 0.000. Is t−2 unrelated to this year?",
                "Not necessarily. t−1 may already carry what t−2 could add, so paying for a second coefficient was not "
                "worth it."),
               ("Skill is −0.30. What does it mean?",
                "LASSO's typical error was 30% larger than that of repeating last year's value.")])

    M.panel(
        "Index LASSO, Section 2: do the STI lags predict HIV?",
        "for HIV only, the HIV index on the lags Section 1 selected: LASSO's coefficients, the regression benchmark with its "
        "tests, and the forecast errors of both against the last value observed.",
        ['''# The app's Section 2 forecast comparison for HIV diagnoses
# R: the generated R script writes the same numbers to index_lasso_section2_fits.csv
il.table_num(cache["lasso_res"], 2, "forecast", "hiv_diagnoses").display()''',
         '''# The regression benchmark's tests, HIV prevalence: is every STI lag 0 once the HIV lags are in the model?
# R: anova(lm(y ~ hiv_lags), lm(y ~ hiv_lags + sti_lags))
il.table_num(cache["lasso_res"], 2, "tests", "hiv_prevalence").display()''',
         '''# Teaching pane 1: the forecasts year by year (dropdown). Every forecast uses earlier years only.
# R: plotly::plot_ly() with layout(updatemenus = list(...)) over the rolling forecasts
from manual_pages.fig_index_models import rolling_fig
rolling_fig(cache)'''],
        "Read the forecast table first: **Skill LASSO** and **Skill benchmark** above 0 beat the last value. The tests table "
        "asks another question, whether the STI lags fit the years already seen. **p (STI)** below 0.05 says the STI lags, "
        "together, improve that fit. The two can disagree, and the forecast table is the stricter judge: the same years "
        "chose the lags and tested them, so these p-values are too small. In the figure, compare each dotted line with "
        "the dark line of observed values.",
        f"The STI lags do not improve the HIV forecast in California. LASSO beat the last value in {len(X['win2'])} of "
        f"{X['n2']} models" + (f" ({and_list(X['win2'])})" if X["win2"] else "") + f", with a median skill of "
        f"{X['med2']:+.2f}; the regression benchmark did so in {X['win_ols'] or 'none'}, with a median of {X['med_ols']:+.2f}. The "
        f"test years are {X['test_hiv']}, {X['n_test']} per model, and they include 2020. "
        + (f"The STI lags are jointly significant in {len(X['sig'])} of {X['n2']} models: {and_list(X['sig'])}. With "
           f"{X['n2']} tests and p-values that are too small, that is weak evidence."
           if X["sig"] else "The STI lags are jointly significant in none of the models.")
        + f" *(Configuration {F['h_lasso']}.)*",
        ["**Run Section 2** → locked until Section 1 has been run with HIV and at least one of G, C and S.",
         "The lags come from Section 1; there is nothing else to set."],
        [("IDX-LASSO-05", "section2 fits: skill_lasso <= 0", "In {region}, adding the selected STI lags did not predict the "
          "HIV {measure} index better than repeating the last value (skill {skill}).", "index_lasso.section2; M11"),
         ("IDX-LASSO-06", "section2 fits: p_F_sti < 0.05 and skill_ols <= 0", "In {region}, the STI lags fit the past HIV "
          "{measure} index (p = {p_F_sti}) but did not forecast it better than the last value: do not read this as "
          "predictive power.", "index_lasso.fit_target; M11"),
         ("IDX-LASSO-07", "section2 notes: no HIV lag selected", "No HIV lag entered {region}'s model, so nothing in it "
          "carries HIV's own trend; two trending series can look related by chance.", "index_lasso.section2; M11")],
        [("Q-LASSO-04", "Do past STI indexes predict HIV?", "In {region}, adding the selected STI lags did not predict the "
          "HIV {measure} index better than repeating the last value (skill {skill}).", "IDX-LASSO-05"),
         ("Q-LASSO-05", "The F-test is significant but the skill is negative. Which one do I believe?", "The skill. The "
          "F-test uses the same years that chose the lags; the skill is measured on years the model had not seen.",
          "IDX-LASSO-06"),
         ("Q-LASSO-06", "Why is Section 2 locked?", "Section 1 has not been run with HIV and at least one STI, so there are "
          "no lags to pass on.", "IDX-LASSO-01")],
        "LASSO and OLS on the selected HIV and STI lags; the lags are selected again at every test year; F-test of the STI "
        "lags given the HIV lags; under imputation, Rubin's rules and D1. When simulated HIV and STI series are unrelated "
        "but persistent, the F-test still rejects in about 17% of models at the 5% level (`scripts/sim_index_lasso.py`). "
        "Section 2 is a first version, planned for development in Spring 2027. Methods M11.",
        steps=["Run Section 1 with **H** and at least one of **G**, **C**, **S** ticked.",
               "Press **Run Section 2** and choose an HIV measure under **Show**.",
               "To put the results in the PDF, open **Report** and tick **Index LASSO**. If you have not run it, the report "
               "says \"Index LASSO was not run for this report.\""],
        can=["Whether the selected STI lags would have improved one-year-ahead forecasts of the HIV index in past years.",
             "Whether LASSO does better or worse than the regression benchmark on the same lags."],
        cannot=["That an STI leads to HIV, or that it does not: this is prediction, with no controls.",
                "That no relation exists when the skill is negative: a few yearly values cannot show a weak one."],
        report=(f"The HIV index was predicted from the selected HIV and STI lags by LASSO. Over {X['test_hiv']}, LASSO had a "
                f"smaller one-year-ahead error than the last value observed in {len(X['win2'])} of {X['n2']} models, and the "
                f"regression benchmark in {X['win_ols'] or 'none'}. (Configuration {F['h_lasso']}.)"),
        check=[("Why are the lags chosen again for every test year?",
                "Lags chosen once on all years would already have seen the test years, and the forecasts would look better "
                "than they could have been."),
               ("The benchmark's forecasts are often worse than LASSO's. Why?",
                "It keeps every selected lag at full strength. With many coefficients and few years, it fits accidents of "
                "the past.")])
    M.md("**Why the last value is hard to beat.** The table shows how closely each regional index follows the calendar, "
         "2008-2023: 1 is a straight rise, −1 a straight fall. Two series that both follow the calendar also follow each "
         "other, whether or not they have anything to do with each other (*spurious correlation*).")
    M.code('''# Correlation of each index with the calendar year, by region (how strongly each series simply trends)
# R: sapply(index_columns, function(m) cor(region_series$year, region_series[[m]]))
from manual_pages.fig_index_models import trend_correlations
trend_correlations(cache)''')

    M.practice(
        "Pick a region (R1-R4), an HIV measure and an STI, then run the cell. It prints the lags Index LASSO selected, what "
        "Section 2 found, and the Index performance skill for the design, each with a sentence saying what it means.",
        '''# Practice: Index LASSO and the Index performance skill for one region, HIV measure and STI
# R: subset(index_lasso_section1_coefs, region == P7_REGION & selected); 1 - rmse_model / rmse_naive
P7_REGION = "R3"                  # R1, R2, R3 or R4
P7_HIV = "hiv_prevalence"         # "hiv_prevalence" or "hiv_diagnoses"
P7_STI = "gonorrhea"              # "gonorrhea", "chlamydia" or "syphilis"
from manual_pages.fig_index_models import lasso_summary, skill_summary
print("INDEX LASSO (one number per region and year)")
print(lasso_summary(cache, P7_REGION, P7_HIV))
print()
print("INDEX PERFORMANCE (one-year-ahead prediction of county rates against persistence)")
print(skill_summary(cache, P7_REGION, P7_HIV, P7_STI))''')

    # ---- Index performance ------------------------------------------------------------------------------------------
    M.sub("Index performance: skill against persistence",
          f"Index LASSO predicts the regional index. **Index performance** asks a similar question one level down, "
          f"for each county: *if I know last year's HIV rate and last year's STI index, do I predict this year's HIV "
          f"rate better than I would by just repeating last year's rate?*\n\n"
          f"**Persistence** is that simplest prediction: next year equals this year. It is hard to beat for a slowly "
          f"changing quantity such as prevalence. The **model** is a regression fitted on earlier years only: this "
          f"year's HIV index on last year's HIV index and last year's index of one STI, for the counties of one "
          f"region. This is repeated for each forecast year ({pf['years']}), always refitting on the years before it "
          f"(a *rolling origin*), so nothing is predicted with information from its own future. Prediction errors are "
          f"measured on the original scale, cases per 100,000, and summarised as the **RMSE** (the typical size of an "
          f"error, with large misses counting more).\n\n"
          f"**Skill = 1 − RMSE(model) ÷ RMSE(persistence).** A toy example with four hypothetical counties:")
    M.code('''# A hypothetical example (not California data): four counties, last year's rate, this year's rate, a model's guess
# R: rmse <- function(e) sqrt(mean(e^2)); 1 - rmse(model - actual) / rmse(last_year - actual)
import numpy as np
last_year = np.array([10.0, 20.0, 30.0, 40.0])   # per 100,000, hypothetical
actual    = np.array([12.0, 18.0, 33.0, 44.0])
model     = np.array([11.0, 19.0, 32.0, 42.0])
rmse = lambda e: float(np.sqrt(np.mean(e ** 2)))
r_persist, r_model = rmse(last_year - actual), rmse(model - actual)
print(f"Persistence: typical error {r_persist:.2f}. Model: typical error {r_model:.2f}.")
print(f"Skill = 1 - {r_model:.2f} / {r_persist:.2f} = {1 - r_model / r_persist:.2f}: the model's typical error is "
      f"{1 - r_model / r_persist:.0%} smaller than persistence's.")''')
    M.md("**Teaching pane 2: slide the skill.** Persistence's typical error is fixed at 1.00 (any unit). Move the "
         "slider to set the model's typical error and read the skill, and what it means in words. Skill 0 is a tie; "
         "positive means the model wins; negative means carrying last year forward would have been better.")
    M.code('''# Teaching pane 2: skill = 1 - RMSE(model) / RMSE(persistence), with a slider for the model's error
# R: shiny::sliderInput("ratio", ...) driving 1 - ratio
from manual_pages.fig_index_models import skill_slider_fig
skill_slider_fig()''')
    M.md(f"A small positive skill is the usual case, not a disappointment: the STI index is added to a model that "
         f"already knows last year's HIV rate, which carries most of the information. In California the median skill "
         f"is {pf['unw']:+.3f} unweighted. Of {pa['n']} unweighted designs, {pa['n_pos_u']} have "
         f"positive skill, {pa['n_small']} of them below 0.10 and {pa['n_big_u']} at 0.10 or more; the best is "
         f"{pa['best_u']}.")

    M.panel(
        "Index performance",
        "a check of whether last year's STI index improves one-year-ahead county HIV predictions over persistence, "
        "for unweighted and population-weighted indexes.",
        ['''# The app's Index performance figure: skill by design, hollow dot unweighted, filled dot population-weighted
# R: ggplot(pc, aes(skill, design, shape = weighting)) + geom_point() + geom_vline(xintercept = 0)
figures.predictive_fig(pc, cfg)''',
         '''# Teaching pane 3: typical prediction error of persistence and of the model, by design (dropdown)
# R: ggplot(pc, aes(sti, rmse, fill = kind)) + geom_col(position = "dodge") + facet_wrap(~ weighting)
from manual_pages.fig_index_models import performance_bars_fig
performance_bars_fig(cache)'''],
        "Skill = 1 − RMSE(model) / RMSE(persistence) on the rate scale (cases per 100,000). Above 0: the lagged STI "
        "index helps; 0: no better than carrying last year forward; below 0: worse. Each row is one design (a region, an "
        "HIV measure and one STI). The hollow dot is the **unweighted** skill (every county-year counts equally), the "
        "filled dot the **population-weighted** skill (each county-year counts in proportion to its population, so "
        "large counties dominate; D-40); the coloured bar joins them. The dropdown figure below it shows the typical "
        "errors behind a skill: the model's bar against persistence's, in each weighting. Compare the two within a "
        "weighting only: weighted errors are weighted averages, so their size is not comparable with unweighted ones.",
        f"Over {pf['years']} the median skill is {pf['unw']:+.3f} unweighted and {pf['wtd']:+.3f} weighted: small. "
        f"{pf['neg_unw']} of {pf['n_unw']} unweighted designs have skill ≤ 0, and weighting improves skill in "
        f"{pf['better']} of {pf['n']}. The predictions behind each design cover {pa['n_obs'][0]} to {pa['n_obs'][1]} "
        f"county-years. The two weightings disagree on the sign of the skill in {pa['n_flip']} designs"
        + (f" (for example {pa['flip']})" if pa.get("flip") else "") + ". This is a check of prediction, not "
        "evidence that an STI index influences HIV.",
        [f"**Index-performance forecast years** → {ey}."],
        [("IDX-PERF-01", "pc: skill <= 0", "In {region}, last year's {sti} index did not improve one-year-ahead HIV "
          "{measure} predictions over persistence (skill {skill}).", "sti_index.predictive_check; M7"),
         ("IDX-PERF-02", "pc: skill(population-weighted) > skill(unweighted)", "For {region}, HIV {measure} on "
          "{sti}, the population-weighted skill is higher than the unweighted one ({skill_weighted} against "
          "{skill_unweighted}). The two score different targets (the weighted one counts large counties for more), "
          "so this does not say weighting improved the prediction; it says the STI index adds more when large "
          "counties count for more.", "D-13; M7"),
         ("IDX-PERF-03", "pc: 0 < skill < 0.10 (threshold proposed here)", "In {region}, last year's {sti} index improved "
          "the one-year-ahead HIV {measure} prediction only slightly (skill {skill}): the typical error is about "
          "{skill_pct} smaller than persistence's. This is a prediction check, not evidence about cause.",
          "sti_index.predictive_check; M7; this page"),
         ("IDX-PERF-04", "pc: sign(skill unweighted) != sign(skill population-weighted)", "For {region}, HIV {measure} "
          "on {sti}, the answer depends on weighting (skill {skill_unweighted} unweighted, {skill_weighted} "
          "population-weighted): the STI index helps in one and not the other.", "D-13, D-40; M7; this page"),
         ("IDX-PERF-05", "pc: n < 50 (threshold proposed here)", "This design is scored on {n} county-years only; its "
          "skill is noisy.", "sti_index.predictive_check; this page"),
         ("IDX-PERF-06", "weighting off; pc weighted rows", "With weighting off, the population source and year "
          "({population source}, {pop_year}) enter this check only through its population-weighted rows (the weights "
          "and the base of the weighted index), not through the unweighted ones.", "sti_index._predictive; D-13")],
        [("Q-IDX-15", "Does the STI index predict HIV?", "In {region}, last year's {sti} index did not improve "
          "one-year-ahead HIV {measure} predictions over persistence (skill {skill}).", "IDX-PERF-01"),
         ("Q-PERF-01", "What does skill mean?", "Skill is 1 minus the model's typical error divided by persistence's "
          "(carrying last year forward). Above 0 the lagged STI index improved the prediction; below 0 it did "
          "worse (skill {skill}).", "IDX-PERF-01, IDX-PERF-03"),
         ("Q-PERF-02", "Why is the skill so small?", "In {region}, last year's {sti} index improved the one-year-ahead "
          "HIV {measure} prediction only slightly (skill {skill}): the typical error is about {skill_pct} smaller than "
          "persistence's. The model already knows last year's HIV rate, which carries most of the information.",
          "IDX-PERF-03"),
         ("Q-PERF-03", "Why do the weighted and unweighted skills differ?", "For {region}, HIV {measure} on {sti}, the "
          "answer depends on weighting (skill {skill_unweighted} unweighted, {skill_weighted} population-weighted); "
          "weighted rows count large counties for more.", "IDX-PERF-04, IDX-PERF-02"),
         ("Q-PERF-04", "Does the population base year change this check?", "With weighting off, the population source "
          "and year ({population source}, {pop_year}) enter only the population-weighted rows, not the unweighted "
          "ones.", "IDX-PERF-06")],
        f"Rolling-origin WLS/OLS of w_HIV(t) on w_HIV(t−1) and w_STI(t−1), fitted on the region's county-years up to "
        f"t−1; prediction = base × max(0, fitted index); persistence = base × w_HIV(t−1). The weighted rows use the "
        f"fixed county populations of the run's source and population base year ({X['pop_src']}, {X['pop_base']}) "
        f"as regression weights, as weights in the RMSE, and in the base year mean; the unweighted rows use none "
        f"(sti_index._predictive). Under multiple imputation each design is refitted on the first "
        f"{pa['mi']} completed panels, scored on published rates only, and the skills averaged. Methods M7.",
        steps=["Set **Index-performance forecast years** in the STI Index sidebar before pressing **Compute index** "
               "(the check is part of the run).",
               "Open the **Index performance** sub-tab after the run.",
               "Find your design (region, HIV measure, STI) in the figure; compare the hollow and the filled dot "
               "with the vertical line at 0.",
               "Hover a dot for its skill; use the table below the figure in the app for the errors behind it."],
        can=["Whether, in past years, adding last year's STI index to last year's HIV rate would have improved the "
             "next year's county HIV prediction in a region, and by how much.",
             "Whether the answer is robust to counting every county equally or weighting by population."],
        cannot=["That an STI index causes, leads to or is a reason for HIV changes: a predictor can help without "
                "being a cause, and a skill near 0 does not mean no relation.",
                "That the model will predict next year: it is scored on past years only.",
                "Anything about individual counties' skill: it is pooled over a region's county-years."],
        report=(f"In one-year-ahead predictions of county HIV rates for {pf['years']}, adding the previous year's STI "
                f"index to the previous year's HIV index improved on persistence modestly: the median skill was "
                f"{pf['unw']:+.3f} unweighted and {pf['wtd']:+.3f} population-weighted; skill was at or below zero in "
                f"{pf['neg_unw']} of {pf['n_unw']} unweighted designs. This is a check of prediction, not of "
                f"association or cause. (Configuration {H}.)"),
        check=[("A design has skill +0.03. What does it mean?",
                "The model's typical error is about 3% smaller than persistence's: a small gain. Before reading anything "
                "into it, check how many county-years it rests on (rule IDX-PERF-05) and whether the weighted skill "
                "agrees (IDX-PERF-04)."),
               ("A design has skill -0.10. Is the STI index bad for prediction?",
                "It means that, in that region and period, adding the lagged STI index made predictions worse than "
                "repeating last year's rate (a typical error about 10% larger). It does not say the STI index is "
                "unrelated to HIV."),
               ("Why can weighting by population change the skill?",
                f"Weighted rows count large counties for more, in the fit and in the error. The two weightings "
                f"disagree on the sign of the skill in {pa['n_flip']} of {pa['n']} designs here."),
               (f"With weighting off, which part of this check uses the {X['pop_base']} population?",
                f"Only the population-weighted rows ({X['pop_src']}, {X['pop_base']}). The unweighted rows use no "
                "population.")])

    # ---- Report -----------------------------------------------------------------------------------------------------
    M.panel(
        "STI Index report",
        "the STI Index PDF, built section by section, plus Report Assets (Quarto source), reproduction code (Python "
        "and R) and the data they read (parquet_data.zip).",
        ['''# The sections you can tick (reports.INDEX_SECTION_LABELS); Index LASSO and pooled OLS are off by default
# R: data.frame(section = names(section_labels), ticked_by_default = names(section_labels) %in% default_sections)
from stif import reports
pd.DataFrame({"Section": list(reports.INDEX_SECTION_LABELS.values()),
              "Ticked by default": [k in reports.INDEX_DEFAULT_SECTIONS for k in reports.INDEX_SECTION_LABELS]})''',
         '''# What the configuration hash covers: each part of the run's record, and whether it enters the hash
# R: data.frame(part = names(record), hashed = !names(record) %in% not_hashed)
from stif import reports
pd.DataFrame({"Part of the record": list(cache["rec"]),
              "Enters the hash": [k not in reports.NOT_HASHED for k in cache["rec"]]})'''],
        "Tick the sections you need; a section left out is neither computed nor drawn. The configuration summary and "
        "the full configuration record are always included. The first table lists the sections and which are "
        "ticked by default (**Index LASSO** and pooled OLS are off, because they add their own settings to the "
        "record). The second shows what the **configuration hash** is made of: the settings (regions, base year, "
        "weighting, suppression mode, model specifications, evaluation period) and a fingerprint of every data file; "
        "the time stamp, the report's own file, the list of sections, the appendix choice and the data-release "
        "label are left out, so ticking different sections does not change it.",
        f"A report of this run carries configuration {H} in every page footer, whichever sections are ticked "
        f"(D-46). It describes {F['n_assigned']} counties in {F['n_regions']} regions ({F['regions']}), base year "
        f"{base}, unweighted, suppressed HIV counts {('multiply imputed (' + str(F['M']) + ' imputations)') if F['M'] else 'handled as set'}. "
        f"The same run with **Index LASSO** run and its section ticked adds that section's settings to the record and so has "
        f"a different hash ({F['h_lasso']}).\n\nThe same settings were archived on "
        f"2026-11-25 as run 3a9da21e9bdf; re-run today the same settings give {H} because the record changed after that run (data "
        f"fingerprints by content, D-59; the two-way model recorded, D-60), and *Restore a run from its configuration hash* finds only runs archived in the local `reports/` "
        f"folder, so 3a9da21e9bdf restores only where that archive exists.",
        ["**Sections (a la carte)**, **All sections**, **None**; **Include the mathematical appendix** → on (D-33).",
         "**Build PDF report**, **Report Assets (.zip)**, **Download reproduction code (.zip)**, **Download "
         "parquet_data.zip**."],
        [("RPT-IDX-01", "always (record.config_hash)", "This report is configuration {config_hash}; paste it into "
          "Restore a run from its configuration hash to get the same settings back.", "stif/restore.py; D-58, D-59"),
         ("RPT-IDX-02", "record.report_sections != all sections", "This report holds only the ticked sections; its "
          "hash is the same for any choice of sections.", "reports.NOT_HASHED; D-46"),
         ("RPT-IDX-03", "always", "To cite this run, give the configuration hash {config_hash}, the base year "
          "{base_year} and the data release; with the hash, the same settings on the same data files can be "
          "restored.", "records.finalize_record; D-59, D-62"),
         ("RPT-IDX-04", "record has index_lasso or pooled_ols block", "This report includes the Index LASSO (or pooled "
          "OLS) section, so its hash differs from the same run without it: those sections' settings are part of the "
          "configuration.", "reports.INDEX_OPT_IN_SECTIONS; D-54, D-85"),
         ("RPT-IDX-05", "always", "The reproduction code is written from this report's configuration record (same "
          "hash); the Python scripts reproduce the app exactly, the R scripts to rounding for the deterministic "
          "numbers.", "stif/codegen.py; D-29"),
         ("RPT-IDX-06", "always", "Report Assets rebuild the report's text, figures and tables by hand; they hold "
          "the report's results, not its analysis.", "stif/assets.py")],
        [("Q-RPT-01", "How do I get my exact run back?", "This report is configuration {config_hash}; paste it into "
          "Restore a run from its configuration hash to get the same settings back.", "RPT-IDX-01"),
         ("Q-RPT-02", "How do I cite this analysis?", "To cite this run, give the configuration hash {config_hash}, "
          "the base year {base_year} and the data release; with the hash, the same settings on the same data files "
          "can be restored.", "RPT-IDX-03"),
         ("Q-RPT-03", "Does ticking fewer sections change the hash?", "This report holds only the ticked sections; its "
          "hash is the same for any choice of sections (except that Index LASSO and pooled OLS add their settings when "
          "ticked).", "RPT-IDX-02, RPT-IDX-04"),
         ("Q-RPT-04", "How do I send someone everything they need to reproduce it?", "Send the PDF, the reproduction "
          "code zip and parquet_data.zip; unzipped side by side, the scripts rebuild the tables and figures; the "
          "Python scripts reproduce the app exactly, the R scripts to rounding.", "RPT-IDX-05"),
         ("Q-RPT-05", "What are Report Assets for?", "Report Assets rebuild the report's text, figures and tables by "
          "hand in Quarto; they hold the report's results, not its analysis.", "RPT-IDX-06")],
        "Records: `stif/records.py`; the hash covers settings and data fingerprints, not the keys in "
        "`reports.NOT_HASHED` (D-46, D-59). Report Assets: `stif/assets.py` (report.qmd in Typst, figures/, tables/ "
        "as CSV with display rules in R, record.json). Reproduction code: `stif/codegen.py`, `stif/repro/` "
        "(D-29); parquet_data.zip: `scripts/make_data_zip.py`.",
        steps=["After **Compute index**, open the **Report** sub-tab.",
               "Tick the sections you need (**All sections**, **None**, or one by one); leave **Include the "
               "mathematical appendix** on unless you do not want it.",
               "Click **Build PDF report**. Optionally add **Author on reports** (left panel) first.",
               "For a version you can edit, click **Report Assets (.zip)**; for code that rebuilds the numbers, "
               "**Download reproduction code (.zip)** (choose Python, R or both).",
               "To share a reproducible analysis, also click **Download parquet_data.zip**."],
        can=["Which settings produced a PDF (the configuration summary and record) and whether two reports are the same "
             "run (the hash in every footer).",
             "That anyone with the code zip and parquet_data.zip can rebuild the tables and figures: Python exactly, R "
             "to rounding.",
             "That a report holds exactly the sections ticked: the hash is the same whichever you choose."],
        cannot=["That the settings were sensible: the hash identifies a configuration, it does not validate it.",
                "That the data are right: it fingerprints the data files, it does not check them.",
                "That a hash can be restored on any computer: restoring reads the local `reports/` archive."],
        report=(f"The analysis is Shiny-HIV configuration {H} (base year {base}, {F['n_assigned']} counties in "
                f"{F['n_regions']} regions, unweighted, suppressed HIV counts multiply imputed); this hash is printed "
                f"in every footer of the report, and the reproduction code and data files are provided as "
                f"supplementary files."),
        check=[("You build one PDF with all sections and another with only Trends. Do they have the same hash?",
                "Yes: the choice of sections is not hashed. The exception is Index LASSO and pooled OLS, whose settings "
                "enter the record when ticked."),
               ("What exactly does the hash cover, and what does it not?",
                "The settings and a fingerprint of every data file. Not the time stamp, the PDF, the section list, "
                "the appendix choice or the data release label."),
               ("What do you send a colleague who wants to rerun your tables?",
                "The PDF, the reproduction code (Python and/or R) and parquet_data.zip, unzipped side by side."),
               ("The archived run 3a9da21e9bdf has these settings, but your re-run shows a different hash. Is the analysis "
                "different?",
                f"Not necessarily. The settings are the same; the hash differs because the record changed after that "
                f"run: it now fingerprints the contents of every data file (D-59) and records the two-way model "
                f"(D-60). The re-run shows {H}.")])
