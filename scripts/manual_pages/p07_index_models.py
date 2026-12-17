"""
scripts/manual_pages/p07_index_models.py -- manual page 7, "STI Index III: yearly models, the prediction check and the
report": the Index OLS sub-tab (a region's yearly HIV index regressed on its three yearly STI indexes: R², the F-test,
overlap between the STI indexes, Durbin-Watson, stars, and why a close fit of two upward trends says little), the
Index performance sub-tab (skill against persistence, unweighted and population-weighted) and the STI Index report
(sections, configuration hash, Report Assets, reproduction code, parquet_data.zip).
Interactive panes: fit and trends by region and measure (dropdown); R² of yearly values against year-to-year changes;
a skill slider; error bars by design (dropdown). Practice cell: P7_REGION, P7_HIV, P7_STI.

# R: the page is an .Rmd section; each pane is a plotly figure with updatemenus over data frames from the cached runs.
"""
from __future__ import annotations

from stif.config import LABEL, POP_SOURCES

from .common import and_list, low, pfmt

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
    ("Residual degrees of freedom", "Data points minus coefficients fitted. Few of them (17 yearly values, 4 "
     "coefficients: 13) means a fragile fit."),
    ("VIF (variance inflation factor)", "How much the overlap between the explanatory variables inflates the "
     "uncertainty of a coefficient. Above 10: the variables carry almost the same information."),
    ("Durbin-Watson", "A check on yearly leftovers (residuals). Near 2: they look unrelated year to year. Far from 2: "
     "neighbouring years' leftovers resemble each other, so the classical standard errors are too small."),
    ("Spurious correlation", "Two series that both rise (or both fall) over the years fit each other closely "
     "whether or not they have anything to do with each other."),
    ("Stars", "Marks beside a coefficient: * p < 0.10, ** p < 0.05, *** p < 0.01 (classical standard errors)."),
    ("Fitted value", "What the model predicts for a year from that year's explanatory variables; the distance to the "
     "observed value is the residual."),
    ("Residual", "Observed minus fitted for one year: the part the model does not account for."),
    ("Index OLS", "STI Index sub-tab: each region's yearly HIV index regressed on its yearly gonorrhea, chlamydia and "
     "syphilis indexes (one point per year)."),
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
    o, run = c["ols_res"], c["run"]
    cfg, pc = run["cfg"], run["pc"]
    lab = cfg.region_label
    fits = o["fits"][o["fits"]["family"] == "own"]
    co = o["coefs"][(o["coefs"]["family"] == "own") & (o["coefs"]["term"] != "const")]
    pmin = co.groupby(["region", "hiv"])["p"].min().rename("pmin").reset_index()
    fits = fits.merge(pmin, on=["region", "hiv"])
    X = {"a": int(fits["first_year"].min()), "b": int(fits["last_year"].max()), "n": int(fits["n"].iloc[0]),
         "df": int(fits["df"].iloc[0]), "est_years": o["estimated_years"], "M": o.get("imputations", 0)}
    pv, dg = fits[fits["hiv"] == "hiv_prevalence"], fits[fits["hiv"] == "hiv_diagnoses"]
    X["prev_r2"], X["diag_r2"] = (pv["r2"].min(), pv["r2"].max()), (dg["r2"].min(), dg["r2"].max())
    X["prev_pF"] = pv["p_F"].max()
    X["diag_pF"] = (dg["p_F"].min(), dg["p_F"].max())
    X["vif"] = (fits["vif"].min(), fits["vif"].max())
    X["n_vif10"] = int((fits["vif"] > 10).sum())
    X["n_fits"] = len(fits)
    # F significant, no single coefficient significant (the rule IDX-OLS-04)
    both = fits[(fits["p_F"] < 0.05) & (fits["pmin"] >= 0.05)]
    X["n_F_nocoef"] = len(both)
    if len(both):
        r = both.sort_values("p_F").iloc[0]
        X["ex_F"] = {"region": lab(r["region"]), "region_key": r["region"], "hiv": LABEL[r["hiv"]], "pF": r["p_F"],
                     "pmin": r["pmin"], "vif": r["vif"], "r2": r["r2"]}
    X["dw"] = {"n_low": int((abs(fits["dw"] - 2) > 1).sum()), "min": fits["dw"].min(), "max": fits["dw"].max(),
               "low": F["ols"]["dw_low"]}
    ex = fits[fits["hiv"] == "hiv_prevalence"].sort_values("r2", ascending=False).iloc[0]
    X["best"] = {"region": lab(ex["region"]), "key": ex["region"], "r2": ex["r2"], "pF": ex["p_F"], "vif": ex["vif"],
                 "dw": ex["dw"], "hiv": LABEL[ex["hiv"]]}
    # levels against changes
    lc = fm.levels_vs_changes(cache=c)
    X["lc"] = {"n": int(lc["n_changes"].iloc[0]),
               "prev_lv": (lc.loc[lc["hiv"] == "hiv_prevalence", "r2_levels"].min(),
                           lc.loc[lc["hiv"] == "hiv_prevalence", "r2_levels"].max()),
               "prev_ch": (lc.loc[lc["hiv"] == "hiv_prevalence", "r2_changes"].min(),
                           lc.loc[lc["hiv"] == "hiv_prevalence", "r2_changes"].max()),
               "diag_lv": (lc.loc[lc["hiv"] == "hiv_diagnoses", "r2_levels"].min(),
                           lc.loc[lc["hiv"] == "hiv_diagnoses", "r2_levels"].max()),
               "diag_ch": (lc.loc[lc["hiv"] == "hiv_diagnoses", "r2_changes"].min(),
                           lc.loc[lc["hiv"] == "hiv_diagnoses", "r2_changes"].max())}
    row = lc[lc["design"] == f"{X['best']['key']} {X['best']['hiv']}"]
    X["best"]["r2_ch"] = float(row["r2_changes"].iat[0]) if len(row) else float("nan")
    # shared trends: correlation with the calendar year, over the window
    tc = fm.trend_correlations(c)
    X["trend_r"] = {m: (tc[LABEL[m]].min(), tc[LABEL[m]].max()) for m in ("hiv_prevalence", "hiv_diagnoses",
                                                                           "gonorrhea", "chlamydia", "syphilis")}
    # point size
    pts = o["points"]
    X["pop_src"] = POP_SOURCES.get(cfg.pop_source, cfg.pop_source)
    X["pop_base"] = cfg.pop_year_used
    g = pts.groupby("region")["population"].agg(["min", "max"])
    X["pop_range"] = {lab(r): (g.loc[r, "min"], g.loc[r, "max"]) for r in g.index}
    X["weighted"] = bool(cfg.weighted)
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


def _pmax(p: float) -> str:
    """'< 0.001' or '<= 0.034' for the largest of several p-values (reads 'every F-test p ...').
    # R: if (p < 0.001) "< 0.001" else sprintf("<= %.3f", p)"""
    return "< 0.001" if p < 0.001 else f"≤ {p:.3f}"


def build(M, F, c):
    """Append page 7 to the manual M.
    # R: the page's chunks, in order, in an .Rmd"""
    X = _facts(F, c)
    base = F["base"]
    pf = F["perf"]
    o = F["ols"]
    H = F["h_ix"]
    a, b = X["a"], X["b"]
    ex = X["ex_F"] if "ex_F" in X else None
    pa = X["perf"]
    oy = "-".join(map(str, c["ols_cfg"].years))          # Index OLS window of this run
    ey = "-".join(map(str, c["run"]["cfg"].eval_years))  # index-performance forecast years of this run

    M.page(
        7, "STI Index III: yearly models, the prediction check and the report",
        f"This page covers the last three sub-tabs of the STI Index tab that you open after the run: **Index OLS** "
        f"(does a region's HIV index follow its STI indexes from year to year?), **Index performance** (does last "
        f"year's STI index improve a one-year-ahead HIV prediction?) and **Report** (the PDF and the files that let "
        f"someone else rebuild it). All indexes are relative to the base year, **{base}**: a region's index is 1 in "
        f"{base}. The app describes association and change. It never estimates what one disease does to another, and "
        f"HIV diagnoses are not incidence.\n\n"
        f"The one idea to carry through this page: **a region contributes one number per year, and there are only "
        f"{X['n']} years.** Seventeen points is a short series; a close fit between two series that both drift in "
        f"the same direction over the years says little; and a prediction check on top of that tells you whether the "
        f"STI index adds anything beyond \"next year looks like this year\".",
        source=f"Configuration {F['h_ix']}.")

    # ---- Index OLS --------------------------------------------------------------------------------------------------
    M.sub("Index OLS: what one point per year means",
          f"The regression tabs on the earlier pages use counties as the data points: every county of a region "
          f"({min(len(v) for v in c['run']['cfg'].regions.values())} to {max(len(v) for v in c['run']['cfg'].regions.values())} here), "
          f"each in many years. **Index OLS** works at a much coarser level. For one region it takes the *regional "
          f"index* (the average of the region's county indexes, {base} = 1) and uses a single value per year: the "
          f"HIV index for that year, and the gonorrhea, chlamydia and syphilis indexes for that year. Over "
          f"{a}-{b} that is **{X['n']} yearly values per region**. \n\nEach model fits a straight-line recipe (an "
          f"ordinary least squares regression, OLS): *HIV index in a year = a constant + a × gonorrhea index + b × "
          f"chlamydia index + c × syphilis index + what is left over*. It has 4 numbers to estimate from "
          f"{X['n']} points, which leaves **{X['df']} residual degrees of freedom** (points minus numbers "
          f"estimated). That is little to go on, so every statement from this tab is fragile.\n\n"
          "Six things to know before reading the table:\n\n"
          "- **R².** The share of the HIV index's yearly ups and downs that the fitted values follow, from 0 (none) "
          "to 1 (all). An R² of 0.8 means the fitted line tracks 80% of the swings; it does not say *why*.\n"
          "- **F-test (p(F)).** Asks one question: do the three STI indexes, *taken together*, track the HIV index "
          "at all? A small p (below 0.05) says they do; it does not say which one.\n"
          "- **Why a large F can come with no single significant coefficient (VIF).** The three STI indexes rise and "
          "fall together over the years, so they carry nearly the same information. When two explanations overlap, "
          "the regression cannot tell which one deserves the credit: each coefficient is very uncertain even though "
          "the three together fit well. The **VIF** (variance inflation factor) measures this: a VIF of 10 means a "
          "coefficient's uncertainty is inflated roughly three-fold (the square root of 10) by the overlap. "
          "Above 10 is the usual alarm.\n"
          "- **Durbin-Watson (DW).** Looks at the yearly leftovers (what the model misses). If a year's leftover "
          "tends to resemble the previous year's, each year is not a fresh, independent piece of evidence, and the "
          "classical standard errors, p-values and stars are **too small**: the model looks more certain than it "
          "is. DW near 2 means no strong sign of this; far from 2 (this manual flags a distance above 1) means "
          "yearly values that follow each other.\n"
          "- **Stars.** `*` p < 0.10, `**` p < 0.05, `***` p < 0.01, from those classical standard errors. Treat "
          "them as a rough guide, and distrust them where DW is far from 2.\n"
          "- **A close fit of two upward trends says little (spurious correlation).** Any two series that both "
          "drift up over the years fit each other closely, whether or not they have anything to do with each "
          "other. Prevalence is the clearest case: it counts everyone living with diagnosed HIV, so it changes "
          "slowly and trends with almost anything that also trends. Its R² is high almost by construction. "
          "Compare the two panes below: how well does the model do once the shared trend is removed?")

    M.md("**Teaching pane 1: one point per year.** Choose a region and an HIV measure from the dropdown. The dark line is "
         "the region's yearly HIV index, the dashed line is what the three-STI model fits for each year, and the three "
         "thin lines are the gonorrhea, chlamydia and syphilis indexes. Hover for a year's values. The dotted lines "
         f"mark 1 and the base year ({base}), where every regional index equals 1; the grey band is a year whose STI "
         "values are the app's forecasts, not data. Look for the shared direction: when the lines move together "
         "over the years the fit is easy, and that is not evidence about why.")
    M.code('''# Teaching pane 1: a region's yearly HIV index, its fitted value from the three STI indexes, and the STI indexes
# R: plotly::plot_ly() with layout(updatemenus = list(...)) over the regional index series
from manual_pages.fig_index_models import fit_and_trends_fig
fit_and_trends_fig(cache)''')
    M.md(f"What the pane shows for California. Over {a}-{b}, the HIV prevalence index of every region trends: its "
         f"correlation with the calendar year runs from {_lo_hi(X['trend_r']['hiv_prevalence'])} across the four regions "
         f"(1 would be a perfectly straight rise, -1 a straight fall). The three STI indexes trend too "
         f"(gonorrhea {_lo_hi(X['trend_r']['gonorrhea'])}, chlamydia {_lo_hi(X['trend_r']['chlamydia'])}, syphilis "
         f"{_lo_hi(X['trend_r']['syphilis'])}), so prevalence and the STI indexes move in step with *the calendar*. "
         f"The HIV diagnoses index, a yearly flow rather than a running total, trends much less "
         f"({_lo_hi(X['trend_r']['hiv_diagnoses'])}). The correlations with the year, by region:")
    M.code('''# Correlation of each index with the calendar year, by region (how strongly each series simply trends)
# R: sapply(index_columns, function(m) cor(region_series$year, region_series[[m]]))
from manual_pages.fig_index_models import trend_correlations
trend_correlations(cache)''')

    M.panel(
        "Index OLS",
        "a sub-tab computed on demand (**Run Index OLS**): each region's yearly HIV index regressed on its own yearly "
        "gonorrhea, chlamydia and syphilis indexes (one point per year), with stacked figures and tables.",
        ['''# The app's Index OLS figure: HIV prevalence, one panel per region (x = fitted index, y = observed index)
# R: ggplot(points, aes(yhat, y, size = population)) + geom_abline() + facet_wrap(~ region, ncol = 1)
figures.index_ols_fig(cache['ols_res'], 'own', 'hiv_prevalence')''',
         '''# The app's Index OLS table, HIV prevalence: one row per region (est*** (se), N, R², F, DW, max VIF)
# R: modelsummary::modelsummary(models_by_region, stars = TRUE)
io.table_num(cache['ols_res'], 'own', 'hiv_prevalence').display()'''],
        "Each dot is one year of one region. Across (x) is the **fitted index**, the value the three STI indexes "
        "predict for the HIV index that year; up (y) is the **observed HIV index**. The grey line is y = x: a dot on "
        "it is a year the model gets exactly right, and a dot's vertical distance from it is that year's leftover. "
        "The small number beside a dot is its year. The table's columns: each coefficient with its standard error in "
        "brackets and stars; **N** (years); **R²** and **Adj. R²** (R² corrected for the number of explanatory "
        "variables); **F (df)** and **p(F)** (all three STI coefficients zero at once); **DW**; **Max VIF**. With "
        f"multiple imputation the table also has **Max λ**, the largest between-imputation share of a coefficient's "
        f"variance (not the share of HIV counts imputed). **Dot size** is the region's population that year, from the run's "
        f"population source ({X['pop_src']}, the nearest available year if the source lacks one): "
        f"{and_list(f'{k} {v[0] / 1e6:.2f} to {v[1] / 1e6:.2f} million' for k, v in X['pop_range'].items())}. "
        f"It changes year by year; it is **not** the population base year ({X['pop_base']}), and with weighting off "
        "(this example) it only sizes the dots: it does not enter the regression, which counts every year equally. "
        "Size is scaled to the largest region-year in the figure.",
        f"Configuration {F['h_ols']}, {X['n']} years per region, {X['df']} residual degrees of freedom, relative to "
        f"{base}. **Prevalence fits closely**: R² {_lo_hi(X['prev_r2'])}, every F-test p {_pmax(X['prev_pF'])}. "
        f"**Diagnoses fit less well**: R² {_lo_hi(X['diag_r2'])}, F-test p {X['diag_pF'][0]:.3f} to "
        f"{X['diag_pF'][1]:.3f}. The close prevalence fit is expected, not a finding about STIs: prevalence changes "
        f"slowly and trends, and so do the STI indexes (see the trend correlations above); the year-to-year pane "
        f"below shows how much of the fit survives once the trend is removed. \n\nThe three STI indexes overlap strongly "
        f"(largest VIF {_lo_hi(X['vif'], 1)}; {X['n_vif10']} of {X['n_fits']} models have a VIF above 10), so "
        f"single coefficients are imprecise even when F is large"
        + (f": in {ex['region']}, {ex['hiv']}, the F-test gives p {pfmt(ex['pF'])} while the smallest "
           f"coefficient p-value is {ex['pmin']:.2f}" if ex else "")
        + (f".\n\nDurbin-Watson is far from 2 in {and_list(o['dw_low'])}, so the classical standard errors there are "
           "too small" if o["dw_low"] else "") + ". The 2024 STI values are the app's forecasts, not data"
 + ".",
        [f"**Years** → {oy} → the window (changing it changes R² and everything else).",
         "**Primary, HIV diagnoses: + HIV prevalence index in t−1** → off (D-52).",
         "**Ad hoc: HIV(R) on every region's** → none ticked; **Intercept in the ad hoc tests** → on.",
         "**Supplemental equations** → none ticked (AR(1) options)."],
        [("IDX-OLS-01", "index_ols fits: df <= 2", "This model has {df} residual degrees of freedom; its estimates are "
          "not reliable.", "stif/index_ols.py; D-50"),
         ("IDX-OLS-02", "index_ols fits: abs(dw - 2) > 1 (threshold proposed here)", "The residuals are serially "
          "correlated (Durbin-Watson {dw}), so the standard errors are too small.", "Methods M9; D-50"),
         ("IDX-OLS-03", "index_ols fits: vif > 10", "The STI indexes move together (max VIF {vif}); single "
          "coefficients are imprecise even when the F-test is large.", "Methods M9; D-50"),
         ("IDX-OLS-04", "index_ols fits: p_F < 0.05 and every slope coefficient p >= 0.05", "Together the STI indexes "
          "track {region}'s HIV {measure} index over the years (F p = {p_F}), but no single STI can be singled "
          "out.", "stif/index_ols.py; D-50"),
         ("IDX-OLS-05", "index_ols fits: r2 > 0.8 and (r2 - r2 of the same model on year-to-year changes) > 0.5; the "
          "changes model is computed from region_index (fig_index_models.levels_vs_changes)", "{region}'s HIV {measure} "
          "index fits closely over the years (R² {r2}), but largely because it and the STI indexes trend in the same "
          "direction; on year-to-year changes the same model has R² {r2_changes}. Do not read a close fit of trending "
          "series as evidence that one disease follows another.", "Methods M9 (reading the results); this page"),
         ("IDX-OLS-06", "index_ols fits: n <= 20", "{region} has {n} yearly values for this model: few data points, so a "
          "different window or one unusual year can change the result.", "Methods M9; this page"),
         ("IDX-OLS-07", "index_ols coefs: p < 0.10, 0.05, 0.01", "Stars mark a coefficient's p-value below 0.10 (*), "
          "0.05 (**) or 0.01 (***), from classical standard errors; where Durbin-Watson is far from 2 they are too "
          "optimistic.", "index_ols.STARS_NOTE; D-50"),
         ("IDX-OLS-08", "figure_points.population; always", "A dot's size is {region}'s population in that year from "
          "{population source} (the nearest available year if the source lacks one), scaled to the largest "
          "region-year in the figure. It is not the population base year, and with weighting off it does not enter "
          "the regression.", "index_ols.region_population; D-50"),
         ("IDX-OLS-09", "ols_res.estimated_years includes a year in the window", "{year}'s STI values in this model "
          "are forecasts; the standard errors ignore their forecast error.", "index_ols.table_notes; D-45")],
        [("Q-IDX-13", "Why is F significant when no coefficient is?", "Together the STI indexes track {region}'s HIV "
          "{measure} index over the years (F p = {p_F}), but no single STI can be singled out. The STI indexes move "
          "together (max VIF {vif}); single coefficients are imprecise even when the F-test is large.",
          "IDX-OLS-04, IDX-OLS-03"),
         ("Q-OLS-01", "Why is the R² so high for prevalence?", "{region}'s HIV {measure} index fits closely over the "
          "years (R² {r2}), but largely because it and the STI indexes trend in the same direction; on year-to-year "
          "changes the same model has R² {r2_changes}. Do not read a close fit of trending series as evidence that one "
          "disease follows another.", "IDX-OLS-05"),
         ("Q-OLS-02", "What does the Durbin-Watson number mean?", "The residuals are serially correlated (Durbin-Watson "
          "{dw}), so the standard errors are too small. Near 2 is fine; far from 2 (here, more than 1 away) means "
          "yearly leftovers follow each other.", "IDX-OLS-02"),
         ("Q-OLS-03", "Is 17 yearly values enough?", "{region} has {n} yearly values for this model: few data points, "
          "so a different window or one unusual year can change the result. This model has {df} residual degrees of "
          "freedom.", "IDX-OLS-06, IDX-OLS-01"),
         ("Q-OLS-04", "What does the size of a dot mean?", "A dot's size is {region}'s population in that year from "
          "{population source} (the nearest available year if the source lacks one), scaled to the largest "
          "region-year in the figure. It is not the population base year, and with weighting off it does not enter "
          "the regression.", "IDX-OLS-08"),
         ("Q-OLS-05", "Which STI explains HIV best?", "Together the STI indexes track {region}'s HIV {measure} index "
          "over the years (F p = {p_F}), but no single STI can be singled out. The app describes association and "
          "never estimates what one disease does to another.", "IDX-OLS-04, IDX-OLS-03")],
        "Classical OLS over years; under imputation Rubin's rules and the D1 F-test (the HIV index is the mean "
        f"over the {F['M']} imputations in the figure). Methods M9; point size: index_ols.region_population.",
        steps=["Run the STI Index first (**Compute index**), then open the **Index OLS** sub-tab.",
               f"Set **Years** (the default is {oy}). Leave **Primary, HIV diagnoses: + HIV prevalence index in "
               "t−1** unticked unless you want the lagged-prevalence version (D-52).",
               "Click **Run Index OLS**. It is fast (a few dozen numbers per region).",
               "Read the table row by row: R² and p(F) first, then **Max VIF** and **DW**, and only then the "
               "coefficients and stars."],
        can=["Whether a region's yearly HIV index and its three yearly STI indexes moved together over the window.",
             "Which models fit poorly (low R², large p(F)), where DW or VIF signal fragile standard errors, and how "
             "few residual degrees of freedom each has.",
             "How the same region looks in prevalence and diagnoses (a stock and a flow)."],
        cannot=["That an STI index, or any STI, leads to, causes or predicts HIV: this is association between two "
                "short yearly series, and shared upward trends alone produce a close fit.",
                "Which of the three STI indexes matters: they overlap too much to separate (VIF).",
                "Anything about individual counties: each region contributes one number per year.",
                "That prevalence 'fits better' than diagnoses for a substantive reason: its slow, trending nature "
                "explains most of the gap."],
        report=(f"Over {a}-{b} ({X['n']} yearly values per region, index relative to {base}), the regional HIV "
                f"prevalence index moved together with the three STI indexes (R² {_lo_hi(X['prev_r2'])} across the "
                f"four regions; F-test p {_pmax(X['prev_pF'])} in every region). Because the STI indexes "
                f"overlap strongly (largest VIF {X['vif'][1]:.1f}) and all the series trend over the years, we "
                f"do not interpret single coefficients and describe the fit as shared trend, not association "
                f"beyond trend. (Configuration {F['h_ols']}.)"),
        check=[("The F-test p is small but no coefficient has a star. Is something wrong?",
                f"No. The three STI indexes overlap (max VIF {X['vif'][1]:.1f} here), so each coefficient is "
                "imprecise while the three together fit. " + (
                    f"In {ex['region']}, {ex['hiv']}, F p {pfmt(ex['pF'])} and the smallest coefficient p is "
                    f"{ex['pmin']:.2f}." if ex else "")),
               ("Prevalence has R² near 0.9. Does the STI index follow HIV prevalence?",
                f"Not necessarily. Prevalence trends and so do the STI indexes; on year-to-year changes the same "
                f"models have R² {_lo_hi(X['lc']['prev_ch'])}, against {_lo_hi(X['lc']['prev_lv'])} in levels."),
               ("What does a Durbin-Watson of 0.9 tell you about the stars?",
                "Yearly leftovers follow each other, so the classical standard errors are too small and the stars are "
                "too optimistic."),
               (f"With weighting off, does the {X['pop_base']} population base year affect the Index OLS figure?",
                f"No. Dots are sized by each year's own population from {X['pop_src']}, and nothing about "
                "population enters the regression.")])

    M.md(f"**Teaching pane 2: how much of the fit is shared trend?** The dark bar is the R² you see in the Index OLS "
         f"table (yearly values). The gold bar is the R² of the *same* regression run on year-to-year changes (each "
         f"index minus the year before, {X['lc']['n']} changes per region), which removes any steady rise or fall. A "
         f"large drop from dark to gold means the fit came mostly from sharing a direction over the years. The gold bars "
         f"are computed here from the run's regional series; they can differ from the table in the last decimal because "
         f"of how the imputed HIV counts are averaged.")
    M.code('''# Teaching pane 2: R² of the Index OLS models on yearly values vs on year-to-year changes, by design
# R: summary(lm(hiv ~ gon + chl + syp))$r.squared vs summary(lm(diff(hiv) ~ diff(gon) + diff(chl) + diff(syp)))$r.squared
from manual_pages.fig_index_models import levels_vs_changes_fig
levels_vs_changes_fig(cache)''')
    M.md(f"For California the prevalence models fall from R² {_lo_hi(X['lc']['prev_lv']).replace(' to ', '-')} on yearly values to "
         f"{_lo_hi(X['lc']['prev_ch']).replace(' to ', '-')} on year-to-year changes; the diagnoses models, which trend less, go from "
         f"{_lo_hi(X['lc']['diag_lv']).replace(' to ', '-')} to {_lo_hi(X['lc']['diag_ch']).replace(' to ', '-')}. So most of what looks like prevalence "
         f"\"following\" the STI indexes is a shared direction over {a}-{b}. The changes regression is not a better "
         f"model of the index question (it has only {X['lc']['n']} points and discards the long-run level "
         f"information); it is a way to see how much of the close fit is trend. *(Configuration {F['h_ols']}.)*")

    M.practice(
        "Pick a region (R1-R4), an HIV measure and an STI, then run the cell. It prints the Index OLS fit for the "
        "region and measure (R², F-test, VIF, Durbin-Watson, and each coefficient) and the Index performance skill for "
        "the design, each with a sentence saying what it means. Try `P7_REGION = \"R2\"` with `P7_HIV = "
        "\"hiv_diagnoses\"` (a significant F with no significant coefficient), then `\"hiv_prevalence\"` (a close fit "
        "that mostly reflects trend).",
        '''# Practice: the Index OLS fit and the Index performance skill for one region, HIV measure and STI
# R: summary(lm(hiv ~ gon + chl + syp, data = region_series)); 1 - rmse_model / rmse_naive
P7_REGION = "R3"                  # R1, R2, R3 or R4
P7_HIV = "hiv_prevalence"         # "hiv_prevalence" or "hiv_diagnoses"
P7_STI = "gonorrhea"              # "gonorrhea", "chlamydia" or "syphilis"
from manual_pages.fig_index_models import ols_summary, skill_summary
print("INDEX OLS (one point per year)")
print(ols_summary(cache, P7_REGION, P7_HIV))
print()
print("INDEX PERFORMANCE (one-year-ahead prediction against persistence)")
print(skill_summary(cache, P7_REGION, P7_HIV, P7_STI))''')

    # ---- Index performance ------------------------------------------------------------------------------------------
    M.sub("Index performance: skill against persistence",
          f"Index OLS asks whether the series move together. **Index performance** asks a more practical question, "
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
    M.md("**Teaching pane 3: slide the skill.** Persistence's typical error is fixed at 1.00 (any unit). Move the "
         "slider to set the model's typical error and read the skill, and what it means in words. Skill 0 is a tie; "
         "positive means the model wins; negative means carrying last year forward would have been better.")
    M.code('''# Teaching pane 3: skill = 1 - RMSE(model) / RMSE(persistence), with a slider for the model's error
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
         '''# Teaching pane 4: typical prediction error of persistence and of the model, by design (dropdown)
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
        ['''# The sections you can tick (reports.INDEX_SECTION_LABELS); Index OLS and pooled OLS are off by default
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
        "ticked by default (**Index OLS** and pooled OLS are off, because they add their own settings to the "
        "record). The second shows what the **configuration hash** is made of: the settings (regions, base year, "
        "weighting, suppression mode, model specifications, evaluation period) and a fingerprint of every data file; "
        "the time stamp, the report's own file, the list of sections, the appendix choice and the data-release "
        "label are left out, so ticking different sections does not change it.",
        f"A report of this run carries configuration {H} in every page footer, whichever sections are ticked "
        f"(D-46). It describes {F['n_assigned']} counties in {F['n_regions']} regions ({F['regions']}), base year "
        f"{base}, unweighted, suppressed HIV counts {('multiply imputed (' + str(F['M']) + ' imputations)') if F['M'] else 'handled as set'}. "
        f"The same run with the **Index OLS** section ticked adds that section's settings to the record and so has "
        f"a different hash ({F['h_ols']} is the Index OLS record of this run).\n\nThe same settings were archived on "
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
         ("RPT-IDX-04", "record has index_ols or pooled_ols block", "This report includes the Index OLS (or pooled "
          "OLS) section, so its hash differs from the same run without it: those sections' settings are part of the "
          "configuration.", "reports.INDEX_OPT_IN_SECTIONS; D-50, D-54"),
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
          "hash is the same for any choice of sections (except that Index OLS and pooled OLS add their settings when "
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
                "Yes: the choice of sections is not hashed. The exception is Index OLS and pooled OLS, whose settings "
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
