"""The Index OLS report section and stand-alone PDF (D-50). Archived (D-85)."""
from __future__ import annotations

from datetime import datetime

from ... import pdf_figures as pf
from ... import records
from ...config import HIV_MEASURES, POP_SOURCES, STATE_NAMES
from ...reports import Builder, _finish, _methods_appendix, _record_section, inch
from . import figures, methods
from . import model as io


def index_ols_section(b: Builder, ols_res: dict):
    """The Index OLS results: primary (own-index) models, the ad hoc cross-region tests and the supplemental dynamic
    models that were chosen, each as stacked region figures (primary and ad hoc) and a table per HIV measure."""
    o, cfg = ols_res["cfg"], ols_res["index_cfg"]
    a, z = o.years
    M = ols_res.get("imputations") or 0
    b.h1("Index OLS: regional time-series regressions")
    b.p(f"Each model below is fitted by OLS to the regional index series, one observation per year from {a} to {z}: "
        f"the region's {'population-weighted' if cfg.weighted else 'unweighted'} mean of its county indexes "
        f"(base {cfg.base_year}). The primary model regresses a region's HIV index on its own gonorrhea, chlamydia "
        "and P&S syphilis indexes, with the region's intercept (its fixed effect; each region has its own "
        "regression). These are associations over a handful of years: serial correlation is likely (Durbin-Watson "
        "in the tables) and the three STI indexes trend together (largest VIF). "
        + (f"Suppressed HIV counts are multiply imputed: every model is fitted on each of the {M} completed panels "
           "and pooled by Rubin's rules, the F-test by the D1 statistic (Methods M9)." if M else
           "Inference is classical OLS (Methods M9)."))
    b.equation(r"$\bar{w}^{HIV}_{R,t}=\beta_{0,R}+\beta_{G}\,\bar{w}^{G}_{R,t}+\beta_{C}\,\bar{w}^{C}_{R,t}+"
               r"\beta_{S}\,\bar{w}^{S}_{R,t}+\varepsilon_{R,t}$")
    cap = ("Observed index against the fitted X′β̂, one panel per region. Grey line: y = x (a point's vertical "
           "distance from it is that year's residual). Point diameter ∝ the region's population that year "
           f"({POP_SOURCES.get(cfg.pop_source, cfg.pop_source).split(' (')[0]}; one scale); labels are years.")

    def block(family, hiv, option="", figure=True):
        nt = io.table_num(ols_res, family, hiv, option)
        title = io.table_title(ols_res, family, hiv, option)
        if nt is None:
            b.p(f"*{title}: no region has enough years for this model.*", "note")
            return
        if figure:
            b.figure(figures.index_ols(ols_res, family, hiv, option), f"{title}. {cap}", width=4.4 * inch)
        b.table(nt.display(), title, notes=io.table_notes(ols_res, family, hiv, option), num=nt, font_size=6.2,
                col_widths=[w * inch for w in io.pdf_col_widths(nt)])

    b.h2("Primary: each region's HIV index on its own STI indexes")
    if o.diag_prev_lag:
        b.p("The HIV diagnoses model also takes the region's HIV prevalence index a year earlier (δ), read from the "
            "full series, so a window starting in 2008 loses its first year. Prevalence in t is not put on diagnoses "
            "in t−1: prevalence is a stock that holds every diagnosis through its year, so that association is "
            "mechanical, while prevalence in t−1 holds none of year t's diagnoses (Methods M9). The prevalence model "
            "is unchanged.")
        b.equation(r"$\bar{w}^{D}_{R,t}=\beta_{0,R}+\beta_{G}\,\bar{w}^{G}_{R,t}+\beta_{C}\,\bar{w}^{C}_{R,t}+"
                   r"\beta_{S}\,\bar{w}^{S}_{R,t}+\delta\,\bar{w}^{P}_{R,t-1}+\varepsilon_{R,t}$")
    for hiv in HIV_MEASURES:
        block("own", hiv)
    if o.cross:
        b.h2("Ad hoc: each region's HIV index on every region's index of one STI")
        b.p("Does a region's HIV index move with the other regions' STI indexes, holding its own fixed? One STI at a "
            "time, every assigned region's index of it on the right-hand side, one regression per dependent region"
            + ("." if o.cross_intercept else "; fitted without an intercept, as asked, so R² is uncentred and F "
               "tests that every coefficient is 0."))
        b.equation(r"$\bar{w}^{HIV}_{k,t}=" + (r"\beta_{0}+" if o.cross_intercept else "")
                   + r"\sum_{R}\beta_{R}\,\bar{w}^{j}_{R,t}+\varepsilon_{k,t},\quad j\in\{G,C,S\}$")
        for sti in o.cross:
            for hiv in HIV_MEASURES:
                block("cross", hiv, sti)
    if o.dynamic:
        b.h2("Supplemental equations: AR(1) behaviour of the HIV index and interactions")
        b.p("The primary model plus the region's HIV index a year earlier (ρ, its AR(1) coefficient), alone or with "
            "one cross interaction: the lagged HIV index times one STI index. Both factors of the interaction are "
            "centred at the sample means, so ρ is the persistence at the mean STI index and each STI coefficient the "
            "effect at the mean lagged HIV index. The lag is read from the full series; HIV data begin in 2008, so a "
            "window starting in 2008 loses its first year.")
        b.equation(r"$\bar{w}^{HIV}_{R,t}=\beta_{0,R}+\sum_{j}\beta_{j}\,\bar{w}^{j}_{R,t}+\rho\,"
                   r"\bar{w}^{HIV}_{R,t-1}+\gamma\,(\bar{w}^{HIV}_{R,t-1}-\bar{h})(\bar{w}^{j}_{R,t}-\bar{z}_{j})+"
                   r"\varepsilon_{R,t}$")
        for opt in o.dynamic:
            for hiv in HIV_MEASURES:
                block("dynamic", hiv, opt, figure=False)


def index_ols_report(res: dict, ols_res: dict, rec: dict, author: str = "", appendix: bool = True,
                     capture: dict | None = None) -> bytes:
    """The Index OLS tab's own report: configuration summary, region map, the Index OLS section, the configuration
    record and (optionally) the mathematical appendix."""
    cfg = res["cfg"]
    sname = STATE_NAMES.get(cfg.state, cfg.state)
    o = ols_res["cfg"]
    b = Builder()
    b.title_block(f"{sname} Index OLS by Region",
                  [f"Regional time-series regressions, {o.years[0]}-{o.years[1]} · {datetime.now():%B %-d, %Y}"],
                  author)
    _record_section(b, rec, full=False)
    b.figure(pf.region_map(cfg.state, dict(cfg.assignment), cfg.names, f"{sname}: regional assignment"),
             "Regions R1-R4 as assigned for this run; every model below uses the regional index series.")
    index_ols_section(b, ols_res)
    _record_section(b, rec, full=True)
    if appendix:
        _methods_appendix(b, methods.INDEX_OLS_SECTIONS, rec, methods.sections())
    return _finish(b, f"{sname} Index OLS by Region", author, rec, capture)


def index_ols_pdf(run: dict, ols, author: str = "", appendix: bool = True) -> tuple[bytes, dict]:
    """The stand-alone report of a finished STI Index run, with its own record and hash (not archived in reports/)."""
    o = ols.normalised()
    rec = {**records.index_record(run["res"], run["pc"], ols=o, report_type="sti_index_ols"),
           "math_appendix": bool(appendix)}
    return index_ols_report(run["res"], io.compute(run["res"], o), rec, author=author, appendix=appendix), rec
