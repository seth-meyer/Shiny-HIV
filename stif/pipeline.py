"""Headless runs: the exact code path the app's Run buttons use, callable without a browser.

The Forecasts and STI Index tabs call `run_forecast` / `run_index` inside their ExtendedTasks, and
`scripts/make_report.py` and the tests call the same functions, so a PDF built from the command line is the PDF the
app would have built for the same configuration (same configuration hash).

# R: think of this file as the `targets` pipeline behind the Shiny app: pure functions, no reactivity.
"""
from __future__ import annotations

import threading

import numpy as np

from . import assets, codegen, data
from . import forecast as fc
from . import imputation as imp
from . import index_lasso as il
from . import pooled_ols as po
from . import records, region_suggest, reports
from . import sti_forecast as sf
from . import sti_index as si
from . import watchdog
from .region_suggest import RegionSource

# matplotlib's pyplot and the report Builder's temporary files are not safe for two builds at once; report downloads
# now run in worker threads (so the app stays responsive and the hang watchdog can speak), so they take turns.
BUILD_LOCK = threading.Lock()
from .config import HIV_MEASURES, LABEL, POOLS, STATE_NAMES, STIS


class RunError(RuntimeError):
    """A configuration that cannot be fitted (too few counties or years). The message is shown to the user."""


# ---------------------------------------------------------------------------------------------------------------------
# Forecasts
# ---------------------------------------------------------------------------------------------------------------------
def run_forecast(state: str, spec: fc.Spec, models: tuple[str, ...], pool_mode: str = "state",
                 basket: tuple[str, ...] = ()) -> dict:
    """Rolling-origin back-test plus final forecast for every model, and the spatial diagnostics.

    # R: purrr::map(models, ~ rolling_forecast(pool, spec, .x)) |> combine_forecasts()
    """
    watchdog.beat("training pool")
    pool = fc.pool_counties(state, pool_mode, tuple(basket), spec)
    what = f"{LABEL[spec.target]} data in {STATE_NAMES.get(state, state)}"
    if len(pool) < 2:
        hint = (" Choose 'State + out-of-state neighbours' to train on the bordering counties too."
                if pool_mode != "state_ring" else "")
        raise RunError(f"The training pool has fewer than two counties with {what}.{hint}")
    parts = [fc.rolling_forecast(tuple(pool), spec, m) for m in models]
    bt = fc.combine_forecasts(parts)
    if bt["first_forecast"] is None:
        raise RunError(f"Too few years of {what} to back-test: the model needs {spec.lags} lagged years plus at least "
                       "one training year before the first forecast.")
    actual = fc.actuals(pool, spec.target, spec.mode)
    watchdog.beat("Moran's I of the rates")
    mr = fc.moran_by_year(pool, spec.target, spec)
    watchdog.beat("Moran's I of the forecast errors")
    rr = fc.residual_moran(bt, pool, models[0], spec)
    return {"key": (state, spec, tuple(models), pool_mode, tuple(sorted(basket))), "pool": pool, "bt": bt,
            "actual": actual, "moran": (mr, rr)}


def ml_context(run: dict, year_t: int, county: str | None, basket: list[str], ablation=None,
               ablation_model: str | None = None) -> dict:
    """The dictionary `reports.ml_report` and `records.ml_record` read (what the Report button assembles)."""
    state, spec, models, pool_mode, _ = run["key"]
    models = list(models)
    pool = set(run["pool"])
    f = county if county in pool else None
    table, pick, reason = (fc.summary_table(run["bt"], run["actual"], f, year_t, models) if f else (None, "", ""))
    a = run["actual"]
    yr = a[(a["year"] == year_t) & a["rate"].notna()].set_index("fips")["rate"]
    lisa = fc.lisa(run["pool"], np.log1p(yr), spec) if len(yr) else None
    return {"state": state, "spec": spec, "models": models, "pool": run["pool"], "pool_mode": pool_mode,
            "pool_label": POOLS[pool_mode], "basket": [x for x in basket if x in pool],
            "names": data.county_names(state), "year_t": year_t, "bt": run["bt"], "actual": run["actual"],
            "table": table, "pick": pick, "reason": reason, "county": f, "moran": run["moran"], "lisa": lisa,
            "ablation": ablation, "ablation_model": ablation_model}


def ml_pdf(ctx: dict, sections: list[str], index_cfg=None, author: str = "",
           archive: bool = True, appendix: bool = True) -> tuple[bytes, dict]:
    rec = {**records.ml_record(ctx, sections, index_cfg), "math_appendix": bool(appendix)}
    with BUILD_LOCK:
        pdf = reports.ml_report(ctx, rec, sections, author=author, appendix=appendix)
    if archive:
        reports.archive(pdf, rec)
    return pdf, rec


def ml_assets(ctx: dict, sections: list[str], index_cfg=None, author: str = "",
              appendix: bool = True, archive: bool = True) -> tuple[bytes, str]:
    """Report Assets (stif/assets.py): report.qmd + the PDF's figures and tables, same configuration hash."""
    rec = {**records.ml_record(ctx, sections, index_cfg), "math_appendix": bool(appendix)}
    cap = {"pdf": False}
    with BUILD_LOCK:
        reports.ml_report(ctx, rec, sections, author=author, appendix=appendix, capture=cap)
        zbytes, name = assets.build(cap, rec, rec["report_type"])
    if archive:
        reports.archive_extra(zbytes, rec, "assets")
    return zbytes, name


# ---------------------------------------------------------------------------------------------------------------------
# STI Index
# ---------------------------------------------------------------------------------------------------------------------
def run_index(cfg: si.IndexConfig) -> dict:
    """The 2024 STI forecasts by region (first, D-45), then the index, regressions, inference, robustness, the
    predictive check and the OLS forecast back-test (Table A)."""
    if not cfg.regions:
        raise RunError("Assign counties to at least one region first.")
    if sf.uses_ml(cfg):
        watchdog.beat("2024 STI forecasts by region: Ridge, LASSO and elastic net")
        sf.ml_forecasts(cfg.state, sf.region_key(cfg))          # cached: si.compute() reads the same forecasts
    try:
        res = si.compute(cfg)
    except imp.ImputationError as exc:          # an imputation model with no finite fit, explained (D-81)
        raise RunError(str(exc)) from exc
    r = res.get("results")
    if r is None or len(r) == 0:
        raise RunError(_no_overlap_message(cfg, res))
    watchdog.beat("index performance check")
    pc = si.predictive_check(cfg)
    watchdog.beat("STI forecast back-test (Table A)")
    return {"cfg": cfg, "res": res, "pc": pc, "bt": si.forecast_backtest(cfg.state, cfg.mode)}


def _no_overlap_message(cfg: si.IndexConfig, res: dict) -> str:
    """Why no regression could be run: say which measures have county data, and in which years."""
    rates = res.get("rates")
    fips = {f for f, _ in cfg.assignment}
    have = []
    if rates is not None and len(rates):
        r = rates[rates["fips"].isin(fips) & rates["rate"].notna()]
        for m in (*HIV_MEASURES, *STIS):
            yrs = r.loc[r["disease"] == m, "year"]
            have.append(f"{LABEL[m]} {int(yrs.min())}-{int(yrs.max())} ({r.loc[r['disease'] == m, 'fips'].nunique()} "
                        f"counties)" if len(yrs) else f"{LABEL[m]} none")
    msg = (f"No county-year in {STATE_NAMES.get(cfg.state, cfg.state)} has both an HIV index and an STI index for "
           f"base year {cfg.base_year}, so there is nothing to regress. Data in the assigned counties: "
           + "; ".join(have) + ".")
    if rates is not None and len(rates):
        b = rates[rates["fips"].isin(fips) & rates["rate"].notna() & (rates["year"] == cfg.base_year)]
        if b.empty:
            msg += f" No assigned county has data in {cfg.base_year}: an index needs a base-year level to divide by."
    notes = {"AK": " AtlasPlus suppresses every county HIV value in Alaska, and with no published HIV rate there is "
                   "no 13+ denominator to place the suppression bounds on, so no mode of the toggle can fill them.",
             "CT": " Connecticut's 2020+ data are on its nine planning regions and earlier data on the eight legacy "
                   "counties, so no planning region has a pre-2020 base year; try base year 2023."}
    return msg + notes.get(cfg.state, "")


def _pooled_for(run: dict, sections: list[str], pooled) -> tuple:
    """(PooledConfig, pooled results) when the report builds the pooled OLS section, else (None, None). Default
    window: the main sample's years (D-54)."""
    if "pooled_ols" not in sections:
        return None, None
    p = (pooled or po.PooledConfig(po.main_years(run["res"]))).normalised()
    watchdog.beat("pooled OLS by region")
    return p, po.compute(run["res"], p)


def index_pdf(run: dict, author: str = "", archive: bool = True, appendix: bool = True,
              sections: list[str] | None = None, lasso: dict | None = None, pooled=None) -> tuple[bytes, dict]:
    """The STI Index PDF; `sections` (keys of reports.INDEX_SECTION_LABELS) builds only those sections, a la carte
    (D-46); None builds the default set (all but the opt-in Index LASSO and pooled OLS). `lasso` is the
    result of run_index_lasso on this run, or None when it was not run (the section then says so); `pooled`
    (pooled_ols.PooledConfig) sets the pooled OLS section's window. The configuration summary and record are always included."""
    sections = reports.index_sections(sections)
    lasso = lasso if "index_lasso" in sections else None
    p, pooled_res = _pooled_for(run, sections, pooled)
    rec = {**records.index_record(run["res"], run["pc"], lasso=lasso["cfg"] if lasso else None, pooled=p),
           "math_appendix": bool(appendix), "report_sections": sections}
    if pooled_res is not None:
        pooled_res["config_hash"] = rec["config_hash"]           # the tables cite the report's own hash
    with BUILD_LOCK:
        pdf = reports.index_report(run["res"], run["pc"], run["bt"], rec, author=author, appendix=appendix,
                                   sections=sections, lasso_res=lasso, pooled_res=pooled_res)
    if archive:
        reports.archive(pdf, rec)
    return pdf, rec


def year_maps(run: dict, year: int) -> dict[str, bytes]:
    """The report's two index maps for any year of a run, every year against the run's one base year: {"HIV": png, "STI":
    png}. The report draws only the base year (D-57); 2024 STI values are forecasts and the title says so.
    # R: purrr::map(years, ~ index_map(res, year = .x))"""
    from . import pdf_figures
    res = run["res"]
    base = res["cfg"].base_year
    sets = {"HIV": ("hiv_prevalence", "hiv_diagnoses"), "STI": ("gonorrhea", "chlamydia", "syphilis")}

    def title(j: str, what: str) -> str:
        tag = " (base year)" if year == base else " (forecast)" if year == 2024 and what == "STI" else ""
        return f"{LABEL[j]}, {year}{tag}"
    with BUILD_LOCK:
        return {what: pdf_figures.index_map(res, [(j, year, title(j, what)) for j in js]) for what, js in sets.items()}


def index_assets(run: dict, author: str = "", appendix: bool = True,
                 archive: bool = True, sections: list[str] | None = None, lasso: dict | None = None,
                 pooled=None) -> tuple[bytes, str]:
    """Report Assets (stif/assets.py): report.qmd + the PDF's figures and tables, same configuration hash."""
    sections = reports.index_sections(sections)
    lasso = lasso if "index_lasso" in sections else None
    p, pooled_res = _pooled_for(run, sections, pooled)
    rec = {**records.index_record(run["res"], run["pc"], lasso=lasso["cfg"] if lasso else None, pooled=p),
           "math_appendix": bool(appendix), "report_sections": sections}
    if pooled_res is not None:
        pooled_res["config_hash"] = rec["config_hash"]
    cap = {"pdf": False}
    with BUILD_LOCK:
        reports.index_report(run["res"], run["pc"], run["bt"], rec, author=author, appendix=appendix, capture=cap,
                             sections=sections, lasso_res=lasso, pooled_res=pooled_res)
        zbytes, name = assets.build(cap, rec, rec["report_type"])
    if archive:
        reports.archive_extra(zbytes, rec, "assets")
    return zbytes, name


# ---------------------------------------------------------------------------------------------------------------------
# Index LASSO (D-85) and pooled OLS (D-53): on demand after an index run
# ---------------------------------------------------------------------------------------------------------------------
def run_index_lasso(run: dict, lcfg, previous: dict | None = None) -> dict:
    """Index LASSO on a finished index run. With `previous`, a Section 1 result, only Section 2 is computed."""
    watchdog.beat("Index LASSO")
    return il.add_section2(run["res"], previous) if previous is not None else il.compute(run["res"], lcfg)


def run_pooled_ols(run: dict, pooled) -> dict:
    """The pooled county-year OLS by region of a finished index run over a window (D-53), with the configuration hash
    its tables cite: the index record plus the pooled block, the hash the reproduction code carries."""
    p = pooled.normalised()
    out = po.compute(run["res"], p)
    out["config_hash"] = records.index_record(run["res"], run["pc"], pooled=p,
                                              report_type="sti_index_pooled_ols")["config_hash"]
    return out


def default_index_config(state: str, **overrides) -> si.IndexConfig:
    """Preset regions where they exist (California: Mono County in R4, D-71), otherwise four k-means clusters ordered
    north to south. The other settings are the app's defaults (base year 2019); the preset's base years are
    config.PRESET_BASE, which the "Preset regions" button also sets.

    # R: cfg <- index_config(state, assignment = starting_assignment(state), ...)
    """
    from .tabs.index_tab import starting_assignment          # pure function; no Shiny session needed
    a, nm = starting_assignment(state)
    kw = dict(state=state, assignment=tuple(sorted(a.items())),
              region_names=tuple((r, nm.get(r, "")) for r in ("R1", "R2", "R3", "R4")))
    kw.update(overrides)
    return si.IndexConfig(**kw)


def suggested_index_config(state: str, src: RegionSource, **overrides) -> si.IndexConfig:
    """The configuration with the regions `src` suggests (D-86), unnamed, and the source recorded, with the minimum
    actually used when the default was lowered.
    # R: cfg <- index_config(state, assignment = suggest_regions(state, metric, years, k, m))"""
    s = region_suggest.suggest(state, src)
    return si.IndexConfig(**{**dict(state=state, assignment=tuple(sorted(s["assignment"].items())), region_source=s["src"],
                                    region_names=tuple((r, "") for r in ("R1", "R2", "R3", "R4"))), **overrides})


# ---------------------------------------------------------------------------------------------------------------------
# Reproduction code (stif/codegen.py): the same record, so the bundle carries the PDF's configuration hash
# ---------------------------------------------------------------------------------------------------------------------
def index_code(run: dict, langs: list[str], archive: bool = True, lasso=None, pooled=None,
               report_type: str | None = None) -> tuple[bytes, str]:
    """Reproduction code for the index report. With `lasso` (index_lasso.LassoConfig) the scripts also rebuild Index
    LASSO (D-85); with `pooled` (pooled_ols.PooledConfig) the pooled county-year OLS by region (D-53). `report_type`
    "sti_index" gives the STI Index report's own record, so code for a report with those sections carries the PDF's
    hash (D-54); by default pooled OLS alone is the pooled tables' own record."""
    c = lasso.normalised() if lasso is not None else None
    p = pooled.normalised() if pooled is not None else None
    kind = report_type or ("sti_index_pooled_ols" if p is not None else "sti_index")
    rec = records.index_record(run["res"], run["pc"], lasso=c, report_type=kind, pooled=p)
    zbytes, name = codegen.index_bundle(run, rec, langs, lasso=c, pooled=p)
    if archive:
        reports.archive_code(zbytes, rec)
    return zbytes, name


def ml_code(ctx: dict, sections: list[str], index_cfg=None, langs=("python", "r"),
            archive: bool = True) -> tuple[bytes, str]:
    rec = records.ml_record(ctx, sections, index_cfg)
    zbytes, name = codegen.forecast_bundle(ctx, rec, list(langs))
    if archive:
        reports.archive_code(zbytes, rec)
    return zbytes, name



def index_config_from_record(rec: dict, **overrides) -> si.IndexConfig:
    """Rebuild an index configuration from a report's JSON record (reports/*.json), e.g. to rerun or restyle it."""
    ra = rec["regional_assignments"]
    ms = rec.get("model_specifications", {})
    w = rec.get("weighting", {})
    kw = dict(state=rec["state"],
              assignment=tuple(sorted((c["fips"], r) for r, v in ra.items() for c in v["counties"])),
              region_names=tuple((r, ra.get(r, {}).get("name", "")) for r in ("R1", "R2", "R3", "R4")),
              base_year=int(rec["index_base_year"]), weighted=bool(w.get("enabled", False)),
              pop_source=w.get("source", "atlas_total"), pop_year=w.get("pop_year"),
              mode=rec.get("suppression_mode", "exclude"),
              # a record without the key would predate D-55, when WCB was the default
              inference=ms.get("inference_setting", "WCB"), wcb_draws=int(ms.get("wcb_draws", si.WCB_DRAWS)),
              forecast_2024=ms.get("sti_2024_forecast", "") != "not used",
              # records written before D-45 have no method key: they used the pooled OLS
              sti_forecast=ms.get("sti_2024_forecast_method", "ols"),
              region_source=RegionSource.from_record(rec.get("region_selection")))
    kw.update(overrides)
    return si.IndexConfig(**kw)
