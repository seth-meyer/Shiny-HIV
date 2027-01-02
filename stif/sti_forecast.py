"""2024 STI values from the county forecaster, fitted region by region (DECISIONS D-45).

Seth (2026-11-23): "when the STI Index is run, FIRST the machine learning forecasts (ridge, lasso, elastic net) are run
for the relative regions as selected, and the forecast selection from that report is used in STI Index. Report the CI
bands in STI Index from the forecast model that won. Report the models that won for each region R1, ..., R4."

For each assigned region R and each STI j (chlamydia, gonorrhea, P&S syphilis):
  * training pool: R's counties with a published rate of j (forecast.pool_counties with pool "basket");
  * specification (`spec_for`): log(1 + rate) on its own lags t-1..t-5 and the other two STIs at t-1; no interactions,
    no neighbour lags, published values only. HIV is deliberately not a covariate: a 2024 STI value built from 2023
    HIV would carry HIV information into the HIV-on-STI regressions and manufacture part of the 2024 association;
  * Ridge, LASSO and elastic net, each back-tested by rolling origin (forecast.rolling_forecast, cached per pool), and
    scored on the region's published county-years through 2023;
  * choice: the Forecasts tab's rule (forecast.choose_model; D-24): lowest back-test RMSE on the log scale, and within
    2% of it the model with fewer non-zero coefficients in the fit that makes the 2024 forecast;
  * 2024 value: the winner's forecast for every county of R with a published 2023 rate (the county-years the OLS
    forecast fills too), with the winner's 95% interval (out-of-fold residual quantiles within county-size quartiles)
    as rate_lwr / rate_upr.
A region with fewer than two counties with data, or with no back-test year, keeps the pooled OLS forecast for that STI
(`fallback` says why). The regional 2024 band (`bands`) averages the county bounds with the index's own weights, the
same comonotone rule as the Forecasts tab's basket total: conservative, because it puts every county at its bound at
once. As before (D-25), the regressions' standard errors do not include forecast error.

# R: for each region and STI: purrr::map(c("ridge", "lasso", "enet"), ~ rolling_forecast(pool, spec, .x)) |>
#    pick the lowest back-test RMSE; predict(fit, newx = x_2024) with the size-binned residual quantiles.
"""
from __future__ import annotations

import functools

import numpy as np
import pandas as pd

from . import forecast as fc
from . import watchdog
from .config import INTERVAL, LABEL, MODELS, NAIVE, STI_FORECAST_METHODS, STIS
from .tables import NumTable

OLS_LABEL = "Pooled OLS"
RATE_COLUMNS = ["fips", "county", "disease", "year", "rate", "cases", "obs_status", "is_bound", "population",
                "rate_lwr", "rate_upr", "is_estimate"]


def spec_for(sti: str) -> fc.Spec:
    """The forecaster's specification for one STI's 2024 value: own lags and the other two STIs (no HIV)."""
    return fc.Spec(target=sti, covariates=tuple(s for s in STIS if s != sti), mode="exclude")


def region_key(cfg) -> tuple[tuple[str, tuple[str, ...]], ...]:
    """(region, counties) pairs: what the forecasts depend on (not the base year, weighting or inference)."""
    return tuple((r, tuple(v)) for r, v in cfg.regions.items())


def uses_ml(cfg) -> bool:
    return bool(cfg.forecast_2024) and getattr(cfg, "sti_forecast", "ols") == "ml"


@functools.lru_cache(maxsize=16)
def ml_forecasts(state: str, regions: tuple[tuple[str, tuple[str, ...]], ...]) -> dict:
    """Run the forecaster for every region x STI and keep the winner's 2024 values (cached per state and regions).

    Returns {"forecasts": rows shaped like sti_index.state_rates (2024, is_estimate, with rate_lwr / rate_upr),
    "winners": one row per region x STI (model, fallback, pool, back-test span, RMSE of each model and the naive
    forecast, the winner's interval coverage), "scores": the same back-test numbers in long form, "counties": fips x
    STI -> region and model}.
    """
    from .sti_index import forecast_sti_2024, state_rates
    base = state_rates(state, "exclude", False)
    ols = forecast_sti_2024(base)
    rows, winners, scores, per_county = [], [], [], []
    for r, fips in regions:
        for j in STIS:
            watchdog.beat(f"2024 STI forecasts: {r}, {LABEL[j]}")
            sp = spec_for(j)
            last = base[(base["disease"] == j) & (base["year"] == 2023) & base["fips"].isin(fips)]
            pool = fc.pool_counties(state, "basket", tuple(fips), sp)
            info = {"region": r, "disease": j, "pool": len(pool), "model": "", "fallback": "",
                    "backtest_first": np.nan, "backtest_last": np.nan, "county_years": 0, "coverage": np.nan,
                    "counties_forecast": int(last["rate"].notna().sum())}
            for m in (*MODELS, NAIVE):
                info[f"rmse {m}"] = np.nan
            bt = None
            if len(pool) < 2:
                info["fallback"] = f"fewer than two counties with {LABEL[j]} data"
            else:
                try:
                    bt = fc.combine_forecasts([fc.rolling_forecast(tuple(pool), sp, m) for m in MODELS])
                except fc.ForecastError as exc:
                    info["fallback"] = str(exc)
                if bt is not None and bt["first_forecast"] is None:
                    info["fallback"], bt = "too few years to back-test", None
            pick = ""
            if bt is not None:
                preds = bt["preds"]
                err = fc.backtest_errors(preds[preds["year"] <= 2023], fc.actuals(pool, j, "exclude"))
                fits_next = bt["fits"][bt["fits"]["year"] == 2024]
                pick, _, basis = fc.choose_model(err, err, fits_next, MODELS)
                if pick and not (preds["year"] == 2024).any():
                    pick = ""
                if not pick:
                    info["fallback"] = "no back-test year"
                else:
                    cov = err.groupby("model")["covered"].mean()
                    info.update(model=pick, backtest_first=int(err["year"].min()), backtest_last=int(err["year"].max()),
                                county_years=int(len(err[err["model"] == pick])), coverage=float(cov.get(pick, np.nan)))
                    for m in (*MODELS, NAIVE):
                        info[f"rmse {m}"] = float(basis.get(m, np.nan))
                        if m in basis.index:
                            scores.append({"region": r, "disease": j, "model": m, "rmse": float(basis[m]),
                                           "coverage": float(cov.get(m, np.nan)),
                                           "county_years": int((err["model"] == m).sum()), "chosen": m == pick})
            if not pick:
                o = ols[(ols["disease"] == j) & ols["fips"].isin(fips)]
                rows.append(o[RATE_COLUMNS])
                info["model"] = OLS_LABEL
                per_county += [{"fips": f, "disease": j, "region": r, "model": OLS_LABEL} for f in o["fips"]]
            else:
                p = preds[(preds["model"] == pick) & (preds["year"] == 2024)].set_index("fips")
                ok = last["rate"].notna().to_numpy()
                f = last["fips"].to_numpy()
                get = lambda c: np.where(ok, p[c].reindex(f).to_numpy(float), np.nan)   # noqa: E731
                rows.append(pd.DataFrame({
                    "fips": f, "county": last["county"].to_numpy(), "disease": j, "year": 2024, "rate": get("pred"),
                    "cases": np.nan, "obs_status": "estimate", "is_bound": False, "population": np.nan,
                    "rate_lwr": get("lo"), "rate_upr": get("hi"), "is_estimate": True}))
                per_county += [{"fips": x, "disease": j, "region": r, "model": pick} for x in f]
            winners.append(info)
    out = pd.concat([x for x in rows if len(x)], ignore_index=True) if any(len(x) for x in rows) else \
        pd.DataFrame(columns=RATE_COLUMNS)
    out["is_estimate"] = out["is_estimate"].astype(bool)
    out["is_bound"] = out["is_bound"].astype(bool)
    return {"forecasts": out[RATE_COLUMNS], "winners": pd.DataFrame(winners),
            "scores": pd.DataFrame(scores, columns=["region", "disease", "model", "rmse", "coverage", "county_years",
                                                    "chosen"]),
            "counties": pd.DataFrame(per_county, columns=["fips", "disease", "region", "model"]),
            "specs": {j: spec_for(j).as_record() for j in STIS}}


def info(cfg) -> dict | None:
    """What a run's results and report carry about the 2024 STI values: the method and, for "ml", the winners."""
    if not cfg.forecast_2024:
        return None
    if not uses_ml(cfg):
        return {"method": "ols", "label": STI_FORECAST_METHODS["ols"]}
    ml = ml_forecasts(cfg.state, region_key(cfg))
    return {"method": "ml", "label": STI_FORECAST_METHODS["ml"], "winners": ml["winners"], "scores": ml["scores"],
            "counties": ml["counties"], "specs": ml["specs"]}


# =====================================================================================================================
# Bands and tables
# =====================================================================================================================
def _wmean(v: pd.Series, w: pd.Series | None) -> float:
    ok = v.notna() if w is None else v.notna() & w.notna()
    if not ok.any():
        return np.nan
    return float(v[ok].mean()) if w is None else float(np.average(v[ok], weights=w[ok]))


def bands(res: dict) -> pd.DataFrame:
    """The 2024 regional STI index with the band from the forecast model's 95% county intervals.

    For counties i with a 2024 forecast in region R: w_i = y_i / ybar_R,b, and the band is [mean_i(lwr_i) / ybar_R,b,
    mean_i(upr_i) / ybar_R,b], with the run's population weights when it is weighted; the same for the statewide base.
    # R: dplyr::summarise(w = weighted.mean(rate / base, pw), lo = weighted.mean(rate_lwr / base, pw), ...)"""
    cols = ["region", "disease", "year", "w_bar", "lo", "hi", "w_state_bar", "lo_state", "hi_state", "n", "model"]
    # No 2024 forecasts: empty, but with float columns; np.isfinite refuses the object dtype pandas gives by default.
    none = pd.DataFrame(columns=cols).astype({c: float for c in cols if c not in ("region", "disease", "model")})
    ci = res["county_index"]
    if "is_estimate" not in ci:
        return none
    d = ci[ci["is_estimate"].astype(bool) & ci["disease"].isin(STIS) & ci["w"].notna()]
    if d.empty:
        return none
    cfg = res["cfg"]
    sf = res.get("sti_forecast") or {}
    win = sf.get("winners")
    model = ({(a, b): m for a, b, m in zip(win["region"], win["disease"], win["model"])}
             if win is not None and len(win) else {})
    rows = []
    for (r, j), g in d.groupby(["region", "disease"]):
        pw = g["pw"] if cfg.weighted else None
        b, bs = float(g["base"].iat[0]), float(g["base_state"].iat[0])
        rows.append({"region": r, "disease": j, "year": 2024, "w_bar": _wmean(g["w"], pw),
                     "lo": _wmean(g["rate_lwr"] / b, pw), "hi": _wmean(g["rate_upr"] / b, pw),
                     "w_state_bar": _wmean(g["w_state"], pw), "lo_state": _wmean(g["rate_lwr"] / bs, pw),
                     "hi_state": _wmean(g["rate_upr"] / bs, pw), "n": len(g),
                     "model": model.get((r, j), OLS_LABEL if sf.get("method") == "ols" else "")})
    return pd.DataFrame(rows, columns=cols)


def winners_grid(res: dict) -> pd.DataFrame:
    """Region x STI grid of the chosen models (the STI Index screen's 'models that won' panel)."""
    sf = res.get("sti_forecast") or {}
    cfg = res["cfg"]
    rows = []
    for r in cfg.regions:
        row = {"Region": f"{cfg.region_label(r)} ({len(cfg.regions[r])})"}
        for j in STIS:
            if sf.get("method") == "ml":
                w = sf["winners"]
                q = w[(w["region"] == r) & (w["disease"] == j)]
                row[LABEL[j]] = (q["model"].iat[0] + (" (fallback)" if q["fallback"].iat[0] else "")) if len(q) else "—"
            else:
                row[LABEL[j]] = OLS_LABEL
        rows.append(row)
    return pd.DataFrame(rows)


def table_num(res: dict) -> NumTable | None:
    """Per region x STI: the model chosen, each model's back-test RMSE (log scale), the winner's interval coverage and
    the 2024 regional index with its band (numbers + display rule, for the app, the PDF and Report Assets)."""
    sf = res.get("sti_forecast") or {}
    if sf.get("method") != "ml":
        return None
    cfg, w, bd = res["cfg"], sf["winners"], bands(res)
    rows = []
    for r in cfg.regions:
        for j in STIS:
            q = w[(w["region"] == r) & (w["disease"] == j)]
            if q.empty:
                continue
            q = q.iloc[0]
            b = bd[(bd["region"] == r) & (bd["disease"] == j)]
            row = {"Region": cfg.region_label(r), "STI": LABEL[j], "Model": q["model"],
                   "Back-test": (f"{int(q['backtest_first'])}-{int(q['backtest_last'])}"
                                 if pd.notna(q["backtest_first"]) else q["fallback"]),
                   "County-years": int(q["county_years"]), "Coverage": q["coverage"],
                   "index": float(b["w_bar"].iat[0]) if len(b) else np.nan,
                   "lo": float(b["lo"].iat[0]) if len(b) else np.nan,
                   "hi": float(b["hi"].iat[0]) if len(b) else np.nan}
            for m in (*MODELS, NAIVE):
                row[m] = q[f"rmse {m}"]
            rows.append(row)
    if not rows:
        return None
    cols = [("Region", "text", "Region"), ("STI", "text", "STI"), ("Model chosen", "text", "Model")]
    cols += [(f"RMSE {m}", "fixed", m, 3) for m in MODELS]
    cols += [("RMSE naive", "fixed", NAIVE, 3), (f"{INTERVAL:.0%} coverage", "fixed", "Coverage", 2),
             ("Back-test", "text", "Back-test"), ("County-years", "cell", "County-years"),
             ("2024 index [95% band]", "ci", "index", "lo", "hi", 2, "—")]
    return NumTable(pd.DataFrame(rows), cols)
