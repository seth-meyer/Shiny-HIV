"""Pooled OLS by region (D-53): each region's county HIV index on one STI index, county-years pooled over a window.

    w^HIV_{i,t} = α_R + β_{R,j} w^j_{i,t} + ε_{i,t},     i in region R,  t = a, ..., b,  j in {G, C, S}

one regression per region R, HIV measure and STI j, on exactly the county-years the main regression uses
(sti_index.get_panel: both indexes observed, imputed under multiple imputation, the main sample's years), kept to the
window [a, b] of the county-scatter slider. α_R is the region's intercept, its fixed effect: each region has its own
regression, so the two are the same thing (as in Index OLS, D-50). There are no year effects, so β_{R,j} uses the
variation across counties and over time together; the main regression and the line in the county scatter (year
fixed effects) use the variation across counties within a year only. Over the main sample's years β_{R,j} is the
"No FE" slope of the robustness table (tested).

Weighted runs: WLS with the run's fixed base-year county populations (the main regression's weights). Inference: CR2
clustered by county with Satterthwaite df for both coefficients (inference.cr2_design), the app's cluster-robust
standard; with fewer than three counties there is none (D-31). Under multiple imputation (D-44) every model is fitted
to each completed panel's county HIV index (res["mi"]["county_hiv"]) and pooled by Rubin's rules with Barnard-Rubin df
(ν_com = the Satterthwaite df, the same in every imputation because the design does not change); R² is averaged.

# R: fit <- lm(hiv ~ sti, data = subset(panel, region == "R1" & year %in% a:b), weights = w)
#    clubSandwich::coef_test(fit, vcov = "CR2", cluster = panel$fips, test = "Satterthwaite")
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

from . import imputation as imp
from . import inference as inf
from .config import HIV_MEASURES, LABEL, SUPPRESSION_MODES
from .ols_tools import STARS_NOTE, STI_ORDER
from .region_suggest import exploratory_note, hiv_note
from .sti_index import get_panel
from .tables import NumTable

TERMS = ("const", "slope")
STI_SHORT_LABEL = {"gonorrhea": "Gonorrhea", "chlamydia": "Chlamydia", "syphilis": "P&S syphilis"}
STI_TEXT = {"gonorrhea": "gonorrhea", "chlamydia": "chlamydia", "syphilis": "P&S syphilis"}


@dataclass(frozen=True)
class PooledConfig:
    """The window of county-years the pooled regressions use (the county-scatter slider)."""
    years: tuple[int, int]

    def normalised(self) -> "PooledConfig":
        a, b = sorted(int(y) for y in self.years)
        return PooledConfig(years=(a, b))

    def as_record(self) -> dict:
        return {"years": list(self.normalised().years)}

    @classmethod
    def from_record(cls, d: dict) -> "PooledConfig":
        return cls(years=tuple(d["years"])).normalised()


def main_years(res: dict) -> tuple[int, int]:
    """The main sample's years present in the run (the slider's bounds)."""
    yrs = res["wide"]["year"]
    return int(max(2008, yrs.min())), int(min(int(str(res["main_sample"])[-4:]), yrs.max()))


def wides(res: dict) -> list[pd.DataFrame]:
    """One county-year table of indexes per completed panel: the run's own table, or under multiple imputation the run's
    table with the HIV columns of each imputation (the STI indexes are not imputed). Rows and their order are the run's.
    # R: for (m in ms) wide_m[hiv] <- county_hiv[county_hiv$m == m, ][match(key(wide), key(county_hiv_m)), "w"]"""
    base = res["wide"]
    mi = res.get("mi") or {}
    ch = mi.get("county_hiv")
    if not mi.get("M") or ch is None or not len(ch):
        return [base]
    keep = base.drop(columns=[h for h in HIV_MEASURES if h in base])
    out = []
    for _, g in ch.groupby("m", sort=True):
        piv = g.pivot_table(index=["fips", "year"], columns="disease", values="w").reset_index()
        out.append(keep.merge(piv, on=["fips", "year"], how="left"))
    return out


def panel(res: dict, wide: pd.DataFrame, hiv: str, sti: str, region: str, years: tuple[int, int]) -> pd.DataFrame:
    """The main regression's county-years for one design (sti_index.get_panel), kept to the window.
    # R: d <- get_panel(wide, region, hiv, sti, last, P); d[d$year >= a & d$year <= b, ]"""
    cfg = res["cfg"]
    last = int(str(res["main_sample"])[-4:])
    d = get_panel(wide, region, hiv, sti, last, res["weights"] if cfg.weighted else None)
    return d[(d["year"] >= years[0]) & (d["year"] <= years[1])].reset_index(drop=True)


def fit_one(d: pd.DataFrame) -> dict | str:
    """y = α + β x by (W)LS on one panel, CR2 by county; the reason when there is no estimate.
    # R: lm(y ~ x, weights = w); clubSandwich::coef_test(fit, vcov = "CR2", cluster = d$geography)"""
    if len(d) < 3:
        return f"{len(d)} county-years in the window (fewer than three)"
    x, y, w = d["x"].to_numpy(float), d["y"].to_numpy(float), d["w"].to_numpy(float)
    if np.ptp(x) == 0:
        return "the STI index does not vary in the window"
    X = np.column_stack([np.ones(len(d)), x])
    f = inf.cr2_design(X, y, w, d["geography"].to_numpy())
    sst = float(np.sum(w * (y - np.average(y, weights=w)) ** 2))
    n = len(d)
    r2 = 1 - f["ssr"] / sst if sst > 0 else np.nan
    return {**f, "n": n, "counties": int(d["geography"].nunique()), "r2": r2,
            "adj_r2": 1 - (1 - r2) * (n - 1) / (n - 2) if n > 2 else np.nan,
            "first_year": int(d["year"].min()), "last_year": int(d["year"].max())}


def fit_design(res: dict, tables: list[pd.DataFrame], hiv: str, sti: str, region: str,
               years: tuple[int, int]) -> dict:
    key = {"hiv": hiv, "sti": sti, "region": region}
    fits = []
    for wide in tables:
        f = fit_one(panel(res, wide, hiv, sti, region, years))
        if isinstance(f, str):
            miss = res.get("missing")                   # the run's own reason when the design has no data at all
            q = miss[(miss["hiv"] == hiv) & (miss["sti"] == sti) & (miss["region"] == region)] \
                if miss is not None and len(miss) else []
            return {**key, "ok": False, "reason": q["reason"].iat[0] if len(q) and f.startswith("0 ") else f}
        fits.append(f)
    if len({(f["n"], f["counties"]) for f in fits}) > 1:
        return {**key, "ok": False, "reason": "the sample differs across imputations"}
    M, f0 = len(fits), fits[0]
    Q = np.stack([f["beta"] for f in fits])
    U = np.stack([f["se"] ** 2 for f in fits])
    coefs = []
    for k, t in enumerate(TERMS):
        if M == 1:
            row = {"est": float(Q[0, k]), "se": float(f0["se"][k]), "df": float(f0["df"][k]), "p": float(f0["p"][k]),
                   "ci_l": float(f0["ci_l"][k]), "ci_u": float(f0["ci_u"][k]), "lambda": np.nan}
        else:
            r = imp.rubin(Q[:, k], U[:, k], float(f0["df"][k]))
            row = {"est": r["est"], "se": r["se"], "df": r["df"], "p": r["p"], "ci_l": r["ci_l"], "ci_u": r["ci_u"],
                   "lambda": r["lambda"]}
        coefs.append({**key, "term": t, **row, "se_ols": float(np.mean([f["se_ols"][k] for f in fits])),
                      "df_ols": float(f0["df_ols"])})
    lam = [c["lambda"] for c in coefs if np.isfinite(c["lambda"])]
    return {**key, "ok": True, "coefs": coefs,
            "fit": {**key, "n": int(f0["n"]), "counties": int(f0["counties"]), "first_year": f0["first_year"],
                    "last_year": f0["last_year"], "r2": float(np.mean([f["r2"] for f in fits])),
                    "adj_r2": float(np.mean([f["adj_r2"] for f in fits])),
                    "cluster_robust": bool(np.isfinite(f0["se"]).all()),
                    "max_lambda": float(max(lam)) if lam else np.nan, "imputations": M if M > 1 else 0}}


def compute(res: dict, pcfg: PooledConfig) -> dict:
    """Every region x HIV measure x STI design of a finished index run (`res` = sti_index.compute(cfg)) over the
    window. Fast (two coefficients, a few hundred county-years), so the scatter computes it on demand.

    Returns fits (one row per design with an estimate), coefs (two rows per design: const = α_R, slope = β_{R,j};
    CR2 se, df, p and interval, the classical se_ols for reference, λ under imputation), missing (with reasons) and
    points (the county-years behind each estimate, for the scatter, D-54)."""
    p = pcfg.normalised()
    cfg = res["cfg"]
    regions = list(cfg.regions)
    tables = wides(res)
    fits, coefs, missing, points = [], [], [], []
    keys = res.get("imputed_keys") or frozenset()
    for hiv in HIV_MEASURES:
        for sti in STI_ORDER:
            for r in regions:
                out = fit_design(res, tables, hiv, sti, r, p.years)
                if not out["ok"]:
                    missing.append({"hiv": hiv, "sti": sti, "region": r, "reason": out["reason"]})
                    continue
                fits.append(out["fit"])
                coefs += out["coefs"]
                d = panel(res, res["wide"], hiv, sti, r, p.years)     # imputation-averaged HIV index under MI
                points.append(pd.DataFrame({"hiv": hiv, "sti": sti, "region": r, "fips": d["geography"],
                                            "county": d["county"], "year": d["year"].astype(int), "x": d["x"],
                                            "y": d["y"], "w": d["w"],
                                            "imputed": [(f, hiv, int(t)) in keys
                                                        for f, t in zip(d["geography"], d["year"])]}))
    lo, hi = main_years(res)
    fc = cfg.forecast_2024 and p.years[0] <= 2024 <= p.years[1]
    return {"cfg": p, "index_cfg": cfg, "regions": regions, "imputations": len(tables) if len(tables) > 1 else 0,
            "fits": pd.DataFrame(fits), "coefs": pd.DataFrame(coefs),
            "missing": pd.DataFrame(missing, columns=["hiv", "sti", "region", "reason"]),
            "points": pd.concat(points, ignore_index=True) if points else pd.DataFrame(
                columns=["hiv", "sti", "region", "fips", "county", "year", "x", "y", "w", "imputed"]),
            "full_window": (lo, hi), "estimated_years": [2024] if fc else [], "config_hash": ""}


# =====================================================================================================================
# Figure data (D-54): the county-years of each estimate and its fitted line
# =====================================================================================================================
def figure_regions(pres: dict, hiv: str) -> list[str]:
    """Regions with at least one estimate for this HIV measure (the scatter's columns)."""
    F = pres["fits"]
    have = set(F.loc[F["hiv"] == hiv, "region"]) if len(F) else set()
    return [r for r in pres["regions"] if r in have]


def line(pres: dict, hiv: str, sti: str, region: str) -> dict | None:
    """α̂, β̂ (with its CR2 se and p) and n of one design, or None. Under imputation α̂ and β̂ are the Rubin means,
    which equal OLS on the imputation-averaged HIV index the scatter plots (OLS is linear in y; same rows and x)."""
    a = _coef(pres, hiv, sti, region, "const", ("est",))[0]
    b, se, p = _coef(pres, hiv, sti, region, "slope")
    if not np.isfinite(b):
        return None
    F = pres["fits"]
    q = F[(F["hiv"] == hiv) & (F["sti"] == sti) & (F["region"] == region)]
    return {"alpha": a, "beta": b, "se": se, "p": p, "n": int(q["n"].iat[0]) if len(q) else 0}


def figure_caption(pres: dict, hiv: str) -> str:
    cfg = pres["index_cfg"]
    a, b = pres["cfg"].years
    return (f"{LABEL[hiv]} index against each STI index, county-years {a}-{b}, one panel per region and STI. The line "
            "is the pooled fit α + βx (the region's intercept, no year effects); β (CR2 se) and n in each panel. "
            "Axes are the indexes themselves (region base = 1), not differences from the year means, so the points "
            "and line differ from the county scatter of the main regression. Hollow points: 2024 (STI value "
            "forecast)." + (" Point size: the county's population weight." if cfg.weighted else "")
            + (" Dark-ringed points: suppressed county-years at their mean imputed value." if pres.get("imputations")
               else "") + "".join(f" {x}" for x in (exploratory_note(cfg), hiv_note(cfg, pooled=True)) if x))


# =====================================================================================================================
# Tables: a summary per HIV measure (the slopes, laid out like the Index OLS table) and one full table per STI
# =====================================================================================================================
def tables_in(pres: dict) -> list[tuple[str, str, str]]:
    """(kind, hiv, sti) of every table, in display order: the summary, then one table per STI, per HIV measure."""
    out = []
    for h in HIV_MEASURES:
        out.append(("summary", h, ""))
        out += [("sti", h, s) for s in STI_ORDER]
    return out


def _coef(pres: dict, hiv: str, sti: str, region: str, term: str, col: tuple = ("est", "se", "p")) -> tuple:
    C = pres["coefs"]
    if not len(C):
        return (np.nan,) * len(col)
    q = C[(C["hiv"] == hiv) & (C["sti"] == sti) & (C["region"] == region) & (C["term"] == term)]
    return tuple(float(q[c].iat[0]) for c in col) if len(q) else (np.nan,) * len(col)


def table_num(pres: dict, kind: str, hiv: str, sti: str = "") -> NumTable | None:
    """summary: one row per region, the slope on each STI as 'est*** (se)' (G, C, S: the Index OLS column order).
    sti: one row per region: intercept α_R, slope β, the slope's df (Satterthwaite; Barnard-Rubin under imputation),
    N county-years, counties, R², adjusted R² (and max λ)."""
    cfg, regions = pres["index_cfg"], pres["regions"]
    F = pres["fits"]
    rows = []
    for r in regions:
        row = {"region": cfg.region_label(r)}
        if kind == "summary":
            for s in STI_ORDER:
                row[f"est_{s}"], row[f"se_{s}"], row[f"p_{s}"] = _coef(pres, hiv, s, r, "slope")
        else:
            for t in TERMS:
                row[f"est_{t}"], row[f"se_{t}"], row[f"p_{t}"] = _coef(pres, hiv, sti, r, t)
            row["df_slope"] = _coef(pres, hiv, sti, r, "slope", ("df",))[0]
            fr = F[(F["hiv"] == hiv) & (F["sti"] == sti) & (F["region"] == r)] if len(F) else F
            for c in ("n", "counties", "r2", "adj_r2", "max_lambda"):
                row[c] = float(fr[c].iat[0]) if len(fr) else np.nan
        rows.append(row)
    data = pd.DataFrame(rows)
    est_cols = [c for c in data.columns if c.startswith("est_")]
    if not len(data) or data[est_cols].isna().all().all():
        return None
    cols = [("Region", "text", "region")]
    if kind == "summary":
        cols += [(f"{STI_SHORT_LABEL[s]} β", "coefse", f"est_{s}", f"se_{s}", f"p_{s}", 3) for s in STI_ORDER]
    else:
        cols += [("Intercept α (region FE)", "coefse", "est_const", "se_const", "p_const", 3),
                 (f"{STI_SHORT_LABEL[sti]} β", "coefse", "est_slope", "se_slope", "p_slope", 3),
                 ("df (β)", "fixed", "df_slope", 1), ("N", "fixed", "n", 0), ("Counties", "fixed", "counties", 0),
                 ("R²", "fixed", "r2", 3),
                 ("Adj. R²", "fixed", "adj_r2", 3)]
        if pres.get("imputations"):
            cols.append(("Max λ", "fixed", "max_lambda", 2))
    return NumTable(data, cols)


def table_title(pres: dict, kind: str, hiv: str, sti: str = "") -> str:
    a, b = pres["cfg"].years
    if kind == "summary":
        return (f"Pooled OLS by region, {LABEL[hiv]} index on each STI index separately (slopes), county-years "
                f"{a}-{b}")
    return f"Pooled OLS by region, {LABEL[hiv]} index on the {STI_TEXT[sti]} index, county-years {a}-{b}"


def table_notes(pres: dict, kind: str, hiv: str, sti: str = "") -> list[str]:
    p, cfg = pres["cfg"], pres["index_cfg"]
    a, b = p.years
    M = pres.get("imputations") or 0
    # D-86: first, so an exported table carries what its regions were drawn on
    src = [x for x in (hiv_note(cfg, pooled=True), exploratory_note(cfg)) if x]
    out = src + [STARS_NOTE + (f" Coefficients and CR2 standard errors pooled over {M} imputations by Rubin's rules "
                         "(Barnard-Rubin df); λ is the share of a coefficient's variance due to the imputation."
                         if M else " CR2 standard errors clustered by county (Satterthwaite df).")
           + " Stars use those df, which are small when a few counties carry the slope, so a large t can carry "
             "few stars" + (" (the df column)." if kind == "sti" else " (df in the per-STI tables).")]
    out.append(("Each cell is its own regression: " if kind == "summary" else "One regression per region: ")
               + f"the region's county-years {a}-{b} pooled, "
               + ("WLS with the run's fixed base-year population weights" if cfg.weighted else
                  "OLS with counties unweighted")
               + ", on the county indexes (base " + str(cfg.base_year) + ") the main regression uses, with the "
               "region's intercept α (its fixed effect). No year effects: β uses variation across counties and over "
               "time together, unlike the main regression and the line in the county scatter (year fixed effects, "
               "within-year variation only).")
    if kind == "summary":
        out.append("Slopes in the order G, C, S; each comes from a regression on one STI, so it is "
                   "not held at the other two STI indexes.")
    F = pres["fits"]
    Fs = F[F["hiv"] == hiv] if len(F) else F
    if kind == "sti" and len(Fs):
        Fs = Fs[Fs["sti"] == sti]
    if len(Fs) and not Fs["cluster_robust"].all():
        few = sorted(set(Fs.loc[~Fs["cluster_robust"], "region"]))
        out.append(f"Fewer than three counties in {', '.join(few)}: no cluster-robust standard error (D-31); the "
                   "estimate is shown without one.")
    Ms = pres["missing"]
    Ms = Ms[Ms["hiv"] == hiv]
    if kind == "sti":
        Ms = Ms[Ms["sti"] == sti]
    if len(Ms):
        out.append("No estimate: " + "; ".join(
            f"{r}" + (f" on {STI_TEXT[s]}" if kind == "summary" else "") + f" ({why})"
            for r, s, why in zip(Ms["region"], Ms["sti"], Ms["reason"])) + ".")
    if pres["estimated_years"]:
        out.append("2024 STI values are forecasts (the run's 2024 STI forecast); standard errors ignore their "
                   "forecast error.")
    out.append(f"{cfg.state}, base year {cfg.base_year}, suppression mode: "
               + SUPPRESSION_MODES.get(cfg.mode, cfg.mode).lower()
               + (f"; configuration {pres['config_hash']}" if pres.get("config_hash") else "") + ".")
    return out
