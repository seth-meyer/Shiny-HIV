"""Index OLS: regressions of a region's HIV index on regional STI indexes, one observation per year (D-50).

Every model here is fitted by OLS to the regional index series of the run, w̄_{jRt} (sti_index.region_index: the
mean of the county indexes w_{ijtR} over the region's counties published that year, population-weighted when the run
is weighted), over the years of a window [a, b]. Three families:

  own      HIV_{R,t} = β0,R + βG G_{R,t} + βC C_{R,t} + βS S_{R,t} + ε_{R,t}
           the primary regression, one per region and HIV measure. β0,R is the region's intercept, its fixed
           effect: each region has its own regression, so the two are the same thing.
           Option (D-52, off by default): the HIV diagnoses model also takes the region's HIV prevalence index a year
           earlier, + δ PREV_{R,t-1}, read from the full series. The prevalence model never does, and prevalence in t
           is never put on diagnoses in t-1: P_t = P_{t-1} + D_t - X_t, so P_t holds every diagnosis through t and
           that association is mechanical. P_{t-1} holds none of D_t.
  cross    HIV_{k,t} = β0 + Σ_R βR STI_{R,t} + ε_{k,t}        (ad hoc; one STI at a time, every assigned region's
           index of it on the right, one regression per dependent region k). Intercept by default; without it R² is
           uncentred and the F-test is of every coefficient.
  dynamic  primary + ρ HIV_{R,t-1} [+ γ (HIV_{R,t-1} - mean)(Z_t - mean)],  Z in {G, C, S}   (supplemental; the
           AR(1) behaviour of the HIV index, alone or with one cross interaction)
           Interaction partners are centred at the estimation sample's means (as D-06 centres interactions), so ρ
           is the persistence at the mean STI index and β_j the STI effect at the mean lagged HIV index;
           fitted values, γ and the F-test do not depend on the centring. The lag is read from the full series, so
           a window that starts after 2008 keeps its first year.

Inference: classical OLS (s²(X'X)⁻¹, t on n - p df; F of the slopes = 0 on (k, n - p) df; Durbin-Watson on the
residuals in year order; the largest centred VIF of the regressors). Under multiple imputation (D-44) each model is
fitted on the regional index of every completed panel: coefficients pooled by Rubin's rules with Barnard-Rubin df
(sti_index's convention: no small-sample factor, ν_com = n - p), the F-test by the D1 statistic of Li, Raghunathan and
Rubin (1991) with its denominator df capped at ν_com, so a model with nothing imputed keeps its classical test
exactly; R², DW and VIF averaged.

These are time-series associations between regional indexes over a handful of years: no causal reading, serial
correlation is likely (see DW), and the regional STI indexes trend together (see VIF).

# R: lm(hiv ~ gonorrhea + chlamydia + syphilis, data = subset(region_series, region == "R1" & year %in% a:b));
#    summary(fit)$fstatistic; lmtest::dwtest(fit)$statistic; mice::pool() / mice::D1() under imputation.
"""
from __future__ import annotations

import io
import re
from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy import stats

from . import imputation as imp
from .config import HIV_MEASURES, LABEL, REGIONS
from .tables import NumTable

STI_ORDER = ("gonorrhea", "chlamydia", "syphilis")          # the request's order: G, C, S
STI_SHORT = {"gonorrhea": "G", "chlamydia": "C", "syphilis": "S"}
FAMILIES = ("own", "cross", "dynamic")
FAMILY_LABEL = {"own": "Own-region indexes (primary)", "cross": "Cross-region indexes (ad hoc)",
                "dynamic": "Supplemental: AR(1) and interactions"}
DYNAMIC_OPTIONS = {"ar1": "AR(1): + ρ·HIV(t−1)",
                   "gonorrhea": "AR(1) + HIV(t−1) × gonorrhea",
                   "chlamydia": "AR(1) + HIV(t−1) × chlamydia",
                   "syphilis": "AR(1) + HIV(t−1) × syphilis"}
DEFAULT_YEARS = (2008, 2024)                                # every HIV year; 2024 STI values are forecasts
TERM_LABEL = {"const": "Intercept β₀", "gonorrhea": "Gonorrhea", "chlamydia": "Chlamydia",
              "syphilis": "P&S syphilis", "prev_lag": "HIV prev.(t−1) δ", "hiv_lag": "HIV(t−1) ρ",
              "x_gonorrhea": "HIV(t−1)×G", "x_chlamydia": "HIV(t−1)×C", "x_syphilis": "HIV(t−1)×S"}
# The note uses the asterisk operator (U+2217): the report Builder reads paired ASCII asterisks as bold. Table cells keep
# ASCII stars (a star after a digit is never markup), which the CSV, the R helpers and the exports share.
STARS_NOTE = "∗ p < 0.10, ∗∗ p < 0.05, ∗∗∗ p < 0.01; standard errors in parentheses."


@dataclass(frozen=True)
class OLSConfig:
    """What the Index OLS tab computes: the year window, the ad hoc (cross-region) STIs, whether those keep an
    intercept, and the supplemental (dynamic) options. The primary own-index models are always fitted;
    `diag_prev_lag` adds the region's HIV prevalence index in t-1 to the primary HIV diagnoses model (D-52)."""
    years: tuple[int, int] = DEFAULT_YEARS
    cross: tuple[str, ...] = ()                 # subset of STI_ORDER
    cross_intercept: bool = True
    dynamic: tuple[str, ...] = ()               # subset of DYNAMIC_OPTIONS
    diag_prev_lag: bool = False                 # primary HIV diagnoses model: + δ HIV prevalence(R, t-1)

    def normalised(self) -> "OLSConfig":
        a, b = sorted(int(y) for y in self.years)
        return OLSConfig(years=(a, b), cross=tuple(s for s in STI_ORDER if s in set(self.cross)),
                         cross_intercept=bool(self.cross_intercept),
                         dynamic=tuple(o for o in DYNAMIC_OPTIONS if o in set(self.dynamic)),
                         diag_prev_lag=bool(self.diag_prev_lag))

    def as_record(self) -> dict:
        c = self.normalised()
        return {"years": list(c.years), "cross": list(c.cross), "cross_intercept": c.cross_intercept,
                "dynamic": list(c.dynamic), "diag_prev_lag": c.diag_prev_lag}

    @classmethod
    def from_record(cls, d: dict | None) -> "OLSConfig":
        d = d or {}
        return cls(years=tuple(d.get("years", DEFAULT_YEARS)), cross=tuple(d.get("cross", ())),
                   cross_intercept=bool(d.get("cross_intercept", True)),
                   dynamic=tuple(d.get("dynamic", ())), diag_prev_lag=bool(d.get("diag_prev_lag", False))).normalised()


def has_prev_lag(ocfg: OLSConfig, family: str, hiv: str) -> bool:
    """Does this design carry δ·HIV prevalence(t-1)? Only the primary HIV diagnoses model, and only when asked (D-52).
    # R: has_prev_lag <- function(o, family, hiv) isTRUE(o$diag_prev_lag) && family == "own" && hiv == "hiv_diagnoses"
    """
    return bool(ocfg.diag_prev_lag) and family == "own" and hiv == "hiv_diagnoses"


# =====================================================================================================================
# Designs and data
# =====================================================================================================================
def designs(ocfg: OLSConfig, regions: list[str]) -> list[tuple[str, str, str, str]]:
    """(family, hiv, region, option) in report order: own, then cross by STI, then dynamic by option."""
    o = ocfg.normalised()
    out = [("own", h, r, "") for h in HIV_MEASURES for r in regions]
    out += [("cross", h, r, s) for s in o.cross for h in HIV_MEASURES for r in regions]
    out += [("dynamic", h, r, d) for d in o.dynamic for h in HIV_MEASURES for r in regions]
    return out


def terms_of(family: str, option: str, regions: list[str], intercept: bool = True, prev_lag: bool = False) -> list[str]:
    """The coefficients a design can have, in table order (a design may lose a regressor with no data). `prev_lag`:
    the design carries HIV prevalence(t-1) (has_prev_lag)."""
    if family == "cross":
        return (["const"] if intercept else []) + list(regions)
    t = ["const", *STI_ORDER]
    if prev_lag:
        t.append("prev_lag")
    if family == "dynamic":
        t.append("hiv_lag")
        if option != "ar1":
            t.append(f"x_{option}")
    return t


def series_store(ri: pd.DataFrame) -> dict:
    """{(region, measure): Series of the regional index w̄ by year}."""
    return {(r, j): g.set_index("year")["w_bar"].astype(float) for (r, j), g in ri.groupby(["region", "disease"])}


def design_frame(store: dict, family: str, hiv: str, region: str, option: str, regions: list[str],
                 years: tuple[int, int], prev_lag: bool = False) -> tuple[pd.DataFrame, list[str]]:
    """The model frame (index: year; y and the regressors, without the constant) and notes on what was dropped.

    Years with any missing value are dropped; a regressor with no value in the window (an undefined index, D-30) is
    dropped first, with a note. Interaction partners are centred at the sample means after the rows are fixed.
    `prev_lag` (the primary HIV diagnoses model, D-52) adds the region's HIV prevalence index in t-1, read from the
    full series like the AR(1) lag, so only a window starting in 2008 loses its first year.
    # R: fr$prev_lag <- series_get(ri, region, "hiv_prevalence", yrs - 1)"""
    yrs = np.arange(int(years[0]), int(years[1]) + 1)
    get = lambda r, j: store.get((r, j), pd.Series(dtype=float)).reindex(yrs).to_numpy(float)  # noqa: E731
    cols = {"y": get(region, hiv)}
    if family in ("own", "dynamic"):
        for j in STI_ORDER:
            cols[j] = get(region, j)
    else:
        for r in regions:
            cols[r] = get(r, option)
    if prev_lag:                                 # HIV prevalence in t-1 (never t): D-52
        prev = store.get((region, "hiv_prevalence"), pd.Series(dtype=float))
        cols["prev_lag"] = prev.reindex(yrs - 1).to_numpy(float)
    if family == "dynamic":
        lag = store.get((region, hiv), pd.Series(dtype=float)).reindex(yrs - 1).to_numpy(float)
        cols["hiv_lag"] = lag
    frame = pd.DataFrame(cols, index=pd.Index(yrs, name="year"))
    notes = []
    empty = [c for c in frame.columns if c != "y" and frame[c].isna().all()]
    if empty:
        notes.append("no index in the window for " + ", ".join(TERM_LABEL.get(c, c) for c in empty)
                     + " (left out)")
        frame = frame.drop(columns=empty)
    frame = frame.dropna()
    if family == "dynamic" and option != "ar1" and "hiv_lag" in frame and len(frame):
        if option in frame:                      # both factors centred at the sample means
            frame[f"x_{option}"] = (frame["hiv_lag"] - frame["hiv_lag"].mean()) * (frame[option] - frame[option].mean())
    return frame, notes


def region_population(cfg, years: tuple[int, int]) -> pd.DataFrame:
    """Population of each region in each year (sum over its counties) from the run's population source, nearest
    available year where the source lacks one (sti_index.pop_weights). Point size in the figures."""
    from .sti_index import pop_weights
    among = tuple(f for f, _ in cfg.assignment)
    rows = []
    for t in range(int(years[0]), int(years[1]) + 1):
        P, _ = pop_weights(cfg.state, cfg.pop_source, t, among)
        for r, fl in cfg.regions.items():
            rows.append({"region": r, "year": t, "population": float(P.reindex(fl).sum())})
    return pd.DataFrame(rows, columns=["region", "year", "population"])


# =====================================================================================================================
# Estimation
# =====================================================================================================================
def ols(y: np.ndarray, X: np.ndarray, intercept: bool) -> dict | str:
    """OLS with classical inference, or the reason there is no estimate.

    β = (X'X)⁻¹X'y, V = s²(X'X)⁻¹ with s² = e'e/(n - p); R² centred with an intercept, uncentred without; F of the
    slopes (all coefficients without an intercept) = Wald / k on (k, n - p) df; DW = Σ(e_t - e_{t-1})²/Σe_t²;
    VIF = diag(corr(Z)⁻¹) over the non-constant regressors Z.
    # R: fit <- lm(y ~ X - 1); summary(fit); car::vif(fit)"""
    n, p = X.shape
    df = n - p
    if df < 1:
        return f"{n} years for {p} parameters"
    if np.linalg.matrix_rank(X) < p:
        return "regressors are collinear in this window"
    XtX = X.T @ X
    XtX_inv = np.linalg.inv(XtX)
    beta = np.linalg.solve(XtX, X.T @ y)
    e = y - X @ beta
    ssr = float(e @ e)
    V = ssr / df * XtX_inv
    tss = float(((y - y.mean()) ** 2).sum()) if intercept else float((y ** 2).sum())
    r2 = 1 - ssr / tss if tss > 0 else np.nan
    adj = 1 - (1 - r2) * ((n - 1) if intercept else n) / df
    S = list(range(1, p)) if intercept else list(range(p))
    k = len(S)
    F = float(beta[S] @ np.linalg.solve(V[np.ix_(S, S)], beta[S]) / k) if k and ssr > 0 else np.nan
    Z = X[:, 1:] if intercept else X
    if Z.shape[1] < 2:
        vif = 1.0 if Z.shape[1] == 1 else np.nan
    else:
        C = np.corrcoef(Z, rowvar=False)
        vif = float(np.max(np.diag(np.linalg.inv(C)))) if np.isfinite(C).all() else np.nan
    return {"beta": beta, "V": V, "df": df, "n": n, "p": p, "k": k, "S": S, "r2": r2, "adj_r2": adj, "F": F,
            "dw": float(np.sum(np.diff(e) ** 2) / ssr) if ssr > 0 else np.nan, "vif": vif, "e": e}


def d1_test(Q: np.ndarray, U: np.ndarray, nu_com: float) -> tuple[float, float]:
    """D1 (Li, Raghunathan and Rubin 1991) for H0: Q = 0 over M imputations, and its denominator df.

    Q: M × k estimates, U: M × k × k covariances. r = (1 + 1/M) tr(B Ū⁻¹)/k; D1 = Q̄'Ū⁻¹Q̄ / (k(1 + r));
    df: t = k(M - 1); 4 + (t - 4)[1 + (1 - 2/t)/r]² if t > 4, else t(1 + 1/k)(1 + 1/r)²/2; capped at ν_com (with
    nothing imputed, r = 0 and D1 is the classical F on (k, ν_com) df).
    # R: mice::D1(fit_full, fit_null) (its df rule differs: it does not cap at the complete-data df)"""
    M, k = Q.shape
    qbar, ubar = Q.mean(axis=0), U.mean(axis=0)
    B = np.cov(Q, rowvar=False, ddof=1).reshape(k, k) if M > 1 else np.zeros((k, k))
    r = (1 + 1 / M) * float(np.trace(B @ np.linalg.inv(ubar))) / k
    D = float(qbar @ np.linalg.solve(ubar, qbar)) / (k * (1 + r))
    if r <= 0:
        nu = np.inf
    else:
        t = k * (M - 1)
        nu = 4 + (t - 4) * (1 + (1 - 2 / t) / r) ** 2 if t > 4 else t * (1 + 1 / k) * (1 + 1 / r) ** 2 / 2
    return D, float(min(nu, nu_com))


def fit_design(stores: list[dict], family: str, hiv: str, region: str, option: str, regions: list[str],
               ocfg: OLSConfig) -> dict:
    """One design on every store (one per completed panel, or the single published-data store), pooled."""
    intercept = family != "cross" or ocfg.cross_intercept
    prev = has_prev_lag(ocfg, family, hiv)
    fits, frames, notes, reason = [], [], [], ""
    for store in stores:
        frame, nt = design_frame(store, family, hiv, region, option, regions, ocfg.years, prev_lag=prev)
        notes = nt
        terms = [c for c in frame.columns if c != "y"]
        if not len(frame):
            reason = "no year in the window has every index"
            break
        X = frame[terms].to_numpy(float)
        if intercept:
            X = np.column_stack([np.ones(len(frame)), X])
            terms = ["const", *terms]
        f = ols(frame["y"].to_numpy(float), X, intercept)
        if isinstance(f, str):
            reason = f
            break
        f["terms"], f["years"], f["X"], f["y"] = terms, frame.index.to_numpy(int), X, frame["y"].to_numpy(float)
        fits.append(f)
        frames.append(frame)
    key = {"family": family, "hiv": hiv, "region": region, "option": option}
    if reason or not fits:
        return {**key, "ok": False, "reason": reason or "no estimate", "notes": notes}
    if len({tuple(f["terms"]) for f in fits}) > 1 or len({tuple(f["years"]) for f in fits}) > 1:
        return {**key, "ok": False, "reason": "the sample differs across imputations", "notes": notes}
    f0, M = fits[0], len(fits)
    terms, df = f0["terms"], f0["df"]
    Q = np.stack([f["beta"] for f in fits])
    U = np.stack([np.diag(f["V"]) for f in fits])
    coefs = []
    for i, t in enumerate(terms):
        if M == 1:
            se = float(np.sqrt(U[0, i]))
            tval = Q[0, i] / se if se > 0 else np.nan
            row = {"est": float(Q[0, i]), "se": se, "df": float(df),
                   "p": float(2 * stats.t.sf(abs(tval), df)) if np.isfinite(tval) else np.nan, "lambda": np.nan}
        else:
            r = imp.rubin(Q[:, i], U[:, i], float(df))
            row = {"est": r["est"], "se": r["se"], "df": r["df"], "p": r["p"], "lambda": r["lambda"]}
        coefs.append({**key, "term": t, **row})
    S, k = f0["S"], f0["k"]
    if M == 1:
        F, df2 = f0["F"], float(df)
    elif k:
        F, df2 = d1_test(Q[:, S], np.stack([f["V"][np.ix_(S, S)] for f in fits]), float(df))
    else:
        F, df2 = np.nan, np.nan
    pF = float(stats.f.sf(F, k, df2)) if k and np.isfinite(F) and np.isfinite(df2) else np.nan
    beta_bar = Q.mean(axis=0)
    Xbar = np.mean(np.stack([f["X"] for f in fits]), axis=0)
    ybar = np.mean(np.stack([f["y"] for f in fits]), axis=0)
    lam = [c["lambda"] for c in coefs if np.isfinite(c["lambda"])]
    return {**key, "ok": True, "reason": "", "notes": notes, "coefs": coefs, "M": M,
            "fit": {**key, "n": int(f0["n"]), "p": int(f0["p"]), "df": int(df), "k": int(k),
                    "intercept": bool(intercept), "first_year": int(f0["years"].min()),
                    "last_year": int(f0["years"].max()),
                    "r2": float(np.mean([f["r2"] for f in fits])), "adj_r2": float(np.mean([f["adj_r2"] for f in fits])),
                    "F": float(F), "df1": float(k), "df2": float(df2), "p_F": pF,
                    "dw": float(np.mean([f["dw"] for f in fits])), "vif": float(np.mean([f["vif"] for f in fits])),
                    "max_lambda": float(max(lam)) if lam else np.nan, "imputations": M if M > 1 else 0},
            "points": pd.DataFrame({**key, "year": f0["years"], "y": ybar, "yhat": Xbar @ beta_bar})}


def compute(res: dict, ocfg: OLSConfig) -> dict:
    """Every design of `ocfg` for a finished STI Index run (`res` = sti_index.compute(cfg)). Fast: closed-form OLS on
    a few dozen yearly observations, so the tab computes it on demand.

    Returns fits (one row per design with an estimate), coefs (one row per coefficient), points (the year, observed y,
    fitted X'β̂ and the region's population), missing (designs with no estimate and why) and notes."""
    ocfg = ocfg.normalised()
    cfg = res["cfg"]
    regions = list(cfg.regions)
    base = series_store(res["region_index"])
    mi = res.get("mi") or {}
    hm = mi.get("region_hiv")
    stores = [base]
    if mi.get("M") and hm is not None and len(hm):
        stores = []
        for m in range(int(mi["M"])):
            s = dict(base)
            s.update(series_store(hm[hm["m"] == m]))
            stores.append(s)
    pop = region_population(cfg, ocfg.years)
    fits, coefs, points, missing, notes = [], [], [], [], []
    for fam, hiv, r, opt in designs(ocfg, regions):
        out = fit_design(stores, fam, hiv, r, opt, regions, ocfg)
        for n in out["notes"]:
            notes.append({"family": fam, "hiv": hiv, "region": r, "option": opt, "note": n})
        if not out["ok"]:
            missing.append({"family": fam, "hiv": hiv, "region": r, "option": opt, "reason": out["reason"]})
            continue
        fits.append(out["fit"])
        coefs += out["coefs"]
        points.append(out["points"])
    P = pd.concat(points, ignore_index=True) if points else pd.DataFrame(
        columns=["family", "hiv", "region", "option", "year", "y", "yhat"])
    P = P.merge(pop, on=["region", "year"], how="left")
    est_years = sorted(set(res["region_index"].loc[res["region_index"]["is_estimate"].astype(bool), "year"]))
    return {"cfg": ocfg, "index_cfg": cfg, "regions": regions, "imputations": len(stores) if len(stores) > 1 else 0,
            "fits": pd.DataFrame(fits), "coefs": pd.DataFrame(coefs), "points": P,
            "missing": pd.DataFrame(missing, columns=["family", "hiv", "region", "option", "reason"]),
            "notes": pd.DataFrame(notes, columns=["family", "hiv", "region", "option", "note"]),
            "estimated_years": [int(y) for y in est_years if ocfg.years[0] <= y <= ocfg.years[1]]}


# =====================================================================================================================
# Tables
# =====================================================================================================================
def pdf_col_widths(nt: NumTable, total: float = 6.5) -> list[float]:
    """Column widths in inches for the PDF: the statistics columns fixed, the coefficients sharing the rest (a
    coefficient cell wraps between 'est***' and '(se)', the usual two-line regression-table look)."""
    fixed = {"Region": 0.78, "N": 0.24, "R²": 0.34, "Adj. R²": 0.36, "F (df)": 0.68, "p(F)": 0.34, "DW": 0.3,
             "Max VIF": 0.38, "Max λ": 0.34}
    names = [c[0] for c in nt.cols]
    rest = max(total - sum(fixed.get(n, 0) for n in names), 0.5)
    k = sum(1 for n in names if n not in fixed)
    return [fixed.get(n, rest / max(k, 1)) for n in names]


def table_title(ols_res: dict, family: str, hiv: str, option: str) -> str:
    a, b = ols_res["cfg"].years
    if family == "own":
        what = f"{LABEL[hiv]} index on the region's gonorrhea, chlamydia and P&S syphilis indexes" + (
            " and its HIV prevalence index in t−1" if has_prev_lag(ols_res["cfg"], family, hiv) else "")
    elif family == "cross":
        what = f"{LABEL[hiv]} index of each region on every region's {LABEL[option].lower()} index"
    else:
        what = f"{LABEL[hiv]} index, {DYNAMIC_OPTIONS[option]}"
    return f"Index OLS, {what}, {a}-{b}"


def table_num(ols_res: dict, family: str, hiv: str, option: str = "") -> NumTable | None:
    """One row per assigned region: each coefficient as 'est*** (se)', then N, R², adjusted R², F (df1, df2), p(F),
    Durbin-Watson and the largest VIF (and the largest λ under imputation)."""
    regions = ols_res["regions"]
    cfg = ols_res["index_cfg"]
    F, C = ols_res["fits"], ols_res["coefs"]
    terms = terms_of(family, option, regions, ols_res["cfg"].cross_intercept,
                     prev_lag=has_prev_lag(ols_res["cfg"], family, hiv))
    sel = lambda D: D[(D["family"] == family) & (D["hiv"] == hiv) & (D["option"] == option)] if len(D) else D  # noqa
    Fs, Cs = sel(F), sel(C)
    if Fs is None or not len(Fs):
        return None
    rows = []
    for r in regions:
        row = {"region": cfg.region_label(r)}
        fr = Fs[Fs["region"] == r]
        cr = Cs[Cs["region"] == r].set_index("term") if len(Cs) else pd.DataFrame()
        for t in terms:
            ok = t in cr.index
            row[f"est_{t}"] = float(cr.at[t, "est"]) if ok else np.nan
            row[f"se_{t}"] = float(cr.at[t, "se"]) if ok else np.nan
            row[f"p_{t}"] = float(cr.at[t, "p"]) if ok else np.nan
        for c in ("n", "r2", "adj_r2", "F", "df1", "df2", "p_F", "dw", "vif", "max_lambda"):
            row[c] = float(fr[c].iat[0]) if len(fr) else np.nan
        rows.append(row)
    data = pd.DataFrame(rows)
    lab = lambda t: (f"{t} ({STI_SHORT[option]})" if family == "cross" and t in REGIONS else TERM_LABEL[t])  # noqa
    cols = [("Region", "text", "region")]
    cols += [(lab(t), "coefse", f"est_{t}", f"se_{t}", f"p_{t}", 3) for t in terms]
    cols += [("N", "fixed", "n", 0), ("R²", "fixed", "r2", 3), ("Adj. R²", "fixed", "adj_r2", 3),
             ("F (df)", "ftest", "F", "df1", "df2", 2), ("p(F)", "fixed", "p_F", 3), ("DW", "fixed", "dw", 2),
             ("Max VIF", "fixed", "vif", 1)]
    if ols_res.get("imputations"):
        cols.append(("Max λ", "fixed", "max_lambda", 2))
    return NumTable(data, cols)


def table_notes(ols_res: dict, family: str, hiv: str, option: str = "") -> list[str]:
    o, cfg = ols_res["cfg"], ols_res["index_cfg"]
    F = ols_res["fits"]
    Fs = F[(F["family"] == family) & (F["hiv"] == hiv) & (F["option"] == option)] if len(F) else F
    intercept = family != "cross" or o.cross_intercept
    out = [STARS_NOTE + (" Under multiple imputation, coefficients and SEs are pooled over "
                         f"{ols_res['imputations']} imputations by Rubin's rules (Barnard-Rubin df) and F is the D1 "
                         "statistic; λ is the share of a coefficient's variance due to the imputation."
                         if ols_res.get("imputations") else " Classical OLS standard errors.")]
    out.append("One observation per year: the regional index (" + ("population-weighted" if cfg.weighted else
                                                                    "unweighted county") + f" mean, base {cfg.base_year}). "
               + ("F tests that every slope is 0; R² is centred." if intercept else
                  "No intercept: F tests that every coefficient is 0, and R² is uncentred (about the origin)."))
    if has_prev_lag(o, family, hiv):
        out.append("δ is the coefficient on the region's HIV prevalence index in t−1, read from the full series "
                   "(HIV data begin in 2008, so a window starting in 2008 loses its first year). Prevalence is a "
                   "stock: it holds the diagnoses through t−1 and none of year t's, and it moves slowly, so it can "
                   "stand in for the region's trend.")
    if family == "dynamic":
        out.append("ρ is the coefficient on the region's HIV index in t−1, read from the full series. Interaction "
                   "partners are centred at the sample means, so ρ is the persistence at the mean "
                   "STI index and each STI coefficient the effect at the mean lagged HIV index.")
    if family == "cross":
        out.append(f"Regressors are every assigned region's {LABEL[option].lower()} index in the same year; the "
                   "regional STI indexes trend together, so the coefficients are imprecise when the VIF is large.")
    if len(Fs):
        thin = Fs[Fs["df"] <= 2]
        if len(thin):
            out.append(f"Residual df ≤ 2 in {', '.join(thin['region'])}: the fit is nearly saturated; widen the year "
                       "window for a usable test.")
        if (Fs["vif"] > 10).any():
            out.append("Max VIF above 10 in " + ", ".join(Fs.loc[Fs["vif"] > 10, "region"]) + ": the regressors are "
                       "close to collinear.")
    M = ols_res["missing"]
    Ms = M[(M["family"] == family) & (M["hiv"] == hiv) & (M["option"] == option)]
    if len(Ms):
        out.append("No estimate: " + "; ".join(f"{r} ({why})" for r, why in zip(Ms["region"], Ms["reason"])) + ".")
    N = ols_res["notes"]
    Ns = N[(N["family"] == family) & (N["hiv"] == hiv) & (N["option"] == option)]
    if len(Ns):
        out.append("; ".join(f"{r}: {n}" for r, n in zip(Ns["region"], Ns["note"])) + ".")
    if ols_res["estimated_years"]:
        out.append(f"{', '.join(map(str, ols_res['estimated_years']))} STI values are forecasts (the run's 2024 STI "
                   "forecast); standard errors ignore their forecast error.")
    return out


def tables_in(ols_res: dict) -> list[tuple[str, str, str]]:
    """(family, hiv, option) of every table this result can print, in report order."""
    o = ols_res["cfg"]
    out = [("own", h, "") for h in HIV_MEASURES]
    out += [("cross", h, s) for s in o.cross for h in HIV_MEASURES]
    out += [("dynamic", h, d) for d in o.dynamic for h in HIV_MEASURES]
    return out


# =====================================================================================================================
# Exports from the tab: Markdown, LaTeX, PNG
# =====================================================================================================================
def export_markdown(nt: NumTable, title: str, notes: list[str]) -> str:
    """A pipe table with its title and notes; asterisks are escaped so the stars print as stars."""
    df = nt.display()
    esc = lambda s: str(s).replace("|", r"\|").replace("*", r"\*")          # noqa: E731
    lines = [f"**{title}**", "", "| " + " | ".join(esc(c) for c in df.columns) + " |",
             "|" + "|".join(":---" if i == 0 else "---:" for i in range(df.shape[1])) + "|"]
    lines += ["| " + " | ".join(esc(v) for v in row) + " |" for row in df.itertuples(index=False)]
    lines += [""] + [esc(n) for n in notes]
    return "\n".join(lines) + "\n"


_TEX = [("\\", r"\textbackslash{}"), ("&", r"\&"), ("%", r"\%"), ("#", r"\#"), ("_", r"\_"), ("$", r"\$"),
        ("β₀", r"$\beta_0$"), ("β", r"$\beta$"), ("ρ", r"$\rho$"), ("δ", r"$\delta$"), ("α", r"$\alpha$"),
        ("λ", r"$\lambda$"), ("R²", r"$R^2$"), ("²", r"$^2$"), ("×", r"$\times$"), ("−", "-"), ("—", "---"),
        ("≤", r"$\leq$"), ("·", r"$\cdot$"), ("∗", "*")]


def _tex(s: str) -> str:
    s = str(s)
    for a, b in _TEX:
        s = s.replace(a, b)
    s = re.sub(r"(\d)(\*{1,3})", lambda m: m.group(1) + r"$^{" + m.group(2) + "}$", s)
    return re.sub(r"(?<![\w$^{])(\*{1,3})(?= p <)", lambda m: r"$^{" + m.group(1) + "}$", s)


def export_latex(nt: NumTable, title: str, notes: list[str], label: str = "tab:index-ols") -> str:
    """A booktabs table (needs \\usepackage{booktabs}); stars as superscripts, unicode symbols as math."""
    df = nt.display()
    spec = "l" + "r" * (df.shape[1] - 1)
    body = [" & ".join(_tex(v) for v in row) + r" \\" for row in df.itertuples(index=False)]
    return "\n".join([r"\begin{table}[htbp]", r"\centering", r"\footnotesize", rf"\caption{{{_tex(title)}}}",
                      rf"\label{{{label}}}", rf"\begin{{tabular}}{{{spec}}}", r"\toprule",
                      " & ".join(_tex(c) for c in df.columns) + r" \\", r"\midrule", *body, r"\bottomrule",
                      r"\end{tabular}", r"\par\smallskip", r"\begin{minipage}{0.95\linewidth}\scriptsize",
                      *[_tex(n) + r"\par" for n in notes], r"\end{minipage}", r"\end{table}"]) + "\n"


def export_png(nt: NumTable, title: str, notes: list[str]) -> bytes:
    """The printed table as a PNG (matplotlib), for pasting into slides or a document."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import textwrap
    from .config import INK, INK_SOFT
    df = nt.display()
    widths = np.array([max(len(str(c)), *(len(str(v)) for v in df.iloc[:, i])) for i, c in enumerate(df.columns)],
                      float) + 2
    W = max(6.0, min(16.0, widths.sum() * 0.075))
    wrapped = [textwrap.fill(n, int(W * 15)) for n in notes]
    note_lines = sum(w.count("\n") + 1 for w in wrapped)
    H = 0.55 + 0.26 * (len(df) + 1) + 0.15 * note_lines
    fig = plt.figure(figsize=(W, H), dpi=200)
    fig.patch.set_facecolor("white")
    top = 1 - 0.42 / H
    tab_h = 0.26 * (len(df) + 1) / H
    fig.text(0.01, 1 - 0.12 / H, title, ha="left", va="top", fontsize=9, fontweight="bold", color=INK)
    ax = fig.add_axes([0.01, top - tab_h, 0.98, tab_h])
    ax.axis("off")
    t = ax.table(cellText=df.values.tolist(), colLabels=list(df.columns), loc="upper left", cellLoc="right",
                 colLoc="right", colWidths=list(widths / widths.sum()), edges="horizontal")
    t.auto_set_font_size(False)
    t.set_fontsize(7.5)
    t.scale(1, 1.25)
    for (i, j), c in t.get_celld().items():
        c.set_edgecolor("#9a9992")
        c.set_linewidth(0.4 if i else 0.8)
        if j == 0:
            c.set_text_props(ha="left")
            c._loc = "left"
        if i == 0:
            c.set_text_props(fontweight="bold")
    fig.text(0.01, top - tab_h - 0.08 / H, "\n".join(wrapped), ha="left", va="top", fontsize=6.5, color=INK_SOFT)
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return buf.getvalue()


# =====================================================================================================================
# Figure data
# =====================================================================================================================
def figure_points(ols_res: dict, family: str, hiv: str, option: str = "") -> pd.DataFrame:
    P = ols_res["points"]
    return P[(P["family"] == family) & (P["hiv"] == hiv) & (P["option"] == option)].reset_index(drop=True)


def panel_title(ols_res: dict, family: str, hiv: str, option: str, region: str) -> str:
    cfg = ols_res["index_cfg"]
    F = ols_res["fits"]
    fr = F[(F["family"] == family) & (F["hiv"] == hiv) & (F["option"] == option) & (F["region"] == region)] \
        if len(F) else F
    head = cfg.region_label(region)
    if not len(fr):
        M = ols_res["missing"]
        why = M[(M["family"] == family) & (M["hiv"] == hiv) & (M["option"] == option) & (M["region"] == region)]
        return f"{head}: no estimate" + (f" ({why['reason'].iat[0]})" if len(why) else "")
    q = fr.iloc[0]
    return f"{head}: R² {q['r2']:.2f}, F p = {q['p_F']:.3f}, n = {int(q['n'])}"
