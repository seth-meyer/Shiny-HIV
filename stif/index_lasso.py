"""Index LASSO: which lags of a regional index predict it, and do an STI's lags predict the HIV index? (D-85)

Everything here uses the regional index series of the run, w̄_{jRt} (sti_index.region_index): one value per region,
measure and year. County values are never used: they are already averaged into the regional index, and mixing the two
would put two units of observation in one regression. Only observed years enter: 2000-2023 for the STIs (as far back
as the state has data) and 2008-2024 for HIV. The run's 2024 STI forecasts are left out.

Section 1, one model per region and measure (HIV, gonorrhea, chlamydia, P&S syphilis):

    w̄_{R,t} = α_R + φ1 w̄_{R,t-1} + φ2 w̄_{R,t-2} + φ3 w̄_{R,t-3} + ε_{R,t}

  1. LASSO selects the lags. The penalty is the one with the smallest AICc on the exact solution path. The selected
     lags are the ones available to Section 2.
  2. OLS refitted on the selected lags gives the same coefficients without LASSO's shrinkage, with standard errors. No
     stars: the years that chose the lags cannot also test them.
  3. Rolling-origin evaluation in calendar order: the forecast of year t uses a model whose standardisation, penalty,
     lags and coefficients all come from the years before t. It is compared with the naive forecast, the last value
     observed (w̄_{R,t-1}).

Section 2, HIV only, one model per region and HIV measure: the HIV index on the lags of HIV and of the STIs that
Section 1 selected, by LASSO, against (a) the naive forecast, the last HIV index observed, and (b) the regression
benchmark, OLS on all those lags, with a t-test on each and an F-test that the STI lags are jointly zero. It needs a
Section 1 check of HIV and of at least one STI. Its rolling-origin evaluation repeats the Section 1 selection at every
origin, on the years before the forecast year only; lags selected on the full series would carry later years into
earlier forecasts.

Under multiple imputation the HIV series differs between the M completed panels (the STI series does not). LASSO is
run on each panel; a lag is selected when at least half of the panels keep it (Wood, White and Royston 2008); OLS uses
that one set of lags on every panel and is pooled by Rubin's rules, F-tests by D1.

Predictive association only, nothing causal. The benchmark's p-values in Section 2 are optimistic: the same years
selected the lags (Methods M11).

# R: X <- embed(w, 4); y <- X[, 1]; L <- X[, -1]
#    path <- lars::lars(L, y, type = "lasso"); keep <- <smallest AICc on path>; summary(lm(y ~ L[, keep]))
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy import stats

from . import imputation as imp
from .config import HIV_MEASURES, LABEL, REGIONS
from .ols_tools import STARS_NOTE, d1_test, ols
from .tables import NumTable

SERIES = ("hiv", "gonorrhea", "chlamydia", "syphilis")       # the request's order: H, G, C, S
SERIES_LABEL = {"hiv": "H: HIV (prevalence and diagnoses)", "gonorrhea": "G: gonorrhea", "chlamydia": "C: chlamydia",
                "syphilis": "S: P&S syphilis"}
SHORT = {"hiv_diagnoses": "HIV", "hiv_prevalence": "HIV", "gonorrhea": "G", "chlamydia": "C", "syphilis": "S"}
LOW = {"hiv_diagnoses": "HIV diagnoses", "hiv_prevalence": "HIV prevalence", "gonorrhea": "gonorrhea",
       "chlamydia": "chlamydia", "syphilis": "P&S syphilis"}
LAGS = (1, 2, 3)
ALPHA = 0.05                  # the level of Section 2's tests
MIN_ROWS = 8                  # fewest years a model is fitted on, in full or in a rolling forecast
MIN_FORECASTS = 3             # fewer one-year-ahead forecasts than this give no RMSE
KEEP_SHARE = 0.5              # share of the imputed panels that must keep a lag
ACF_LAGS = 10                 # the longest lag in the ACF and PACF plots (at most half the series)
SELECTED = "The following lags were selected by LASSO and are available for subsequent predictive analysis."
NOT_RUN = "Index LASSO was not run for this report."
NOT_RUN_2 = "Section 2 (prediction of the HIV index) was not run for this report."
_EPS = 1e-10


@dataclass(frozen=True)
class LassoConfig:
    """What the Index LASSO tab runs: the regions, the series (H, G, C, S) and whether Section 2 was run as well."""
    regions: tuple[str, ...] = REGIONS
    series: tuple[str, ...] = SERIES
    section2: bool = False

    def normalised(self) -> "LassoConfig":
        c = LassoConfig(tuple(r for r in REGIONS if r in set(self.regions)),
                        tuple(s for s in SERIES if s in set(self.series)), bool(self.section2))
        return c if not c.section2 or section2_ready(c) else LassoConfig(c.regions, c.series, False)

    def as_record(self) -> dict:
        c = self.normalised()
        return {"regions": list(c.regions), "series": list(c.series), "section2": c.section2}

    @classmethod
    def from_record(cls, d: dict | None) -> "LassoConfig":
        d = d or {}
        return cls(tuple(d.get("regions", REGIONS)), tuple(d.get("series", SERIES)),
                   bool(d.get("section2", False))).normalised()

    @property
    def measures(self) -> tuple[str, ...]:
        """The index series tested: "hiv" is both HIV measures, as everywhere in the STI Index tab."""
        return tuple(m for s in self.series for m in (HIV_MEASURES if s == "hiv" else (s,)))


def section2_ready(cfg: LassoConfig) -> bool:
    """Section 2 needs a Section 1 check of HIV and of at least one of G, C and S."""
    return "hiv" in cfg.series and any(s in cfg.series for s in SERIES[1:])


# =====================================================================================================================
# Series and lags
# =====================================================================================================================
def series_store(ri: pd.DataFrame) -> dict:
    """{(region, measure): the observed regional index by year, every calendar year present (NaN where missing)}."""
    d = ri[~ri["is_estimate"].astype(bool)] if "is_estimate" in ri else ri
    out = {}
    for (r, j), g in d.groupby(["region", "disease"]):
        s = g.set_index("year")["w_bar"].astype(float).dropna()
        if len(s):
            out[(r, j)] = s.reindex(range(int(s.index.min()), int(s.index.max()) + 1))
    return out


def stores_of(res: dict) -> list[dict]:
    """One store per completed panel under multiple imputation (only the HIV series differ), else a single store."""
    base = series_store(res["region_index"])
    mi = res.get("mi") or {}
    hm = mi.get("region_hiv")
    if not mi.get("M") or hm is None or not len(hm):
        return [base]
    return [{**base, **series_store(hm[hm["m"] == m])} for m in range(int(mi["M"]))]


def lag_frame(store: dict, region: str, target: str, terms: list[tuple[str, int]]) -> pd.DataFrame:
    """y = the target's index in year t and one column per (measure, lag) with that measure's index in year t - lag.
    Years with any value missing are dropped, so a gap in the series removes the years whose lags fall in it.
    # R: data.frame(year = yrs, y = w[as.character(yrs)], L1 = w[as.character(yrs - 1)], ...) |> na.omit()"""
    y = store.get((region, target))
    if y is None:
        return pd.DataFrame(columns=pd.Index(["y", *terms], tupleize_cols=False), dtype=float)
    yrs = y.index.to_numpy(int)
    D = np.full((len(yrs), 1 + len(terms)), np.nan)
    D[:, 0] = y.to_numpy(float)
    for i, (j, k) in enumerate(terms, start=1):
        s = store.get((region, j))
        if s is not None:                                          # every calendar year is present: position = year - first
            at = yrs - k - int(s.index[0])
            ok = (at >= 0) & (at < len(s))
            D[ok, i] = s.to_numpy(float)[at[ok]]
    ok = np.isfinite(D).all(axis=1)
    return pd.DataFrame(D[ok], index=pd.Index(yrs[ok], name="year"),
                        columns=pd.Index(["y", *terms], tupleize_cols=False))


# =====================================================================================================================
# LASSO: the exact path, and the penalty with the smallest AICc
# =====================================================================================================================
def lasso_path(G: np.ndarray, c: np.ndarray, max_active: int) -> list[tuple[float, np.ndarray]]:
    """The knots (λ, b) of the LASSO path min_b ½ b'Gb - c'b + λ‖b‖₁ with G = X'X/n and c = X'y/n (X standardised,
    y centred), from λ_max = max|c| (b = 0) down to 0 or until `max_active` coefficients are non-zero.

    Between knots b is linear in λ: with active set A and signs s, b_A moves by (G_AA)⁻¹ s per unit fall of λ. A knot
    is where a coefficient enters (its correlation c - Gb reaches ±λ) or leaves (it reaches 0) (Efron, Hastie,
    Johnstone and Tibshirani 2004).
    # R: lars::lars(X, y, type = "lasso", normalize = FALSE, intercept = FALSE)$beta"""
    p = len(c)
    b, r = np.zeros(p), np.asarray(c, float).copy()
    lam = float(np.max(np.abs(r))) if p else 0.0
    knots = [(lam, b.copy())]
    if lam <= _EPS:
        return knots
    active = [int(np.argmax(np.abs(r)))]
    signs = {active[0]: np.sign(r[active[0]])}
    for _ in range(8 * p + 8):
        if len(active) > max_active:
            break
        GA = G[np.ix_(active, active)]
        if np.linalg.matrix_rank(GA) < len(active):
            break
        d = np.linalg.solve(GA, np.array([signs[j] for j in active]))
        a = G[:, active] @ d
        step, event, who = lam, "end", -1
        for j in range(p):
            if j in signs:
                continue
            for num, den, s in ((lam - r[j], 1 - a[j], 1.0), (lam + r[j], 1 + a[j], -1.0)):
                if den > _EPS and _EPS < num / den < step - _EPS:
                    step, event, who = num / den, "in", (j, s)
        for i, j in enumerate(active):
            if abs(d[i]) > _EPS and _EPS < -b[j] / d[i] < step - _EPS:
                step, event, who = -b[j] / d[i], "out", j
        b[active] += step * d
        r -= step * a
        lam -= step
        if event == "out":
            b[who] = 0.0
            active.remove(who)
            del signs[who]
        elif event == "in":
            active.append(who[0])
            signs[who[0]] = who[1]
        knots.append((max(lam, 0.0), b.copy()))
        if event == "end" or not active:
            break
    return knots


def aicc(rss: float, n: int, df: int) -> float:
    """n ln(RSS/n) + 2K + 2K(K + 1)/(n - K - 1), K = df + 2 (the intercept and σ²); infinite when n - K - 1 < 1."""
    K = df + 2
    if n - K - 1 < 1:
        return np.inf
    return n * np.log(rss / n) + 2 * K + 2 * K * (K + 1) / (n - K - 1)


def lasso_aicc(y: np.ndarray, X: np.ndarray) -> dict | str:
    """The LASSO fit with the smallest AICc on its path, or the reason there is none.

    Only the knots need checking: between two knots the number of non-zero coefficients is fixed and RSS falls with λ,
    so AICc is smallest at the knot with the lower λ. Coefficients are returned on the index scale; a tie goes to the
    larger penalty.
    # R: no direct equivalent; stif's R template has the same function (lasso_aicc)"""
    n, p = X.shape
    if n < MIN_ROWS:
        return f"{n} usable years (at least {MIN_ROWS} needed)"
    mx, sx, my = X.mean(axis=0), X.std(axis=0), y.mean()
    yc = y - my
    tss = float(yc @ yc)
    if tss <= _EPS ** 2 or (sx <= _EPS).any():
        return "the index does not vary"
    Z = (X - mx) / sx
    G, c = Z.T @ Z / n, Z.T @ yc / n
    best = None
    for lam, b in lasso_path(G, c, max_active=min(p, n - 4)):
        df = int((b != 0).sum())
        rss = max(float(tss - 2 * n * (c @ b) + n * (b @ G @ b)), 1e-12 * tss)
        crit = aicc(rss, n, df)
        if best is None or crit < best["aicc"] - 1e-9:
            best = {"lam": float(lam), "b": b, "df": df, "aicc": float(crit), "r2": 1 - rss / tss}
    beta = best.pop("b") / sx
    return {**best, "beta": beta, "const": float(my - mx @ beta), "n": n}


def bg_test(e: np.ndarray, X: np.ndarray, years: np.ndarray) -> float:
    """p-value of the Breusch-Godfrey LM test of first-order serial correlation in the residuals: n R² of e on X and
    e_{t-1} (0 for the first year and after a gap), χ²(1). Durbin-Watson is not valid here: the regressors hold lags
    of the dependent variable.
    # R: lmtest::bgtest(fit, order = 1)$p.value"""
    lag = np.zeros_like(e)
    lag[1:] = np.where(np.diff(years) == 1, e[:-1], 0.0)
    W = np.column_stack([X, lag])
    tss = float(e @ e)
    if tss <= 0 or np.linalg.matrix_rank(W) < W.shape[1] or len(e) <= W.shape[1]:
        return np.nan
    b = np.linalg.lstsq(W, e, rcond=None)[0]
    u = e - W @ b
    return float(stats.chi2.sf(len(e) * (1 - float(u @ u) / tss), 1))


# =====================================================================================================================
# One target, one region: LASSO, the OLS fit and the rolling forecasts, on every completed panel
# =====================================================================================================================
def _ols_pooled(frames: list[pd.DataFrame], terms: list, block: list | None = None) -> dict | str:
    """OLS of y on an intercept and `terms` on every panel, pooled: coefficients, F of all slopes and, when `block`
    names some of the terms, F of those alone."""
    fits = []
    for f in frames:
        X = np.column_stack([np.ones(len(f)), f[terms].to_numpy(float)]) if terms else np.ones((len(f), 1))
        o = ols(f["y"].to_numpy(float), X, True)
        if isinstance(o, str):
            return o
        o["bg"] = bg_test(o["e"], X, f.index.to_numpy(int))
        fits.append(o)
    M, df = len(fits), float(fits[0]["df"])
    Q = np.stack([o["beta"] for o in fits])
    V = np.stack([o["V"] for o in fits])
    coefs = {}
    for i, t in enumerate(["const", *terms]):
        if M == 1:
            se = float(np.sqrt(V[0, i, i]))
            p = float(2 * stats.t.sf(abs(Q[0, i]) / se, df)) if se > 0 else np.nan
            coefs[t] = {"est": float(Q[0, i]), "se": se, "df": df, "p": p, "lambda": np.nan}
        else:
            q = imp.rubin(Q[:, i], V[:, i, i], df)
            coefs[t] = {k: q[k] for k in ("est", "se", "df", "p", "lambda")}

    def ftest(idx: list[int]) -> tuple[float, float, float, float]:
        if not idx:
            return np.nan, np.nan, np.nan, np.nan
        k, ix = len(idx), np.ix_(range(M), idx, idx)
        if M == 1:
            F, df2 = float(Q[0, idx] @ np.linalg.solve(V[ix][0], Q[0, idx]) / k), df
        else:
            F, df2 = d1_test(Q[:, idx], V[ix], df)
        return F, float(k), df2, float(stats.f.sf(F, k, df2))

    return {"coefs": coefs, "F": ftest(list(range(1, len(terms) + 1))),
            "F_block": ftest([1 + terms.index(t) for t in block or []]),
            "r2": float(np.mean([o["r2"] for o in fits])) if terms else np.nan,
            "adj_r2": float(np.mean([o["adj_r2"] for o in fits])) if terms else np.nan,
            "bg_p": float(np.median([o["bg"] for o in fits])), "df": df}


def _arrays(store: dict, region: str, target: str, terms: list) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """lag_frame as arrays: the years, y and the lags (a column per term)."""
    f = lag_frame(store, region, target, terms)
    return f.index.to_numpy(int), f["y"].to_numpy(float), f[terms].to_numpy(float) if terms else np.empty((len(f), 0))


def _forecast(y: np.ndarray, X: np.ndarray, x0: np.ndarray, how: str) -> float:
    """The forecast of one year, with lags x0, from the training years (y, X): LASSO or OLS; the training mean when no
    lag was selected; NaN when the model cannot be fitted."""
    if not X.shape[1]:
        return float(y.mean())
    if how == "lasso":
        f = lasso_aicc(y, X)
        return np.nan if isinstance(f, str) else f["const"] + float(x0 @ f["beta"])
    o = ols(y, np.column_stack([np.ones(len(y)), X]), True)
    return np.nan if isinstance(o, str) else float(o["beta"] @ np.r_[1.0, x0])


def select_lags(stores: list[dict], region: str, measure: str, before: int | None = None) -> list[tuple[str, int]]:
    """The lags Section 1 selects for one region and series: those LASSO keeps in at least half of the panels. With
    `before`, from the years before it only. Empty when the series is missing or too short.
    # R: which(rowMeans(sapply(panels, \\(w) lasso_aicc(lag_frame(w[w$year < before, ]))$beta != 0)) >= 0.5)"""
    terms = [(measure, k) for k in LAGS]
    kept = []
    for s in stores if measure in HIV_MEASURES else stores[:1]:      # the STI series are the same in every panel
        yrs, y, X = _arrays(s, region, measure, terms)
        m = np.ones(len(yrs), bool) if before is None else yrs < before
        fit = lasso_aicc(y[m], X[m])
        if isinstance(fit, str):
            return []
        kept.append(fit["beta"] != 0)
    return [t for t, k in zip(terms, np.mean(kept, axis=0)) if k >= KEEP_SHARE]


def rolling_origin(stores: list[dict], region: str, target: str, stis: tuple[str, ...] | None) -> list[pd.DataFrame]:
    """Rolling-origin evaluation in calendar order, one frame per panel: for each test year t, everything is learned
    from the years before t (standardisation, penalty, lags, coefficients), then t is forecast from its own lags.

    Section 1 (`stis` None): LASSO on the target's three lags. Section 2: the lags are first selected again for HIV and
    for each STI on the years before t, then LASSO and the regression benchmark (OLS) are fitted on the HIV years
    before t. The first test year is the one after MIN_ROWS usable years. A year any method cannot forecast is left
    out for all of them, so every method is scored on the same years.
    # R: for (t in test_years) { past <- subset(d, year < t); fit <- lasso_aicc(past); predict(fit, d[d$year == t, ]) }"""
    own = [(target, k) for k in LAGS]
    cols = ["year", "y", "naive", "lasso", *(["ols"] if stis else [])]
    rows = [[] for _ in stores]
    for t in _arrays(stores[0], region, target, own)[0][MIN_ROWS:]:
        t = int(t)
        terms = own if stis is None else [x for j in (target, *stis) for x in select_lags(stores, region, j, t)]
        for m, s in enumerate(stores):
            yrs, y, X = _arrays(s, region, target, terms)
            now, past = np.flatnonzero(yrs == t), yrs < t
            if not len(now):
                continue
            i = now[0]
            row = {"year": t, "y": float(y[i]), "naive": float(s[(region, target)].get(t - 1, np.nan)),
                   "lasso": _forecast(y[past], X[past], X[i], "lasso")}
            if stis:
                row["ols"] = _forecast(y[past], X[past], X[i], "ols")
            rows[m].append(row)
    out = [pd.DataFrame(r, columns=cols) for r in rows]
    ok = set.intersection(*[set(d.dropna()["year"]) for d in out])
    return [d[d["year"].isin(ok)].reset_index(drop=True) for d in out]


def fit_target(stores: list[dict], region: str, target: str, terms: list[tuple[str, int]],
               stis: tuple[str, ...] | None = None) -> dict | str:
    """LASSO on `terms`, the OLS fit and the rolling-origin comparison, for one region and target. Section 1 (`stis`
    None) refits OLS on the lags LASSO selected; Section 2 fits it on every term (the regression benchmark), and
    `stis` are the STIs whose lags are selected again at every origin."""
    section = 1 if stis is None else 2
    frames = [lag_frame(s, region, target, terms) for s in stores]
    if not len(frames[0]):
        return "no index series" if (region, target) not in stores[0] else "no year with every lag observed"
    if len({tuple(f.index) for f in frames}) > 1:
        return "the sample differs across imputations"
    fits = [lasso_aicc(f["y"].to_numpy(float), f[terms].to_numpy(float)) for f in frames]
    bad = [f for f in fits if isinstance(f, str)]
    if bad:
        return bad[0]
    B = np.stack([f["beta"] for f in fits])
    kept = (B != 0).mean(axis=0)
    selected = [t for t, k in zip(terms, kept) if k >= KEEP_SHARE]
    sti = [t for t in terms if t[0] != target]
    o = _ols_pooled(frames, selected if section == 1 else list(terms), sti if section == 2 else None)
    notes = []
    if isinstance(o, str):
        notes.append(f"no OLS fit ({o})")
        o = None
    rolls = rolling_origin(stores, region, target, stis)
    n_fc = len(rolls[0])
    yrs = frames[0].index.to_numpy(int)
    rmse = lambda c: float(np.mean([np.sqrt(np.mean((q[c] - q["y"]) ** 2)) for q in rolls]))          # noqa: E731
    enough = n_fc >= MIN_FORECASTS
    nv = rmse("naive") if enough else np.nan
    skill = lambda v: 1 - v / nv if np.isfinite(nv) and nv > 0 else np.nan                           # noqa: E731
    la = rmse("lasso") if enough else np.nan
    fit = {"n": len(yrs), "first_year": int(yrs.min()), "last_year": int(yrs.max()),
           "penalty": float(np.mean([f["lam"] for f in fits])), "r2_lasso": float(np.mean([f["r2"] for f in fits])),
           "r2": o["r2"] if o else np.nan, "adj_r2": o["adj_r2"] if o else np.nan, "bg_p": o["bg_p"] if o else np.nan,
           "n_forecasts": n_fc, "fc_first": int(rolls[0]["year"].min()) if enough else np.nan,
           "fc_last": int(rolls[0]["year"].max()) if enough else np.nan,
           "rmse_naive": nv, "rmse_lasso": la, "skill_lasso": skill(la)}
    if section == 2:
        ov = rmse("ols") if enough else np.nan
        F, Fb = (o["F"], o["F_block"]) if o else ((np.nan,) * 4, (np.nan,) * 4)
        fit.update(rmse_ols=ov, skill_ols=skill(ov), F=F[0], df1=F[1], df2=F[2], p_F=F[3],
                   F_sti=Fb[0], df1_sti=Fb[1], df2_sti=Fb[2], p_F_sti=Fb[3])
    if not enough:
        notes.append(f"{n_fc} test year{'' if n_fc == 1 else 's'}, too few to compare")
    coefs = []
    for i, (t, k) in enumerate(zip(terms, kept)):
        c = (o["coefs"].get(t) if o else None) or {"est": np.nan, "se": np.nan, "df": np.nan, "p": np.nan,
                                                   "lambda": np.nan}
        coefs.append({"term": t[0], "lag": int(t[1]), "lasso": float(B[:, i].mean()), "kept": float(k),
                      "selected": bool(k >= KEEP_SHARE), **c})
    fc = pd.concat(rolls).groupby("year", as_index=False).mean()
    return {"fit": fit, "coefs": coefs, "forecasts": fc, "notes": notes}


# =====================================================================================================================
# ACF and PACF
# =====================================================================================================================
def longest_run(s: pd.Series) -> pd.Series:
    """The longest stretch of consecutive observed years (the later one in a tie): ACF and PACF need no gaps."""
    best, cur = [], []
    for y, v in s.items():
        cur = [*cur, y] if np.isfinite(v) else []
        if len(cur) >= len(best) and cur:
            best = cur
    return s.loc[best]


def acf(x: np.ndarray, nlag: int) -> np.ndarray:
    """r_k = Σ_{t>k}(x_t - x̄)(x_{t-k} - x̄) / Σ(x_t - x̄)², k = 1..nlag.  # R: acf(x, nlag, plot = FALSE)$acf[-1]"""
    d = np.asarray(x, float) - np.mean(x)
    return np.array([float(d[k:] @ d[:-k]) for k in range(1, nlag + 1)]) / float(d @ d)


def pacf(r: np.ndarray) -> np.ndarray:
    """Partial autocorrelations from r_1..r_K by the Durbin-Levinson recursion.  # R: pacf(x, K, plot = FALSE)$acf"""
    out, phi = [], np.array([])
    for k in range(1, len(r) + 1):
        prev = r[:k - 1]
        a = (r[k - 1] - phi @ prev[::-1]) / (1 - phi @ prev) if k > 1 else r[0]
        phi = np.r_[phi - a * phi[::-1], a]
        out.append(float(a))
    return np.array(out)


def correlograms(store: dict, regions, measures) -> pd.DataFrame:
    """One row per region, measure and lag: ACF, PACF, the series length used and the ±1.96/√n band."""
    rows = []
    for j in measures:
        for r in regions:
            s = store.get((r, j))
            x = longest_run(s) if s is not None else pd.Series(dtype=float)
            K = min(ACF_LAGS, len(x) // 2)
            if len(x) < MIN_ROWS or float(x.std(ddof=0)) <= _EPS:
                continue
            a = acf(x.to_numpy(float), K)
            for k, (u, v) in enumerate(zip(a, pacf(a)), start=1):
                rows.append({"measure": j, "region": r, "lag": k, "acf": float(u), "pacf": float(v), "n": len(x),
                             "first_year": int(x.index.min()), "last_year": int(x.index.max()),
                             "band": float(1.96 / np.sqrt(len(x)))})
    return pd.DataFrame(rows, columns=["measure", "region", "lag", "acf", "pacf", "n", "first_year", "last_year",
                                       "band"])


# =====================================================================================================================
# The two sections
# =====================================================================================================================
def _collect(items: list[tuple[str, str, dict | str]]) -> dict:
    fits, coefs, fcs, missing, notes = [], [], [], [], []
    for j, r, out in items:
        key = {"measure": j, "region": r}
        if isinstance(out, str):
            missing.append({**key, "reason": out})
            continue
        fits.append({**key, **out["fit"]})
        coefs += [{**key, **c} for c in out["coefs"]]
        fcs.append(out["forecasts"].assign(**key))
        notes += [{**key, "note": n} for n in out["notes"]]
    return {"fits": pd.DataFrame(fits), "coefs": pd.DataFrame(coefs),
            "forecasts": pd.concat(fcs, ignore_index=True) if fcs else pd.DataFrame(),
            "missing": pd.DataFrame(missing, columns=["measure", "region", "reason"]),
            "notes": pd.DataFrame(notes, columns=["measure", "region", "note"])}


def section1(res: dict, lcfg: LassoConfig, stores: list[dict] | None = None) -> dict:
    """The lag check of every chosen region and series, and their ACF and PACF."""
    stores = stores or stores_of(res)
    assigned = set(res["cfg"].regions)
    items = [(j, r, fit_target(stores, r, j, [(j, k) for k in LAGS]) if r in assigned else "no county assigned")
             for j in lcfg.measures for r in lcfg.regions]
    return {**_collect(items),
            "acf": correlograms(series_store(res["region_index"]), [r for r in lcfg.regions if r in assigned],
                                lcfg.measures)}


def selected(s1: dict, region: str, measure: str) -> list[tuple[str, int]]:
    """The lags of one region and series that Section 1 selected, as (measure, lag)."""
    C = s1["coefs"]
    if not len(C):
        return []
    q = C[(C["region"] == region) & (C["measure"] == measure) & C["selected"].astype(bool)]
    return [(measure, int(k)) for k in sorted(q["lag"])]


def section2(res: dict, lcfg: LassoConfig, s1: dict, stores: list[dict] | None = None) -> dict:
    """The HIV index of each region on the lags of HIV and of the STIs that Section 1 selected."""
    if not section2_ready(lcfg):
        raise ValueError("Section 2 needs a Section 1 check of HIV and of at least one of G, C and S.")
    stores = stores or stores_of(res)
    stis = tuple(s for s in SERIES[1:] if s in lcfg.series)
    items = []
    for h in HIV_MEASURES:
        for r in lcfg.regions:
            own = selected(s1, r, h)
            sti = [t for s in stis for t in selected(s1, r, s)]
            if r not in res["cfg"].regions:
                out = "no county assigned"
            elif not sti:
                out = "Section 1 selected no STI lag"
            else:
                out = fit_target(stores, r, h, own + sti, stis)
                if not own and not isinstance(out, str):
                    out["notes"].append("Section 1 selected no HIV lag, so only STI lags enter; two trending series can "
                                        "then look related by chance")
            items.append((h, r, out))
    return _collect(items)


def compute(res: dict, lcfg: LassoConfig) -> dict:
    """Index LASSO for a finished STI Index run (`res` = sti_index.compute(cfg)): Section 1, and Section 2 when the
    configuration asks for it. A second or two under multiple imputation."""
    lcfg = lcfg.normalised()
    if not lcfg.regions or not lcfg.series:
        raise ValueError("Choose at least one region and one series.")
    stores = stores_of(res)
    s1 = section1(res, lcfg, stores)
    return {"cfg": lcfg, "index_cfg": res["cfg"], "imputations": len(stores) if len(stores) > 1 else 0,
            "section1": s1, "section2": section2(res, lcfg, s1, stores) if lcfg.section2 else None}


def add_section2(res: dict, out: dict) -> dict:
    """`out` (a Section 1 result) with Section 2 computed from it, without running Section 1 again."""
    c = out["cfg"]
    c2 = LassoConfig(c.regions, c.series, True)
    return {**out, "cfg": c2, "section2": section2(res, c2, out["section1"])}


# =====================================================================================================================
# Tables. Every table has the four rows R1-R4; a region that was not run prints a dash in every cell.
# =====================================================================================================================
TABLE_KINDS = {1: ("coef", "forecast"), 2: ("lasso", "kept", "ols", "tests", "forecast")}


def region_label(lres: dict, r: str) -> str:
    cfg = lres["index_cfg"]
    return cfg.region_label(r) if r in cfg.regions else r


def lag_name(k: int) -> str:
    return f"t−{k}"


def terms_used(lres: dict, hiv: str) -> list[tuple[str, int]]:
    """Section 2's columns: every lag that enters the model of at least one region, HIV first, then G, C, S."""
    C = lres["section2"]["coefs"] if lres.get("section2") else pd.DataFrame()
    if not len(C):
        return []
    have = {(t, int(k)) for t, k in C.loc[C["measure"] == hiv, ["term", "lag"]].itertuples(index=False)}
    return [(j, k) for j in (hiv, *SERIES[1:]) for k in LAGS if (j, k) in have]


def tables_in(lres: dict) -> list[tuple[int, str, str]]:
    """(section, kind, measure) of every table this result prints, in report order."""
    out = [(1, k, j) for j in lres["cfg"].measures for k in TABLE_KINDS[1]]
    if lres.get("section2"):
        out += [(2, k, h) for h in HIV_MEASURES if terms_used(lres, h) for k in TABLE_KINDS[2]
                if k != "kept" or lres.get("imputations")]
    return out


def table_title(lres: dict, section: int, kind: str, measure: str) -> str:
    lab = LABEL[measure]
    what = {(1, "coef"): f"{lab} index on its own lags: LASSO, and OLS refitted on the selected lags",
            (1, "forecast"): f"{lab} index: rolling-origin error of LASSO against the last value observed",
            (2, "lasso"): f"{lab} index on the selected HIV and STI lags: LASSO coefficients",
            (2, "kept"): f"{lab} index: share of the imputed panels in which LASSO keeps each lag (%)",
            (2, "ols"): f"{lab} index on the same lags: regression benchmark (OLS with every lag)",
            (2, "tests"): f"{lab} index: tests of the regression benchmark",
            (2, "forecast"): f"{lab} index: rolling-origin error of LASSO, the regression benchmark and the last value "
                             "observed"}
    return f"Index LASSO, Section {section}. {what[(section, kind)]}"


def table_num(lres: dict, section: int, kind: str, measure: str) -> NumTable:
    sec = lres[f"section{section}"]
    F, C = sec["fits"], sec["coefs"]
    terms = [(measure, k) for k in LAGS] if section == 1 else terms_used(lres, measure)
    mi = bool(lres.get("imputations"))
    fit_cols = ("n", "first_year", "last_year", "penalty", "r2_lasso", "r2", "adj_r2", "bg_p", "fc_first", "fc_last",
                "n_forecasts", "rmse_naive", "rmse_lasso", "skill_lasso", "rmse_ols", "skill_ols", "F", "df1", "df2",
                "p_F", "F_sti", "df1_sti", "df2_sti", "p_F_sti")
    rows = []
    for r in REGIONS:
        row = {"region": region_label(lres, r)}
        f = F[(F["measure"] == measure) & (F["region"] == r)] if len(F) else F
        for c in fit_cols:
            row[c] = float(f[c].iat[0]) if len(f) and c in f else np.nan
        c_ = C[(C["measure"] == measure) & (C["region"] == r)] if len(C) else C
        by = {(q.term, int(q.lag)): q for q in c_.itertuples()} if len(c_) else {}
        for j, k in terms:
            q, n = by.get((j, k)), f"{j}_{k}"
            row[f"lasso_{n}"] = float(q.lasso) if q else np.nan
            row[f"kept_{n}"] = 100 * float(q.kept) if q else np.nan
            row[f"est_{n}"], row[f"se_{n}"], row[f"p_{n}"] = (
                (float(q.est), float(q.se), float(q.p) if section == 2 else np.nan) if q else (np.nan,) * 3)
        rows.append(row)
    d = pd.DataFrame(rows)
    head = lambda j, k: lag_name(k) if section == 1 else f"{SHORT[j]} {lag_name(k)}"                  # noqa: E731
    reg, n = ("Region", "text", "region"), ("N", "fixed", "n", 0)
    L = [(f"LASSO {head(j, k)}", "fixed", f"lasso_{j}_{k}", 3) for j, k in terms]
    O = [(f"OLS {head(j, k)}", "coefse", f"est_{j}_{k}", f"se_{j}_{k}", f"p_{j}_{k}", 3) for j, k in terms]
    K = [(f"Kept {head(j, k)}" + (" (%)" if section == 1 else ""), "fixed", f"kept_{j}_{k}", 0)
         for j, k in terms] if mi else []
    fc = [("Test years", "range", "fc_first", "fc_last"), ("RMSE naive", "fixed", "rmse_naive", 3)]
    cols = {
        (1, "coef"): [reg, *L, *O, *K, n],
        (1, "forecast"): [reg, ("Years", "range", "first_year", "last_year"), n, ("Penalty", "fixed", "penalty", 4),
                          ("R² LASSO", "fixed", "r2_lasso", 3), ("R² OLS", "fixed", "r2", 3),
                          ("BG p", "fixed", "bg_p", 3), *fc, ("RMSE LASSO", "fixed", "rmse_lasso", 3),
                          ("Skill", "fixed", "skill_lasso", 3)],
        (2, "lasso"): [reg, *L, ("Penalty", "fixed", "penalty", 4), ("R²", "fixed", "r2_lasso", 3), n],
        (2, "kept"): [reg, *K],
        (2, "ols"): [reg, *O, n],
        (2, "tests"): [reg, ("Years", "range", "first_year", "last_year"), n, ("R²", "fixed", "r2", 3),
                       ("Adj. R²", "fixed", "adj_r2", 3), ("F, all lags (df)", "ftest", "F", "df1", "df2", 2),
                       ("p", "fixed", "p_F", 3), ("F, STI lags (df)", "ftest", "F_sti", "df1_sti", "df2_sti", 2),
                       ("p (STI)", "fixed", "p_F_sti", 3), ("BG p", "fixed", "bg_p", 3)],
        (2, "forecast"): [reg, *fc, ("RMSE benchmark", "fixed", "rmse_ols", 3), ("RMSE LASSO", "fixed", "rmse_lasso", 3),
                          ("Skill benchmark", "fixed", "skill_ols", 3), ("Skill LASSO", "fixed", "skill_lasso", 3)],
    }[(section, kind)]
    use = {a for c in cols for a in c[2:] if isinstance(a, str)}
    return NumTable(d[[c for c in d.columns if c in use]], cols)


def _and(items: list[str]) -> str:
    return items[0] if len(items) == 1 else ", ".join(items[:-1]) + " and " + items[-1]


def script_lines(lres: dict, section: int, measure: str) -> list[str]:
    """What is printed at the foot of a table. Section 1: the lags available to Section 2, region by region. Section 2:
    what the STI lags add, region by region."""
    sec = lres[f"section{section}"]
    F, C, gone = sec["fits"], sec["coefs"], sec["missing"]
    if section == 1:
        parts = []
        for r in lres["cfg"].regions:
            why = gone[(gone["measure"] == measure) & (gone["region"] == r)]["reason"]
            lags = [lag_name(k) for _, k in selected(sec, r, measure)]
            parts.append(f"{region_label(lres, r)}: " + (f"not estimated ({why.iat[0]})" if len(why) else
                                                         f"{_and(lags)} of {LOW[measure]}" if lags else "none"))
        return [SELECTED, *[p + "." for p in parts]]
    out = []
    for r in lres["cfg"].regions:
        head = region_label(lres, r)
        f = F[(F["measure"] == measure) & (F["region"] == r)] if len(F) else F
        if not len(f):
            why = gone[(gone["measure"] == measure) & (gone["region"] == r)]["reason"]
            out.append(f"{head}: not estimated ({why.iat[0] if len(why) else 'not run'}).")
            continue
        q = f.iloc[0]
        c = C[(C["measure"] == measure) & (C["region"] == r) & C["selected"].astype(bool)]
        kept = [f"{SHORT[t]} {lag_name(int(k))}" for t, k in c[["term", "lag"]].itertuples(index=False)]
        s = f"{head}: LASSO keeps " + (_and(kept) if kept else "no lag")
        s += " (no STI lag)" if len(kept) and not any(t != measure for t in c["term"]) else ""
        if np.isfinite(q["p_F_sti"]):
            s += (f"; in the regression benchmark the STI lags are {'' if q['p_F_sti'] < ALPHA else 'not '}jointly "
                  f"significant (p = {q['p_F_sti']:.3f})")
        if np.isfinite(q["skill_lasso"]):
            s += (f"; LASSO's rolling-origin error is {abs(q['skill_lasso']):.0%} "
                  f"{'smaller' if q['skill_lasso'] > 0 else 'larger'} than the last value's")
        out.append(s + ".")
    return out


def table_notes(lres: dict, section: int, kind: str, measure: str) -> list[str]:
    M, cfg = lres.get("imputations") or 0, lres["index_cfg"]
    half = "a lag is selected when at least half of the panels keep it"
    unit = (f"One observation per year: the regional index ({'population-weighted' if cfg.weighted else 'unweighted county'} "
            f"mean, base {cfg.base_year}). ")
    out = []
    if kind == "coef":
        out.append(unit + "LASSO: penalty chosen by AICc; 0.000 means the lag was dropped. OLS: the selected lags "
                   "refitted without shrinkage, standard errors in parentheses, no significance test because the same "
                   "years chose the lags. A dash: the lag was not selected, or the region was not run.")
    elif kind == "lasso":
        out.append(unit + "A dash: Section 1 did not select that lag in that region, or the region was not run; 0.000: "
                   "LASSO dropped it here.")
    elif kind == "ols":
        out.append(unit + "Every lag Section 1 selected enters, whatever LASSO keeps here.")
        out.append(STARS_NOTE + " The same years selected the lags, so the p-values are optimistic (Methods M11).")
    elif kind == "forecast":
        out.append("Rolling origin in calendar order: each test year is forecast by models fitted on earlier years only, "
                   + ("with the penalty and the lags chosen again each time." if section == 1 else
                      "with the Section 1 lags and the penalty chosen again each time.")
                   + " RMSE in index units. Naive: the last value observed. Skill = 1 − RMSE / RMSE naive, so above 0 "
                     "beats the naive forecast.")
    if M and section == 1 and measure not in HIV_MEASURES:         # only HIV counts are imputed
        if kind == "coef":
            out.append("No STI value is imputed, so every panel gives the same result and Kept is 0 or 100.")
        M = 0
    if M and kind in ("coef", "lasso", "ols"):
        out.append(f"Fitted on each of {M} imputed panels: " + {
            "coef": f"LASSO coefficients are averaged, OLS is pooled by Rubin's rules, and {half}.",
            "lasso": f"coefficients are averaged, and {half}.", "ols": "pooled by Rubin's rules."}[kind])
    if M and kind == "forecast":
        out.append(f"RMSE averaged over {M} imputed panels. The imputation model itself uses every year.")
    if kind == "tests":
        out.append("F, STI lags: every STI lag is 0 given the HIV lags" + (" (D1 statistic over panels)." if M else "."))
    if (section, kind) in ((1, "forecast"), (2, "tests")):
        out.append("BG p: Breusch-Godfrey test of first-order serial correlation in the OLS residuals"
                   + (", median over panels" if M else "") + "; below 0.05 the standard errors are in doubt.")
    N = lres[f"section{section}"]["notes"]
    N = N[N["measure"] == measure]
    seen = [f"{q.region}: {q.note}" for q in N.itertuples()
            if ("too few" in q.note) == (kind == "forecast") and kind in ("coef", "forecast", "lasso")]
    if seen:
        out.append("; ".join(seen) + ".")
    return out


def pdf_col_widths(nt: NumTable, total: float = 6.5) -> list[float]:
    """Column widths in inches for the PDF: coefficient cells wrap between 'est***' and '(se)'."""
    w = [0.8 if c[0] == "Region" else 0.28 if c[0] == "N" else 0.72 if c[1] in ("range", "ftest")
         else 0.68 if "benchmark" in c[0] else 0.62 if c[0] == "Penalty" else 0.5
         for c in nt.cols]
    k = total / sum(w)
    return [x * k for x in w] if k < 1 else w


def acf_note(lres: dict, measure: str, region: str) -> str:
    """What a region's ACF panel covers, or why it is empty."""
    if region not in lres["cfg"].regions:
        return "not run"
    A = lres["section1"]["acf"]
    d = A[(A["measure"] == measure) & (A["region"] == region)]
    return f"{int(d['first_year'].iat[0])}-{int(d['last_year'].iat[0])}" if len(d) else "too few years"


def acf_caption(lres: dict, measure: str) -> str:
    return (f"{LABEL[measure]} index: autocorrelation (ACF, left) and partial autocorrelation (PACF, right) by region. "
            "Shaded band: ±1.96/√n, where 95% of the bars of a series with no autocorrelation would fall. Longest run "
            "of consecutive observed years." + (" Under multiple imputation, the mean index over the panels."
                                                if lres.get("imputations") and measure in HIV_MEASURES else ""))
