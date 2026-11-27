"""Panel regression of a county HIV index on its STI index with year fixed effects, and with county and year fixed
effects (two-way, D-60): OLS/WLS point estimates, CR2 cluster-robust inference with Satterthwaite degrees of freedom,
and the restricted wild cluster bootstrap-t with Webb six-point weights (closed form), plus the placebo test that
chooses between them. Every function takes `county_fe`: False is the paper's year-effects model, True adds county
effects (the two-way model); the only change is the residual maker that absorbs the fixed effects.

Port of Paper STI Index R/STI_regressions_v2.r, generalised to analytic (population) weights. With unit weights every
function reproduces the R script: OLS quantities and CR2 exactly (clubSandwich), WCB up to simulation error (different
random streams). tests/test_reproduction.py checks the California v2 results against the R outputs.

Weighted case (docs/METHODS.md section I.4): with weights pi_i the WLS slope is the OLS slope of sqrt(pi)-scaled,
weighted-year-demeaned data; CR2 is computed in that transformed space; the bootstrap closed form carries pi_i into
the cluster scores. Every formula reduces to the unweighted one when pi = 1.

# R: lm(y ~ x + factor(year), weights = w); clubSandwich::coef_test(vcov = "CR2", test = "Satterthwaite");
#    the WCB is the closed form in STI_regressions_v2.r (wcb_setup / wcb_draws / wcb_p / wcb_bound).
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import optimize, stats

from . import watchdog

WEBB = np.array([-np.sqrt(1.5), -1.0, -np.sqrt(0.5), np.sqrt(0.5), 1.0, np.sqrt(1.5)])
MIN_CLUSTERS = 3          # cluster-robust inference needs at least three counties (D-31)


def _w(d: pd.DataFrame) -> np.ndarray:
    return d["w"].to_numpy(dtype=float) if "w" in d else np.ones(len(d))


def demean(m: np.ndarray, groups: np.ndarray, w: np.ndarray) -> np.ndarray:
    """Weighted within-group demeaning: m - (sum_g w m / sum_g w)[g]. Columns of a 2-D m are demeaned separately.
    # R: m - (rowsum(w * m, f) / rowsum(w, f))[f, ]"""
    m = np.asarray(m, dtype=float)
    flat = m.ndim == 1
    m2 = m[:, None] if flat else m
    codes, uniq = pd.factorize(groups)
    sw = np.bincount(codes, weights=w)
    num = np.zeros((len(uniq), m2.shape[1]))
    np.add.at(num, codes, w[:, None] * m2)
    out = m2 - (num / sw[:, None])[codes]
    return out[:, 0] if flat else out


def twoway_resid(m: np.ndarray, groups: np.ndarray, years: np.ndarray, w: np.ndarray) -> np.ndarray:
    """M_D m: the residual of the weighted least-squares fit of m on county and year dummies, exact for unbalanced
    panels (D-60). By Frisch-Waugh-Lovell: absorb the counties by within-county demeaning, then remove the fit on the
    county-demeaned year dummies Z~: M_D m = m~ - Z~ (Z~' W Z~)^+ Z~' W m~, with ~ the weighted county demeaning.
    Columns of a 2-D m are residualised separately.
    # R: resid(lm(m ~ factor(county) + factor(year), weights = w))"""
    m = np.asarray(m, dtype=float)
    flat = m.ndim == 1
    m2 = demean(m[:, None] if flat else m, groups, w)
    codes = pd.factorize(years, sort=True)[0]
    T = int(codes.max()) + 1 if len(codes) else 0
    if T > 1:
        Z = np.zeros((len(codes), T - 1))
        rows = np.nonzero(codes > 0)[0]
        Z[rows, codes[rows] - 1] = 1.0                       # year dummies, the first year dropped
        Zt = demean(Z, groups, w)
        gamma = np.linalg.pinv(Zt.T @ (w[:, None] * Zt)) @ (Zt.T @ (w[:, None] * m2))
        m2 = m2 - Zt @ gamma
    return m2[:, 0] if flat else m2


def absorb(d: pd.DataFrame, county_fe: bool = False):
    """The residual maker of the model: year effects (weighted within-year demeaning), or county and year effects."""
    w, yr = _w(d), d["year"].to_numpy()
    if county_fe:
        g = d["geography"].to_numpy()
        return lambda m: twoway_resid(m, g, yr, w)
    return lambda m: demean(m, yr, w)


def ols_summary(d: pd.DataFrame, county_fe: bool = False) -> dict:
    """Slope, partial R² (within), full R², classical SE and p for y ~ x + year FE, or with county_fe y ~ x + county FE
    + year FE (two-way, D-60); plain y ~ x for one county either way."""
    w = _w(d)
    x, y, yr = d["x"].to_numpy(float), d["y"].to_numpy(float), d["year"].to_numpy()
    G = d["geography"].nunique()
    n = len(d)
    if G > 1:
        M = absorb(d, county_fe)
        xt, yt = M(x), M(y)
        p = 1 + len(np.unique(yr)) + (G - 1 if county_fe else 0)
    else:
        mx, my = np.average(x, weights=w), np.average(y, weights=w)
        xt, yt = x - mx, y - my
        p = 2
    D = np.sum(w * xt * xt)
    if county_fe and (n - p < 1 or not D > 1e-12 * max(np.sum(w * (x - np.average(x, weights=w)) ** 2), 1e-300)):
        # no residual degrees of freedom (saturated: as many county and year effects as county-years), or no
        # variation in x left after the fixed effects (an STI index constant within every county): no estimate
        return {"n": n, "counties": G, "slope": np.nan, "r2_partial": np.nan, "r2_full": np.nan, "se_ols": np.nan,
                "p_ols": np.nan}
    b = np.sum(w * xt * yt) / D
    e = yt - b * xt
    ssr = np.sum(w * e * e)
    sst = np.sum(w * (y - np.average(y, weights=w)) ** 2)
    sigma2 = ssr / max(n - p, 1)
    se = np.sqrt(sigma2 / D)
    pval = 2 * stats.t.sf(abs(b / se), max(n - p, 1)) if se > 0 else np.nan
    r2p = np.sum(w * xt * yt) ** 2 / (D * np.sum(w * yt * yt)) if np.sum(w * yt * yt) > 0 else np.nan
    return {"n": n, "counties": G, "slope": b, "r2_partial": r2p, "r2_full": 1 - ssr / sst if sst > 0 else np.nan,
            "se_ols": se, "p_ols": pval}


# ---------------------------------------------------------------------------------------------------------------------
# CR2 (Bell and McCaffrey 2002; Pustejovsky and Tipton 2018), Satterthwaite degrees of freedom
# ---------------------------------------------------------------------------------------------------------------------
def _inv_sqrt_psd(A: np.ndarray, tol: float = 1e-10) -> np.ndarray:
    vals, vecs = np.linalg.eigh((A + A.T) / 2)
    inv = np.where(vals > tol, 1.0 / np.sqrt(np.clip(vals, tol, None)), 0.0)
    return (vecs * inv) @ vecs.T


def cr2_inference(d: pd.DataFrame, level: float = 0.95, county_fe: bool = False) -> dict:
    """CR2 SE, Satterthwaite df, p and CI for the slope on x in y ~ x + factor(year) (weights in column w), or with
    county_fe in y ~ x + factor(year) + factor(county) (D-60). The county dummies are nested in the county clusters,
    so I - X_g M X_g' is singular (its own dummy's direction has eigenvalue 0) and A_g is the symmetric square root of
    its Moore-Penrose inverse (Pustejovsky and Tipton 2018), as _inv_sqrt_psd computes; clubSandwich does the same.

    With X the full design (x, intercept, year dummies) after sqrt(w) scaling, M = (X'X)^-1, residuals e and
    A_g = (I - X_g M X_g')^(-1/2), the variance is V = sum_g (p_g' e_g)^2 with p_g = A_g X_g M c. The Satterthwaite
    df is (tr Q)^2 / ||Q||_F^2 with Q_gh = 1[g = h] p_g'p_g - r_g' M r_h and r_g = X_g' p_g (METHODS I.5).
    Undefined (NaN) with fewer than three counties: with two counties and year effects the demeaned data of one county
    mirror the other's, so their scores are equal; the normal equations make them sum to zero; so both are zero and the
    cluster-robust variance is identically zero (D-31).
    """
    if d["geography"].nunique() < MIN_CLUSTERS:
        return {"se": np.nan, "df": np.nan, "p": np.nan, "ci_l": np.nan, "ci_u": np.nan}
    w = _w(d)
    sw = np.sqrt(w)
    if county_fe:                                     # x collinear with the dummies: the slope is not identified
        x = d["x"].to_numpy(float)
        xt = absorb(d, True)(x)
        if not np.sum(w * xt * xt) > 1e-12 * max(np.sum(w * (x - np.average(x, weights=w)) ** 2), 1e-300):
            return {"se": np.nan, "df": np.nan, "p": np.nan, "ci_l": np.nan, "ci_u": np.nan}
    yrs = pd.Categorical(d["year"])
    dummies = pd.get_dummies(yrs, drop_first=True).to_numpy(dtype=float)
    if county_fe:
        dummies = np.column_stack([dummies, pd.get_dummies(pd.Categorical(d["geography"]),
                                                           drop_first=True).to_numpy(dtype=float)])
    X = np.column_stack([d["x"].to_numpy(float), np.ones(len(d)), dummies]) * sw[:, None]
    y = d["y"].to_numpy(float) * sw
    M = np.linalg.pinv(X.T @ X)
    beta = M @ X.T @ y
    e = y - X @ beta
    c = np.zeros(X.shape[1])
    c[0] = 1.0
    Mc = M @ c
    cl = pd.factorize(d["geography"])[0]
    G = cl.max() + 1
    P, R, V = [], np.zeros((X.shape[1], G)), 0.0
    for g in range(G):
        idx = np.nonzero(cl == g)[0]
        Xg = X[idx]
        A = _inv_sqrt_psd(np.eye(len(idx)) - Xg @ M @ Xg.T)
        pg = A @ (Xg @ Mc)
        V += float(pg @ e[idx]) ** 2
        P.append(pg)
        R[:, g] = Xg.T @ pg
    Q = -R.T @ M @ R
    Q[np.diag_indices(G)] += np.array([pg @ pg for pg in P])
    df = np.trace(Q) ** 2 / np.sum(Q * Q)
    se = np.sqrt(V)
    if county_fe and not (se > 0 and np.isfinite(df)):     # no within variation left (year-effects path untouched)
        return {"se": np.nan, "df": np.nan, "p": np.nan, "ci_l": np.nan, "ci_u": np.nan}
    tval = beta[0] / se
    crit = stats.t.ppf(0.5 + level / 2, df)
    return {"se": se, "df": df, "p": 2 * stats.t.sf(abs(tval), df), "ci_l": beta[0] - crit * se,
            "ci_u": beta[0] + crit * se}


def cr2_design(X: np.ndarray, y: np.ndarray, w: np.ndarray, clusters, level: float = 0.95) -> dict:
    """WLS of y on the columns of X (no column added) with CR2 standard errors and Satterthwaite df for every
    coefficient, clustered by `clusters` (D-53: the pooled county-year OLS; cr2_inference is this with X = [x, 1, year
    dummies] and only the first coefficient, which a test checks).

    After sqrt(w) scaling, M = (X'X)^+, e the residuals, A_g = (I - X_g M X_g')^(-1/2) and, for coefficient k with
    unit vector c_k, p_gk = A_g X_g M c_k: V_k = sum_g (p_gk' e_g)^2 and df_k = (tr Q_k)^2 / ||Q_k||_F^2 with
    Q_k,gh = 1[g = h] p_gk'p_gk - r_gk' M r_hk, r_gk = X_g' p_gk (Bell and McCaffrey 2002; Pustejovsky and Tipton
    2018). Also the classical WLS variance s^2 M, s^2 = e'e / (n - p). CR2 is NaN with fewer than MIN_CLUSTERS
    clusters (D-31).
    # R: fit <- lm(y ~ X - 1, weights = w); clubSandwich::coef_test(fit, vcov = "CR2", cluster = clusters,
    #    test = "Satterthwaite")"""
    X = np.asarray(X, float)
    w = np.asarray(w, float)
    sw = np.sqrt(w)
    Xs, ys = X * sw[:, None], np.asarray(y, float) * sw
    n, K = Xs.shape
    M = np.linalg.pinv(Xs.T @ Xs)
    beta = M @ Xs.T @ ys
    e = ys - Xs @ beta
    ssr = float(e @ e)
    se_ols = np.sqrt(np.diag(ssr / max(n - K, 1) * M))
    out = {"beta": beta, "se_ols": se_ols, "df_ols": float(max(n - K, 1)), "ssr": ssr,
           "se": np.full(K, np.nan), "df": np.full(K, np.nan), "p": np.full(K, np.nan),
           "ci_l": np.full(K, np.nan), "ci_u": np.full(K, np.nan)}
    cl = pd.factorize(pd.Series(clusters).to_numpy())[0]
    G = int(cl.max()) + 1 if len(cl) else 0
    if G < MIN_CLUSTERS:
        return out
    PG, RG = [], []
    for g in range(G):
        idx = np.nonzero(cl == g)[0]
        Xg = Xs[idx]
        Pg = _inv_sqrt_psd(np.eye(len(idx)) - Xg @ M @ Xg.T) @ (Xg @ M)        # columns: p_gk for every k
        PG.append((idx, Pg))
        RG.append(Xg.T @ Pg)                                                      # columns: r_gk
    for k in range(K):
        V = sum(float(Pg[:, k] @ e[idx]) ** 2 for idx, Pg in PG)
        R = np.column_stack([r[:, k] for r in RG])
        Q = -R.T @ M @ R
        Q[np.diag_indices(G)] += np.array([Pg[:, k] @ Pg[:, k] for _, Pg in PG])
        df = float(np.trace(Q) ** 2 / np.sum(Q * Q)) if np.sum(Q * Q) > 0 else np.nan
        se = np.sqrt(V)
        out["se"][k], out["df"][k] = se, df
        if se > 0 and np.isfinite(df):
            crit = stats.t.ppf(0.5 + level / 2, df)
            out["p"][k] = 2 * stats.t.sf(abs(beta[k] / se), df)
            out["ci_l"][k], out["ci_u"][k] = beta[k] - crit * se, beta[k] + crit * se
    return out


# ---------------------------------------------------------------------------------------------------------------------
# Wild cluster restricted bootstrap-t (closed form)
# ---------------------------------------------------------------------------------------------------------------------
def webb_weights(B: int, G: int, rng: np.random.Generator) -> np.ndarray:
    return rng.choice(WEBB, size=(B, G))


def wcb_setup(d: pd.DataFrame, county_fe: bool = False) -> dict:
    """Pieces of the closed form that do not depend on the null value beta0.

    x_t, y_t: x and y with the fixed effects absorbed (weighted year demeaning; with county_fe the two-way residual
    maker M_D, D-60); D = sum w x_t^2; b = sum w x_t y_t / D; A_y, A_x (G x G):
    A[h, g] = sum_{i in h} w_i x_t,i * M_D(z * 1[cluster = g])_i for z = y_t, x_t, so that the restricted
    residuals u_r = y_t - beta0 x_t give A = A_y - beta0 A_x; cc[h] = sum_{i in h} w x_t^2; se0 = CR0 cluster SE.
    The bootstrap outcome beta0 x + u_r * v_g is re-absorbed with M_D before the slope is refitted, so the closed form
    holds for any residual maker; with county effects M_D(u_r * v) is not u_r * v, which A carries.
    """
    w = _w(d)
    cl = pd.factorize(d["geography"])[0]
    G = cl.max() + 1
    resid = absorb(d, county_fe)
    x_t = resid(d["x"].to_numpy(float))
    y_t = resid(d["y"].to_numpy(float))
    D = np.sum(w * x_t * x_t)
    b = np.sum(w * x_t * y_t) / D
    scores = np.bincount(cl, weights=w * x_t * (y_t - b * x_t), minlength=G)

    def a_matrix(z):
        U = np.zeros((len(z), G))
        U[np.arange(len(z)), cl] = z
        Ud = resid(U)
        A = np.zeros((G, G))
        np.add.at(A, cl, (w * x_t)[:, None] * Ud)
        return A

    return {"cl": cl, "G": G, "D": D, "b": b, "A_y": a_matrix(y_t), "A_x": a_matrix(x_t),
            "cc": np.bincount(cl, weights=w * x_t * x_t, minlength=G), "se0": np.sqrt(np.sum(scores ** 2)) / D}


def wcb_tstats(st: dict, beta0: float, V: np.ndarray) -> np.ndarray:
    """Bootstrap t-statistics for H0: beta = beta0 (R: wcb_draws)."""
    A = st["A_y"] - beta0 * st["A_x"]
    beta = (V @ A.sum(axis=0)) / st["D"]
    scores = V @ A.T - np.outer(beta, st["cc"])
    return beta / np.sqrt(np.sum(scores ** 2, axis=1) / st["D"] ** 2)


def wcb_p(st: dict, beta0: float, V: np.ndarray) -> float:
    t_obs = (st["b"] - beta0) / st["se0"]
    t = wcb_tstats(st, beta0, V)
    t = t[np.isfinite(t)]
    return float(np.mean(np.abs(t) >= abs(t_obs)))


def wcb_bound(st: dict, V: np.ndarray, direction: int) -> float:
    """95% CI bound by test inversion: expand until p < 0.05, then solve p(b) = 0.05 (R: wcb_bound)."""
    inner, step = st["b"], 2 * st["se0"]
    outer = st["b"] + direction * step
    for _ in range(12):
        if wcb_p(st, outer, V) < 0.05:
            break
        inner, step = outer, step * 2
        outer = st["b"] + direction * step
    if wcb_p(st, outer, V) >= 0.05:
        return direction * np.inf
    lo, hi = sorted((inner, outer))
    try:
        return optimize.brentq(lambda bb: wcb_p(st, bb, V) - 0.05, lo, hi, xtol=st["se0"] / 100)
    except ValueError:
        return outer


def wcb_inference(d: pd.DataFrame, B: int, rng: np.random.Generator, county_fe: bool = False) -> dict:
    na = {"p": np.nan, "ci_l": np.nan, "ci_u": np.nan, "se_cluster": np.nan, "draws": np.nan}
    G = d["geography"].nunique()
    if G < 2:
        return na
    if G < MIN_CLUSTERS:                     # undefined (see cr2_inference); the draws are still taken so the
        webb_weights(B, G, rng)              # random stream, and every other cell's bootstrap, is unchanged (D-31)
        return na
    st = wcb_setup(d, county_fe)
    x = d["x"].to_numpy(float)
    ss = np.sum(_w(d) * (x - np.average(x, weights=_w(d))) ** 2)
    if county_fe and not st["D"] > 1e-12 * max(ss, 1e-300):   # no within variation left; draws kept for the stream
        webb_weights(B, st["G"], rng)
        return na
    V = webb_weights(B, st["G"], rng)
    return {"p": wcb_p(st, 0.0, V), "ci_l": wcb_bound(st, V, -1), "ci_u": wcb_bound(st, V, 1),
            "se_cluster": st["se0"], "draws": B}


# ---------------------------------------------------------------------------------------------------------------------
# Placebo: shuffle whole county HIV series within the region; any rejection is a false positive
# ---------------------------------------------------------------------------------------------------------------------
def placebo(panel: pd.DataFrame, reps: int, B: int, rng: np.random.Generator) -> dict:
    """Share of shuffled datasets each method rejects at 5% (R: placebo_design). panel: geography, year, y, x, [w]."""
    Y = panel.pivot(index="geography", columns="year", values="y")
    X = panel.pivot(index="geography", columns="year", values="x").reindex(index=Y.index, columns=Y.columns)
    Wt = (panel.pivot(index="geography", columns="year", values="w").reindex(index=Y.index, columns=Y.columns)
          if "w" in panel else None)
    counties, yrs = Y.index.to_numpy(), Y.columns.to_numpy()
    long_x = X.to_numpy().ravel(order="F")
    long_g = np.tile(counties, len(yrs))
    long_t = np.repeat(yrs, len(counties))
    long_w = Wt.to_numpy().ravel(order="F") if Wt is not None else np.ones_like(long_x)
    Ym = Y.to_numpy()
    p_cr2, p_wcb = [], []
    for _ in range(reps):
        watchdog.beat()
        long_y = Ym[rng.permutation(len(counties))].ravel(order="F")
        keep = ~np.isnan(long_y) & ~np.isnan(long_x)
        dd = pd.DataFrame({"geography": long_g[keep], "year": long_t[keep], "y": long_y[keep], "x": long_x[keep],
                           "w": long_w[keep]})
        if dd["geography"].nunique() < 2:
            continue
        if dd["geography"].nunique() < MIN_CLUSTERS:          # undefined; draws taken to keep the stream (D-31)
            webb_weights(B, dd["geography"].nunique(), rng)
            continue
        p_cr2.append(cr2_inference(dd)["p"])
        st = wcb_setup(dd)
        p_wcb.append(wcb_p(st, 0.0, webb_weights(B, st["G"], rng)))
    p_cr2, p_wcb = np.array(p_cr2), np.array(p_wcb)
    return {"placebo_draws": len(p_wcb), "rej_cr2": float(np.nanmean(p_cr2 < 0.05)),
            "rej_wcb": float(np.nanmean(p_wcb < 0.05))}
