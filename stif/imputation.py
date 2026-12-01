"""Multiple imputation of suppressed HIV counts, and Rubin's rules (Methods M2; DECISIONS D-44).

AtlasPlus publishes an HIV count only as 0 or >= 5, so a suppressed HIV county-year is interval-censored: 1 <= C <= 4.
In the default suppression mode ("impute") every suppressed HIV count of an assigned county is multiply imputed, every
estimate of the STI Index is computed on each completed panel, and the estimates are pooled by Rubin's rules.

Imputation model, one per region R and HIV measure h, fitted to all of the region's county-years 2008-2024 at once:

    C_it ~ NegBin2(mu_it, alpha),   Var C_it = mu_it + alpha mu_it^2
    log mu_it = log P_it + a_i + d_t + sum_s g_s w^s_itR
        P_it  AtlasPlus-implied population aged 13+ (offset)
        a_i   county effect: each county's own level
        d_t   year effect: the analysis model's year effects
        w^s   the region's chlamydia, gonorrhea and P&S syphilis indexes: the analysis model's regressors, so the
              imputation model contains every variable of every regression that uses these counts (congenial,
              Meng 1994)
    Published counts are observed; a suppressed count is known only to lie in {1, 2, 3, 4}. Suppression depends on the
    count only through that interval, so the data are coarsened at random and the rule is ignorable once the model
    conditions on the interval (Heitjan and Rubin 1991). Treated as plain missing data instead, it would be missing
    not at random, which is why excluding suppressed county-years biases small counties.

Negative binomial rather than Poisson: with these effects the large counties are overdispersed (California R3 HIV
diagnoses: Pearson dispersion 2.9, up to 7.6 in Kern); for the small means of suppressed cells NB2 is close to Poisson.

Draws by data augmentation (Tanner and Wong 1987), flat priors, normal-approximation parameter steps:
    alpha* = exp(log alpha_hat + se z)          profile ML of log alpha, refreshed every REFRESH iterations
    beta*  ~ N(beta_hat(alpha*), (Z'WZ)^-1)     W = mu / (1 + alpha* mu), IRLS at alpha*
    C*_it  ~ NegBin2(mu*_it, alpha*) truncated to {1, 2, 3, 4}, every suppressed county-year
After `burn` iterations every `thin`-th draw is one imputation. Counties with no positive and no suppressed value (all
published zeros) carry no information for the others and would push a_i to -infinity, so they are left out of the
fit; they have nothing to impute. A small design (fewer than three rows per parameter) uses a linear year trend in
place of year effects. A covariate missing for some county-years is filled with its mean plus a missingness
indicator; one missing everywhere (an undefined index, D-30) is dropped.

Rubin's rules with Barnard-Rubin degrees of freedom, for a scalar with complete-data estimates Q_m, variances U_m and
complete-data df nu_com (here CR2's Satterthwaite df):
    Qbar = mean Q_m, Ubar = mean U_m, B = var Q_m, T = Ubar + (1 + 1/M) B, lambda = (1 + 1/M) B / T
    nu = 1 / (1/nu_old + 1/nu_obs), nu_old = (M - 1) / lambda^2, nu_obs = nu_com (1 - lambda)
Barnard and Rubin's nu_obs also carries the factor (nu_com + 1)/(nu_com + 3), a small-sample correction derived for
residual df. nu_com here is a Satterthwaite approximation, often 2 to 10 with few counties, and the factor would cut
it by a third to a half even where nothing is imputed (lambda = 0). Without it, a design with no imputed county-year
gets exactly the published-data CR2 interval, and the df fall as the share of missing information rises.

# R: MASS::glm.nb(cases ~ factor(county) + factor(year) + w_chl + w_gon + w_syph + offset(log(pop13)));
#    k <- 1:4; p <- dnbinom(k, size = 1 / alpha, mu = mu); sample(k, 1, prob = p);
#    mice::pool.scalar(Q, U, n = Inf) for Qbar, T and lambda; the df as above (nu_obs without the small-sample factor).
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import optimize, special, stats

from . import watchdog
from .config import CENSOR_HI, CENSOR_LO, HIV_MEASURES, LABEL, MI_BURN, MI_REFRESH, MI_THIN, STIS

K = np.arange(CENSOR_LO, CENSOR_HI + 1)


# =====================================================================================================================
# Negative binomial (NB2) regression with an offset
# =====================================================================================================================
def nb_irls(y, Z, off, alpha, beta0=None, tol=1e-9, maxit=100):
    """NB2 regression with known alpha by IRLS (log link). Returns beta, (Z'WZ)^+ and mu.
    # R: glm(y ~ Z - 1 + offset(off), family = MASS::negative.binomial(1 / alpha))"""
    if beta0 is None:
        beta = np.linalg.lstsq(Z, np.log(np.maximum(y, 0.5)) - off, rcond=None)[0]
    else:
        beta = beta0.copy()
    for _ in range(maxit):
        eta = np.clip(Z @ beta + off, -30, 30)
        mu = np.exp(eta)
        w = mu / (1 + alpha * mu)
        z = eta - off + (y - mu) / mu
        sw = np.sqrt(w)
        new = np.linalg.lstsq(Z * sw[:, None], z * sw, rcond=None)[0]
        done = np.max(np.abs(new - beta)) < tol
        beta = new
        if done:
            break
    mu = np.exp(np.clip(Z @ beta + off, -30, 30))
    w = mu / (1 + alpha * mu)
    return beta, np.linalg.pinv(Z.T @ (w[:, None] * Z)), mu


def nb_loglik(y, mu, alpha) -> float:
    r = 1 / alpha
    return float(np.sum(special.gammaln(y + r) - special.gammaln(r) - special.gammaln(y + 1)
                        + r * np.log(r / (r + mu)) + y * np.log(mu / (r + mu))))


def nb_fit(y, Z, off, beta0=None):
    """Profile ML for log alpha. Returns beta, V, mu, alpha_hat, se(log alpha_hat)."""
    def negprof(la):
        _, _, mu = nb_irls(y, Z, off, np.exp(la), beta0)
        return -nb_loglik(y, mu, np.exp(la))

    la = optimize.minimize_scalar(negprof, bounds=(-12.0, 3.0), method="bounded", options={"xatol": 1e-5}).x
    h = 1e-3
    curv = (negprof(la + h) - 2 * negprof(la) + negprof(la - h)) / h ** 2
    b, V, mu = nb_irls(y, Z, off, np.exp(la), beta0)
    return b, V, mu, float(np.exp(la)), float(1 / np.sqrt(curv)) if curv > 1e-8 else 1.0


def draw_truncated_nb(mu, alpha, rng) -> np.ndarray:
    """One draw of C ~ NegBin2(mu, alpha) truncated to {1, ..., 4}, elementwise.
    # R: k <- 1:4; p <- dnbinom(k, size = 1 / alpha, mu = mu); sample(k, 1, prob = p)"""
    # log f(k) up to a constant in k: k log mu - log k! + sum_{j<k} log((r + j) / (r + mu)). Finite for every mu > 0
    # and alpha >= 0 (alpha = 0 is the Poisson limit). scipy's nbinom.logpmf rounds p = r / (r + mu) to exactly 1 once
    # mu alpha < ~1e-16, which makes every k in {1, ..., 4} -inf and the row NaN.
    mu = np.asarray(mu, float)[:, None]
    r = np.inf if alpha == 0 else 1 / alpha
    j = np.arange(K.max())
    cum = np.cumsum(np.log1p((j[None, :] - mu) / (r + mu)), axis=1)[:, K - 1]
    lp = K * np.log(mu) - special.gammaln(K + 1) + cum
    p = np.exp(lp - lp.max(axis=1, keepdims=True))
    p /= p.sum(axis=1, keepdims=True)
    u = rng.random(len(p))
    return K[np.minimum((u[:, None] > np.cumsum(p, axis=1)).sum(axis=1), len(K) - 1)]


def _mvn(b, V, rng):
    vals, vecs = np.linalg.eigh((V + V.T) / 2)
    return b + (vecs * np.sqrt(np.clip(vals, 0, None))) @ rng.standard_normal(len(b))


# =====================================================================================================================
# One region and HIV measure
# =====================================================================================================================
def model_frame(ci: pd.DataFrame, region: str, hiv: str) -> pd.DataFrame:
    """The region's county-years for one HIV measure with counts, status, 13+ population and the three STI indexes."""
    h = ci[(ci["region"] == region) & (ci["disease"] == hiv) & ci["year"].between(2008, 2024)]
    h = h[h["obs_status"].astype(str).isin(["positive", "zero", "suppressed"])]
    d = h[["fips", "county", "year", "cases", "rate", "obs_status", "population"]].copy()
    d["obs_status"] = d["obs_status"].astype(str)
    pub = d["obs_status"] != "suppressed"
    fill = pub & d["cases"].isna() & d["rate"].notna()
    d.loc[fill, "cases"] = np.round(d.loc[fill, "rate"] * d.loc[fill, "population"] / 1e5)
    d = d[(d["population"] > 0) & (d["cases"].notna() | ~pub)]
    x = ci[(ci["region"] == region) & ci["disease"].isin(STIS)].pivot_table(index=["fips", "year"], columns="disease",
                                                                            values="w")
    for s in STIS:
        d[f"x_{s}"] = [x[s].get((f, y), np.nan) if s in x else np.nan for f, y in zip(d["fips"], d["year"])]
    return d.sort_values(["fips", "year"]).reset_index(drop=True)


def _design(d: pd.DataFrame) -> tuple[np.ndarray, list[str], dict]:
    info = {"year_terms": "year effects", "dropped": [], "indicators": []}
    cols, names = [], []
    C = pd.get_dummies(d["fips"]).astype(float)
    cols.append(C.to_numpy())
    names += [f"a_{c}" for c in C.columns]
    for s in STIS:
        v = d[f"x_{s}"].to_numpy(float)
        if not np.isfinite(v).any():
            info["dropped"].append(s)
            continue
        miss = ~np.isfinite(v)
        mean, sd = np.nanmean(v), np.nanstd(v)
        sd = sd if sd > 0 else 1.0
        cols.append(((np.where(miss, mean, v) - mean) / sd)[:, None])
        names.append(f"g_{s}")
        info[f"sd_{s}"] = sd
        if miss.any():
            cols.append(miss.astype(float)[:, None])
            names.append(f"m_{s}")
            info["indicators"].append(s)
    n_year = d["year"].nunique()
    k = sum(c.shape[1] for c in cols)
    if len(d) >= 3 * (k + n_year - 1):
        Y = pd.get_dummies(d["year"], drop_first=True).astype(float)
        cols.append(Y.to_numpy())
        names += [f"d_{c}" for c in Y.columns]
    else:
        t = d["year"].to_numpy(float)
        cols.append(((t - t.mean()) / max(t.std(), 1.0))[:, None])
        names.append("trend")
        info["year_terms"] = "linear trend"
    return np.column_stack(cols), names, info


def impute_frame(d: pd.DataFrame, M: int, rng: np.random.Generator, burn: int = MI_BURN, thin: int = MI_THIN,
                 label: str = "imputation model"):
    """Data augmentation for one region x HIV measure. Returns draws (M x n_suppressed, int) in the order of the
    suppressed rows of d, and a diagnostics dict. `label` names the frame in the progress line (watchdog only)."""
    s_all = (d["obs_status"] == "suppressed").to_numpy()
    informative = d.groupby("fips")["obs_status"].transform(lambda v: (v != "zero").any()).to_numpy()
    f = d[informative].reset_index(drop=True)
    s = (f["obs_status"] == "suppressed").to_numpy()
    Z, names, info = _design(f)
    off = np.log(f["population"].to_numpy(float))
    y = f["cases"].to_numpy(float).copy()
    y[s] = 2.0
    out = np.empty((M, s.sum()), dtype=int)
    g_draws = {n: [] for n in names if n.startswith("g_")}
    al = []
    b_hat, alpha_hat, se_la = None, 1.0, 1.0
    n_it = burn + M * thin
    for it in range(n_it):
        watchdog.beat(f"multiple imputation: {label}, iteration {it + 1} of {n_it}")
        if it % MI_REFRESH == 0:
            b_hat, _, _, alpha_hat, se_la = nb_fit(y, Z, off, b_hat)
        a_star = float(np.exp(np.log(alpha_hat) + se_la * rng.standard_normal()))
        b2, V2, _ = nb_irls(y, Z, off, a_star, b_hat)
        b_star = _mvn(b2, V2, rng)
        mu = np.exp(np.clip(Z[s] @ b_star + off[s], -30, 30))
        y[s] = draw_truncated_nb(mu, a_star, rng)
        if it >= burn and (it - burn) % thin == thin - 1:
            m = (it - burn) // thin
            out[m] = y[s]
            al.append(a_star)
            for j, n in enumerate(names):
                if n in g_draws:
                    g_draws[n].append(b_star[j] / info[f"sd_{n[2:]}"])
    assert s.sum() == s_all.sum(), "every suppressed county-year belongs to an informative county"
    share = np.bincount(out.ravel(), minlength=CENSOR_HI + 1)[CENSOR_LO:] / max(out.size, 1)
    diag = {"rows": int(len(d)), "rows_fit": int(len(f)), "counties": int(d["fips"].nunique()),
            "counties_fit": int(f["fips"].nunique()), "n_suppressed": int(s.sum()),
            "mean_imputed": float(out.mean()) if out.size else np.nan,
            "share_1_2_3_4": [float(v) for v in share], "alpha": float(np.median(al)),
            "year_terms": info["year_terms"], "dropped": info["dropped"], "indicators": info["indicators"]}
    for n, v in g_draws.items():
        diag[f"{n}_median"], diag[f"{n}_lo"], diag[f"{n}_hi"] = (float(np.median(v)), float(np.quantile(v, .025)),
                                                                 float(np.quantile(v, .975)))
    return out, diag


def impute_state(cfg, ci: pd.DataFrame, M: int, rng: np.random.Generator):
    """All regions and both HIV measures (ci: the county index of the published data, for counts, status, the 13+
    population and the STI indexes). Returns (draws: DataFrame fips, disease, year, m0..m{M-1};
    diagnostics: one row per region x HIV measure)."""
    rows, diags = [], []
    for r in cfg.regions:
        for hiv in HIV_MEASURES:
            d = model_frame(ci, r, hiv)
            n_sup = int((d["obs_status"] == "suppressed").sum())
            base = {"region": r, "hiv": hiv, "n_suppressed": n_sup}
            if n_sup == 0:
                diags.append({**base, "rows": len(d), "counties": int(d["fips"].nunique())})
                continue
            draws, diag = impute_frame(d, M, rng, label=f"imputation model {r}, {LABEL[hiv]}")
            diags.append({**base, **diag})
            sup = d[d["obs_status"] == "suppressed"]
            block = pd.DataFrame(draws.T, columns=[f"m{m}" for m in range(M)])
            block.insert(0, "year", sup["year"].to_numpy())
            block.insert(0, "disease", hiv)
            block.insert(0, "fips", sup["fips"].to_numpy())
            rows.append(block)
    cols = ["fips", "disease", "year"] + [f"m{m}" for m in range(M)]
    draws = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame(columns=cols)
    return draws, pd.DataFrame(diags)


def complete(rates: pd.DataFrame, draws: pd.DataFrame, m: int) -> pd.DataFrame:
    """Rates with the m-th imputation in place of every imputed suppressed HIV count (rate = C / P_13+ x 10^5)."""
    out = rates.copy()
    out["is_imputed"] = False
    if draws.empty:
        return out
    key = pd.MultiIndex.from_frame(out[["fips", "disease", "year"]])
    dk = pd.MultiIndex.from_frame(draws[["fips", "disease", "year"]])
    pos = key.get_indexer(dk)
    assert (pos >= 0).all()
    out.iloc[pos, out.columns.get_loc("rate")] = (draws[f"m{m}"].to_numpy(float)
                                                  / out["population"].to_numpy(float)[pos] * 1e5)
    out.iloc[pos, out.columns.get_loc("is_imputed")] = True
    return out


# =====================================================================================================================
# Rubin's rules
# =====================================================================================================================
def rubin(Q, U, nu_com, level: float = 0.95) -> dict:
    """Pooled estimate, total SE, Barnard-Rubin df, CI, p (H0: 0), lambda and Monte Carlo SE for one scalar."""
    Q, U = np.asarray(Q, float), np.asarray(U, float)
    M = len(Q)
    qbar = float(Q.mean())
    if M < 2 or not np.isfinite(U).all() or not np.isfinite(nu_com):
        return {"est": qbar, "se": np.nan, "df": np.nan, "ci_l": np.nan, "ci_u": np.nan, "p": np.nan,
                "lambda": np.nan, "mc_se": float(Q.std(ddof=1) / np.sqrt(M)) if M > 1 else np.nan}
    ubar, B = float(U.mean()), float(Q.var(ddof=1))
    T = ubar + (1 + 1 / M) * B
    lam = (1 + 1 / M) * B / T if T > 0 else 0.0
    nu_old = np.inf if lam == 0 else (M - 1) / lam ** 2
    nu_obs = nu_com * (1 - lam)
    nu = 1 / (1 / nu_old + 1 / nu_obs) if nu_obs > 0 else np.nan
    se = np.sqrt(T)
    crit = stats.t.ppf(0.5 + level / 2, nu)
    return {"est": qbar, "se": float(se), "df": float(nu), "ci_l": qbar - crit * se, "ci_u": qbar + crit * se,
            "p": float(2 * stats.t.sf(abs(qbar) / se, nu)) if se > 0 else np.nan, "lambda": float(lam),
            "mc_se": float(np.sqrt(B / M))}


def mixture_interval(Q, U, nu_com, level: float = 0.95) -> tuple[float, float]:
    """Interval from the mixture over imputations of Q_m + sqrt(U_m) t_{nu_com}: what Rubin's T and the
    Barnard-Rubin t approximate. For a single imputed county-year, where lambda is near 1 and that t has under one
    degree of freedom.
    # R: uniroot(function(z) mean(pt((z - Q) / sqrt(U), nu)) - p, range(Q) + c(-1, 1) * 50 * max(sqrt(U)))"""
    Q, s = np.asarray(Q, float), np.sqrt(np.asarray(U, float))
    F = lambda z, p: stats.t.cdf((z - Q) / s, nu_com).mean() - p
    lo, hi = Q.min() - 50 * s.max(), Q.max() + 50 * s.max()
    a = (1 - level) / 2
    return optimize.brentq(F, lo, hi, args=(a,)), optimize.brentq(F, lo, hi, args=(1 - a,))
