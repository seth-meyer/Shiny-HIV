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

Draws by data augmentation (Tanner and Wong 1987), flat priors on beta and on log alpha over [-12, 3] (D-76):
    log alpha* ~ p(log alpha | C)               on a grid (griddy Gibbs, Ritter and Tanner 1992) from the Cox-Reid
                                                adjusted profile likelihood l(beta_hat(a), a) - 1/2 log det Z'W(a)Z,
                                                Laplace's approximation (expected information) of the
                                                likelihood integrated over beta;
                                                refreshed every REFRESH iterations
    beta*  ~ N(beta_hat(alpha*), (Z'WZ)^-1)     W = mu / (1 + alpha* mu), IRLS at alpha*; drawn with the symmetric
                                                square root of the covariance
    C*_it  ~ NegBin2(mu*_it, alpha*) truncated to {1, 2, 3, 4}, every suppressed county-year
After `burn` iterations every `thin`-th draw is one imputation.

Until D-76 the dispersion step was the normal approximation alpha* = exp(log alpha_hat + se z) at the profile ML, and
beta* used the eigenvector factor Q diag(sqrt lambda). Where a region's counts are close to Poisson (California R1 HIV
diagnoses), log alpha_hat sat on the optimiser's lower bound, the likelihood is flat there and the curvature-based se
was noise (0.5 to 15): alpha* spread over 30 orders of magnitude, the IRLS weights collapsed and mu reached the e^30
clip. The grid draw follows the likelihood itself, so alpha* stays where the data put it, and needs no optimiser or
curvature, the two steps that differed between computers at the bound. The eigenvector factor depends on the signs
LAPACK gives the eigenvectors, which differ between Apple Accelerate and OpenBLAS; the symmetric square root does not,
so the same seed gives the same imputations on any computer. Counties with no positive and no suppressed value (all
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
#    the grid draw of log alpha: see log_alpha_density and draw_on_grid;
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
# The dispersion's grid (D-76): a flat prior on log alpha over LOG_ALPHA_RANGE (the bounds of the profile ML before);
# GRID_COARSE nodes (a step of 1) over the whole range locate the posterior mass, GRID_FINE nodes cover the coarse
# nodes within GRID_DROP log units of the maximum (a relative density of e^-25) and one step either side. The coarse
# pass only locates, so its IRLS stops at COARSE_MAXIT iterations (near alpha = 20 the scoring converges slowly, where
# the CA regions have no posterior mass); the fine pass runs to convergence.
LOG_ALPHA_RANGE = (-12.0, 3.0)
GRID_COARSE, GRID_FINE, GRID_DROP = 16, 41, 25.0
COARSE_MAXIT, GRID_TOL = 25, 1e-7


# =====================================================================================================================
# Negative binomial (NB2) regression with an offset
# =====================================================================================================================
def nb_irls(y, Z, off, alpha, beta0=None, tol=1e-9, maxit=100, cov=True):
    """NB2 regression with known alpha by IRLS (log link). Returns beta, (Z'WZ)^+ (None if not cov) and mu.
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
    if not cov:
        return beta, None, mu
    w = mu / (1 + alpha * mu)
    return beta, np.linalg.pinv(Z.T @ (w[:, None] * Z)), mu


def nb_loglik(y, mu, alpha) -> float:
    r = 1 / alpha
    return float(np.sum(special.gammaln(y + r) - special.gammaln(r) - special.gammaln(y + 1)
                        + r * np.log(r / (r + mu)) + y * np.log(mu / (r + mu))))


def nb_fit(y, Z, off, beta0=None):
    """Profile ML for log alpha. Returns beta, V, mu, alpha_hat, se(log alpha_hat). The sampler's dispersion step
    before D-76; kept as the ML fit (tests, diagnostics).
    # R: MASS::glm.nb(y ~ Z - 1 + offset(off)); 1 / fit$theta; fit$SE.theta / fit$theta for se(log alpha_hat)"""
    def negprof(la):
        _, _, mu = nb_irls(y, Z, off, np.exp(la), beta0)
        return -nb_loglik(y, mu, np.exp(la))

    la = optimize.minimize_scalar(negprof, bounds=(-12.0, 3.0), method="bounded", options={"xatol": 1e-5}).x
    h = 1e-3
    curv = (negprof(la + h) - 2 * negprof(la) + negprof(la - h)) / h ** 2
    b, V, mu = nb_irls(y, Z, off, np.exp(la), beta0)
    return b, V, mu, float(np.exp(la)), float(1 / np.sqrt(curv)) if curv > 1e-8 else 1.0


def nb_log_marginal(y, Z, off, log_alpha: float, beta0=None, rank: int | None = None, tol: float = GRID_TOL,
                    maxit: int = 100):
    """Cox-Reid adjusted profile log likelihood of a = log alpha, and beta_hat(alpha):
        l_CR(a) = l(beta_hat(a), a) - 1/2 log det(Z'W(a)Z),   W = mu / (1 + alpha mu)
    With a flat prior on beta, the likelihood integrated over beta is, by Laplace's method,
        int L(beta, a) d beta = L(beta_hat(a), a) (2 pi)^(p/2) det(Z'W(a)Z)^(-1/2) (1 + O(1/n)),
    with the observed information in place of Z'WZ. Z'WZ is the expected (Fisher) information; for NB2 the log link
    is not canonical, so the observed information differs from it by sum z z' alpha mu (y - mu) / (1 + alpha mu)^2,
    a term of mean zero. With the expected information this is Cox and Reid's form, and exp(l_CR) is, up to a
    constant, the approximate p(a | C) under flat priors: the density the grid draws from (D-76).
    The determinant term is also Cox and Reid's (1987) adjustment for the county and year effects, which makes the
    profile ML of alpha too small. A rank-deficient design (an indicator equal to a county's dummy) uses the
    pseudo-determinant over its `rank` non-zero eigenvalues. An IRLS tolerance of 1e-7 is ample: l is stationary in
    beta at beta_hat, so an error d in beta moves l by O(d^2).
    # R: f <- glm(y ~ Z - 1 + offset(off), family = MASS::negative.binomial(1 / exp(a)));
    #    ev <- eigen(crossprod(Z * sqrt(f$weights)), symmetric = TRUE, only.values = TRUE)$values
    #    as.numeric(logLik(f)) - 0.5 * sum(log(ev[seq_len(rank)]))"""
    alpha = float(np.exp(log_alpha))
    b, _, mu = nb_irls(y, Z, off, alpha, beta0, tol=tol, maxit=maxit, cov=False)
    w = mu / (1 + alpha * mu)
    ev = np.linalg.eigvalsh(Z.T @ (w[:, None] * Z))
    ev = ev[len(ev) - (Z.shape[1] if rank is None else rank):]
    return nb_loglik(y, mu, alpha) - 0.5 * float(np.sum(np.log(ev))), b


def log_alpha_density(y, Z, off, beta0=None, rank: int | None = None):
    """The posterior of log alpha on a grid (D-76). GRID_COARSE nodes over LOG_ALPHA_RANGE find where the mass is
    (IRLS capped at COARSE_MAXIT iterations); GRID_FINE nodes then span the coarse nodes within GRID_DROP of the
    maximum and one coarse step either side.
    Returns the fine nodes g, l_CR(g) minus its maximum, and beta_hat at each node (rows). Each node's IRLS starts
    from the previous node's beta_hat, the first from beta0.
    # R: g0 <- seq(-12, 3, length.out = 16); l0 <- sapply(g0, l_cr); k <- range(which(l0 >= max(l0) - 25));
    #    g <- seq(g0[max(k[1] - 1, 1)], g0[min(k[2] + 1, 16)], length.out = 41); l <- sapply(g, l_cr) - max(...)"""
    def nodes(g, b, maxit=100):
        ls, bs = [], []
        for a in g:
            v, b = nb_log_marginal(y, Z, off, a, b, rank, maxit=maxit)
            ls.append(v)
            bs.append(b)
        return np.array(ls), np.array(bs)

    g0 = np.linspace(*LOG_ALPHA_RANGE, GRID_COARSE)
    l0, B0 = nodes(g0, beta0, COARSE_MAXIT)
    keep = np.flatnonzero(l0 >= l0.max() - GRID_DROP)
    i, j = max(keep[0] - 1, 0), min(keep[-1] + 1, GRID_COARSE - 1)
    g = np.linspace(g0[i], g0[j], GRID_FINE)
    lg, B = nodes(g, B0[i])
    return g, lg - lg.max(), B


def _log_expm1_ratio(x: np.ndarray) -> np.ndarray:
    """log((e^x - 1) / x), elementwise, without overflow or cancellation (x / 2 near 0)."""
    x = np.asarray(x, float)
    out = x / 2
    with np.errstate(all="ignore"):
        pos, neg = x >= 1e-8, x <= -1e-8
        out[pos] = x[pos] + np.log(-np.expm1(-x[pos])) - np.log(x[pos])
        out[neg] = np.log(-np.expm1(x[neg])) - np.log(-x[neg])
    return out


def draw_on_grid(g, lg, rng) -> float:
    """One draw from the density proportional to exp(l(x)), l the linear interpolation of the values lg at the nodes g
    (a piecewise exponential density): a segment by its mass, then the exact inverse CDF within it. On segment k,
    with x = l(g_k+1) - l(g_k) and h its width,
        mass = e^l(g_k) h (e^x - 1) / x,   F(t) = (e^(x t) - 1) / (e^x - 1),   t = log(1 + v (e^x - 1)) / x
    for a uniform v and t the fraction of the segment (t = v as x -> 0).
    # R: h <- diff(g); x <- diff(l); m <- exp(head(l, -1)) * h * ifelse(abs(x) < 1e-8, 1, expm1(x) / x)
    #    k <- findInterval(runif(1) * sum(m), cumsum(m)) + 1; v <- runif(1)
    #    g[k] + h[k] * if (abs(x[k]) < 1e-8) v else log1p(v * expm1(x[k])) / x[k]"""
    g, lg = np.asarray(g, float), np.asarray(lg, float)
    h, x = np.diff(g), np.diff(lg)
    lm = lg[:-1] + np.log(h) + _log_expm1_ratio(x)
    c = np.cumsum(np.exp(lm - lm.max()))
    k = min(int(np.searchsorted(c, rng.random() * c[-1], side="right")), len(h) - 1)
    v, xk = rng.random(), float(x[k])
    if abs(xk) < 1e-8:
        t = v
    elif xk > 0:                                   # the same root, written so that e^x cannot overflow
        t = 1 + np.log(v + (1 - v) * np.exp(-xk)) / xk
    else:
        t = np.log1p(v * np.expm1(xk)) / xk
    return float(g[k] + h[k] * min(max(t, 0.0), 1.0))


def truncated_nb_logweights(mu, alpha) -> np.ndarray:
    """log P(C = k), k = 1, ..., 4, up to a constant in k, for C ~ NegBin2(mu, alpha); one row per mu.
        log f(k) = sum_{j=1}^{k-1} log(r + j) - log k! + k [log mu - log(r + mu)],   r = 1 / alpha
    (the terms that do not depend on k, r log(r / (r + mu)) and the j = 0 term log r, dropped). Finite for every
    mu > 0 and every alpha in [0, inf]: alpha = 0 is the Poisson limit, k log mu - log k!; alpha = inf (r = 0) the
    logarithmic-series limit, -log k. Before D-76 the weights were written with log1p((j - mu) / (r + mu)), which is
    log1p(-1) = -inf once r / mu < 1e-16 (alpha* = 4e9, mu = 1e13 on a Mac): the row was NaN and drawn as 1.
    # R: k <- 1:4; dnbinom(k, size = 1 / alpha, mu = mu, log = TRUE)"""
    mu = np.asarray(mu, float)[:, None]
    if alpha == 0:
        return K * np.log(mu) - special.gammaln(K + 1)
    r = 1 / alpha
    lr = np.concatenate([[0.0], np.cumsum(np.log(r + np.arange(1, K.max())))])[K - 1]
    return lr - special.gammaln(K + 1) + K * (np.log(mu) - np.log(r + mu))


def draw_truncated_nb(mu, alpha, rng) -> np.ndarray:
    """One draw of C ~ NegBin2(mu, alpha) truncated to {1, ..., 4}, elementwise.
    # R: k <- 1:4; p <- dnbinom(k, size = 1 / alpha, mu = mu); sample(k, 1, prob = p)"""
    lp = truncated_nb_logweights(mu, alpha)
    p = np.exp(lp - lp.max(axis=1, keepdims=True))
    p /= p.sum(axis=1, keepdims=True)
    u = rng.random(len(p))
    return K[np.minimum((u[:, None] > np.cumsum(p, axis=1)).sum(axis=1), len(K) - 1)]


def _mvn(b, V, rng):
    """b + V^(1/2) z, z ~ N(0, I), with the symmetric square root V^(1/2) = Q diag(sqrt lambda) Q' (eigenvalues below 0
    from rounding set to 0). Q diag(sqrt lambda) alone (before D-76) is also a square root, but which one depends on
    the signs LAPACK gives the eigenvectors (Apple Accelerate and OpenBLAS differ) and on the basis it picks within
    nearly equal eigenvalues; the symmetric root is unique and continuous in V, so the draw is the same on any
    computer.
    # R: e <- eigen(V, symmetric = TRUE); b + e$vectors %*% (sqrt(pmax(e$values, 0)) * crossprod(e$vectors, z))"""
    vals, vecs = np.linalg.eigh((V + V.T) / 2)
    z = rng.standard_normal(len(b))
    return b + vecs @ (np.sqrt(np.clip(vals, 0, None)) * (vecs.T @ z))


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
    rank = int(np.linalg.matrix_rank(Z))
    b_hat = None
    n_it = burn + M * thin
    for it in range(n_it):
        watchdog.beat(f"multiple imputation: {label}, iteration {it + 1} of {n_it}")
        if it % MI_REFRESH == 0:
            g, lg, B = log_alpha_density(y, Z, off, b_hat, rank)
            b_hat = B[int(np.argmax(lg))]
        la_star = draw_on_grid(g, lg, rng)
        a_star = float(np.exp(la_star))
        b2, V2, _ = nb_irls(y, Z, off, a_star, B[int(np.argmin(np.abs(g - la_star)))])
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
