#@@HEADER@@
"""
Reproduces the county forecast report: the design matrix (own lags, STI covariates, centred interactions, lagged
neighbouring-county rates), the rolling-origin back-test of Ridge, LASSO and elastic net against the naive
last-value forecast, the size-conditional prediction intervals, the model comparison for the selected county with
the preferred model, the basket totals, the coefficients, Moran's I and local Moran clusters, the specification
comparison (when the report included it) and the report's figures.

Inputs : the parquet files in DATA_DIR (parquet_data/ inside this script's folder or beside it).
Outputs: CSV tables and PNG figures in OUT_DIR.
Needs  : Python >= 3.10, pandas, numpy, scipy, pyarrow, scikit-learn, matplotlib.

The year folds of the cross-validation are written out explicitly (the rule scikit-learn's GroupKFold uses), so the
results do not depend on the scikit-learn version. Moran's I permutations use numpy's default_rng with the app's
seeds, so every number matches the app.
"""
import hashlib
import itertools
import json
import os
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

# ---------------------------------------------------------------------------------------------------------------------
# 0. Configuration (written by Shiny-HIV from the report's configuration record; edit to explore other choices)
# ---------------------------------------------------------------------------------------------------------------------
#@@CONFIG@@

HERE = Path(__file__).resolve().parent
DATA_DIR = Path(os.environ.get("STIF_DATA_DIR") or next(
    (p for p in (HERE / "parquet_data", HERE.parent / "parquet_data") if p.is_dir()), HERE.parent / "parquet_data"))
OUT_DIR = Path(os.environ.get("STIF_OUT_DIR", HERE / f"output_forecast_{CONFIG['state']}_python"))
K = CONFIG["constants"]
HIV = ["hiv_diagnoses", "hiv_prevalence"]
SHORT = {"hiv_diagnoses": "HIV", "hiv_prevalence": "HIV prevalence", "chlamydia": "Chlamydia",
         "gonorrhea": "Gonorrhea", "syphilis": "Syphilis"}
MODEL_ORDER = ["Ridge", "LASSO", "Elastic net"]
NAIVE = K["naive"]
EARTH_KM = 6371.0088


def feature_name(disease, lag):
    return f"{SHORT.get(disease, disease)} t-{lag}"


def wfeature_name(disease, lag):
    return f"W·{SHORT.get(disease, disease)} t-{lag}"


# ---------------------------------------------------------------------------------------------------------------------
# 1. Data
# ---------------------------------------------------------------------------------------------------------------------
def check_inputs():
    for rel, md5 in CONFIG["data_md5"].items():
        p = DATA_DIR / rel
        if not p.exists():
            sys.exit(f"Missing {p}. Unzip parquet_data.zip beside this script's folder or set STIF_DATA_DIR.")
        if hashlib.md5(p.read_bytes()).hexdigest() != md5:
            print(f"WARNING: {rel} differs from the file the report used (md5); results may differ.")


def load():
    """National panel with denominators and the suppression mode: rate_used = published rate, or k / pop13 x 1e5 for a
    suppressed HIV cell when the mode includes bounds."""
    panel = pd.read_parquet(DATA_DIR / "atlas" / "atlas_county_panel.parquet")
    pop = pd.read_parquet(DATA_DIR / "population" / "county_population.parquet")
    for c in ("state", "fips", "county", "disease", "obs_status"):
        panel[c] = panel[c].astype(str)
    panel["year"] = panel["year"].astype(int)
    panel["cases"] = panel["cases"].astype(float)
    panel["rate"] = panel["rate"].astype(float)
    den = (pop[pop["source"].isin(["atlas_total", "atlas_13plus"])]
           .pivot_table(index=["fips", "year"], columns="source", values="population").reset_index()
           .rename(columns={"atlas_total": "pop_total", "atlas_13plus": "pop13"}))
    df = panel.merge(den, on=["fips", "year"], how="left")
    df["population"] = np.where(df["disease"].isin(HIV), df["pop13"], df["pop_total"])
    df["rate_used"], df["is_bound"] = df["rate"], False
    if CONFIG["mode"] != "exclude":
        m = (df["obs_status"] == "suppressed") & df["disease"].isin(HIV) & df["rate"].isna()
        val = CONFIG["suppression_cases"] / df["pop13"] * 1e5
        ok = m & val.notna() & (df["pop13"] > 0)
        df.loc[ok, "rate_used"], df.loc[ok, "is_bound"] = val[ok], True
    info = pd.read_parquet(DATA_DIR / "geo" / "county_info.parquet").drop_duplicates("fips").set_index("fips")
    adj = pd.read_parquet(DATA_DIR / "geo" / "adjacency.parquet")
    return df, info, adj


# ---------------------------------------------------------------------------------------------------------------------
# 2. Neighbours and spatial lags
# ---------------------------------------------------------------------------------------------------------------------
def haversine(lon1, lat1, lon2, lat2):
    lon1, lat1, lon2, lat2 = map(np.radians, (lon1, lat1, lon2, lat2))
    a = np.sin((lat2 - lat1) / 2) ** 2 + np.cos(lat1) * np.cos(lat2) * np.sin((lon2 - lon1) / 2) ** 2
    return 2 * EARTH_KM * np.arcsin(np.sqrt(np.clip(a, 0, 1)))


def edges(focal, info, adj, spec):
    """Directed edges (fips, nbr, w): contiguity (Census adjacency, w = 1), k nearest centroids (w = 1) or every
    centroid within the band (w = 1 / distance); neighbours in other states allowed when cross_state."""
    kind = spec["weights"]
    if kind == "queen":
        e = adj[adj["fips"].isin(set(focal))][["fips", "nbr"]].assign(w=1.0)
    else:
        cand = info if spec["cross_state"] else info[info["state"].isin({info.at[f, "state"] for f in focal
                                                                       if f in info.index})]
        foc = [f for f in focal if f in info.index]
        d = haversine(info.loc[foc, "lon"].to_numpy()[:, None], info.loc[foc, "lat"].to_numpy()[:, None],
                      cand["lon"].to_numpy()[None, :], cand["lat"].to_numpy()[None, :])
        cf = cand.index.to_numpy()
        rows = []
        for i, f in enumerate(foc):
            di = d[i].copy()
            di[cf == f] = np.inf
            if kind == "knn":
                rows += [(f, cf[j], 1.0) for j in np.argpartition(di, spec["k"])[:spec["k"]]]
            else:
                rows += [(f, cf[j], 1.0 / max(di[j], 1.0)) for j in np.where(di <= spec["band_km"])[0]]
        e = pd.DataFrame(rows, columns=["fips", "nbr", "w"])
    if not spec["cross_state"]:
        st = info["state"]
        e = e[e["fips"].map(st) == e["nbr"].map(st)]
    return e.reset_index(drop=True)


def spatial_lag(values, e):
    """W x_t = sum_j w_ij x_jt / sum_j w_ij over the neighbours j observed that year."""
    v = values[["fips", "year", "value"]].dropna(subset=["value"]).rename(columns={"fips": "nbr", "value": "x"})
    m = e.merge(v, on="nbr", how="inner")
    m["wx"] = m["w"] * m["x"]
    g = m.groupby(["fips", "year"])
    return pd.DataFrame({"wlag": g["wx"].sum() / g["w"].sum()}).reset_index()


def weight_matrix(fips, e):
    idx = {f: i for i, f in enumerate(fips)}
    W = np.zeros((len(fips), len(fips)))
    sub = e[e["fips"].isin(idx) & e["nbr"].isin(idx)]
    if len(sub):
        W[sub["fips"].map(idx).to_numpy(dtype=int), sub["nbr"].map(idx).to_numpy(dtype=int)] = sub["w"].to_numpy()
    rs = W.sum(axis=1, keepdims=True)
    return np.divide(W, rs, out=np.zeros_like(W), where=rs > 0)


def morans_i(z, W, permutations, seed):
    """I = (n / S0) z'Wz / z'z (z centred, isolated units dropped), permutation pseudo p-value, normal z-score."""
    z = np.asarray(z, dtype=float)
    keep = (W.sum(axis=1) > 0) & np.isfinite(z)
    z, W = z[keep], W[np.ix_(keep, keep)]
    rs = W.sum(axis=1, keepdims=True)
    W = np.divide(W, rs, out=np.zeros_like(W), where=rs > 0)
    n = len(z)
    if n < 4 or np.allclose(z, z.mean()):
        return {"I": np.nan, "EI": np.nan, "p_sim": np.nan, "z_norm": np.nan, "n": n}
    zc = z - z.mean()
    S0 = W.sum()
    stat = lambda v: (n / S0) * (v @ W @ v) / (v @ v)        # noqa: E731
    I = stat(zc)
    rng = np.random.default_rng(seed)
    sims = np.array([stat(rng.permutation(zc)) for _ in range(permutations)])
    larger = int((sims >= I).sum())
    larger = min(larger, permutations - larger)
    EI = -1.0 / (n - 1)
    S1 = 0.5 * ((W + W.T) ** 2).sum()
    S2 = ((W.sum(axis=1) + W.sum(axis=0)) ** 2).sum()
    VI = (n * n * S1 - n * S2 + 3 * S0 * S0) / ((n * n - 1) * S0 * S0) - EI ** 2
    return {"I": float(I), "EI": EI, "p_sim": (larger + 1) / (permutations + 1),
            "z_norm": float((I - EI) / np.sqrt(VI)) if VI > 0 else np.nan, "n": n}


def local_morans(z, W, permutations, seed=0, alpha=0.05):
    """I_i = (z_i / m2) sum_j w_ij z_j with conditional-permutation pseudo p-values; quadrants HH, LL, LH, HL."""
    z = np.asarray(z, dtype=float)
    n = len(z)
    zc = z - np.nanmean(z)
    m2 = np.nansum(zc ** 2) / n
    rs = W.sum(axis=1, keepdims=True)
    Wr = np.divide(W, rs, out=np.zeros_like(W), where=rs > 0)
    lag = Wr @ zc
    Ii = zc * lag / m2
    rng = np.random.default_rng(seed)
    p = np.full(n, np.nan)
    for i in range(n):
        nb = np.nonzero(Wr[i])[0]
        if len(nb) == 0:
            continue
        others = np.delete(np.arange(n), i)
        draws = np.array([rng.choice(others, size=len(nb), replace=False) for _ in range(permutations)])
        sims = zc[i] * (zc[draws] * Wr[i, nb][None, :]).sum(axis=1) / m2
        larger = int((sims >= Ii[i]).sum())
        larger = min(larger, permutations - larger)
        p[i] = (larger + 1) / (permutations + 1)
    quad = np.where(zc > 0, np.where(lag > 0, "HH", "HL"), np.where(lag > 0, "LH", "LL")).astype(object)
    quad[np.isnan(p)] = "no neighbours"
    sig = np.where(np.isnan(p), "no neighbours", np.where(p < alpha, quad, "n.s."))
    return pd.DataFrame({"Ii": Ii, "lag": lag, "p_sim": p, "quadrant": quad, "cluster": sig})


# ---------------------------------------------------------------------------------------------------------------------
# 3. Design matrix: one row per county x year; y = log(1 + rate)
# ---------------------------------------------------------------------------------------------------------------------
def county_size(df, fips, target):
    """County size for the interval bins: median over the measures sharing the target's denominator of
    cases / rate x 1e5, carried forward and back within the county."""
    group = HIV if target.startswith("hiv") else ["chlamydia", "gonorrhea", "syphilis"]
    d = df[df["fips"].isin(fips) & df["disease"].isin(group)]
    ok = (d["rate"] > 0) & d["cases"].notna()
    imp = pd.Series(np.where(ok, d["cases"] / d["rate"] * 1e5, np.nan), index=d.index)
    s = imp.groupby([d["fips"], d["year"]]).median().sort_index()
    s.index.names = ["fips", "year"]
    return s.groupby(level="fips").ffill().groupby(level="fips").bfill()


def design_matrix(df, info, adj, fips, spec):
    keys = [spec["target"], *[c for c in spec["covariates"] if c != spec["target"]]]
    d = df[df["disease"].isin(keys) & df["fips"].isin(fips)]
    rates = d.set_index(["fips", "year", "disease"])["rate_used"].unstack("disease")
    bound = d.set_index(["fips", "year", "disease"])["is_bound"].unstack("disease")
    y0, y1 = int(d["year"].min()), int(d["year"].max())
    full = pd.MultiIndex.from_product([sorted(d["fips"].unique()), range(y0, y1 + 2)], names=["fips", "year"])
    logr = np.log1p(rates.reindex(full))
    bound = bound.reindex(full).astype(float).fillna(0.0) > 0
    g = logr.groupby(level="fips")
    cols = {feature_name(spec["target"], k): g[spec["target"]].shift(k) for k in range(1, spec["lags"] + 1)}
    for c in spec["covariates"]:
        if c in logr.columns and c != spec["target"]:
            for k in range(1, spec["cross_lags"] + 1):
                cols[feature_name(c, k)] = g[c].shift(k)
    if spec["spatial"]:
        e = edges(sorted(d["fips"].unique()), info, adj, spec)
        nat = df[df["disease"].isin(keys)][["fips", "year", "disease", "rate_used"]].copy()
        nat["value"] = np.log1p(nat["rate_used"])
        diseases = ([spec["target"]] if "own" in spec["spatial"] else []) + (
            [c for c in spec["covariates"] if c != spec["target"]] if "cov" in spec["spatial"] else [])
        for dis in diseases:
            wl = spatial_lag(nat[nat["disease"] == dis], e).set_index(["fips", "year"])["wlag"].reindex(full)
            gw = wl.groupby(level="fips")
            for k in range(1, (spec["spatial_lags"] if dis == spec["target"] else 1) + 1):
                cols[wfeature_name(dis, k)] = gw.shift(k)
    if spec["mode"] != "exclude" and spec["target"] in bound.columns:
        cols[f"{SHORT[spec['target']]} t-1 is a bound"] = (
            bound[spec["target"]].groupby(level="fips").shift(1).fillna(False).astype(float))
    X = pd.DataFrame(cols)
    y = logr[spec["target"]]
    popcol = county_size(df, fips, spec["target"]).reindex(full)
    popcol = popcol.groupby(level="fips").ffill().groupby(level="fips").bfill()
    size = np.log(popcol.groupby(level="fips").shift(1))
    return X, y, size


def interaction_pairs(spec, columns):
    own1 = feature_name(spec["target"], 1)
    covs = [feature_name(c, 1) for c in spec["covariates"] if c != spec["target"]]
    pairs = []
    if "own_x_cov" in spec["interactions"]:
        pairs += [(own1, c) for c in covs]
    if "cov_x_cov" in spec["interactions"]:
        pairs += list(itertools.combinations(covs, 2))
    if "own_x_wown" in spec["interactions"]:
        pairs.append((own1, wfeature_name(spec["target"], 1)))
    return [(a, b) for a, b in pairs if a in columns and b in columns]


# ---------------------------------------------------------------------------------------------------------------------
# 4. Pipeline: median imputation + missing indicators -> centred interactions -> standardisation -> penalised model
# ---------------------------------------------------------------------------------------------------------------------
from sklearn.base import BaseEstimator, TransformerMixin           # noqa: E402
from sklearn.impute import SimpleImputer                           # noqa: E402
from sklearn.linear_model import ElasticNet, ElasticNetCV, Lasso, LassoCV, Ridge   # noqa: E402
from sklearn.pipeline import Pipeline                              # noqa: E402
from sklearn.preprocessing import StandardScaler                   # noqa: E402


class Prep(BaseEstimator, TransformerMixin):
    """Median imputation with missing indicators, then each interaction = (a - mean a)(b - mean b) on the imputed
    training columns."""

    def __init__(self, pairs=()):
        self.pairs = pairs

    def fit(self, X, y=None):
        self.imp_ = SimpleImputer(strategy="median", add_indicator=True).set_output(transform="pandas")
        Z = self.imp_.fit_transform(X)
        self.cols_ = list(Z.columns)
        self.pairs_ = [(a, b) for a, b in self.pairs if a in self.cols_ and b in self.cols_]
        self.means_ = {c: float(Z[c].mean()) for pair in self.pairs_ for c in pair}
        return self

    def transform(self, X):
        Z = self.imp_.transform(X)
        for a, b in self.pairs_:
            Z[f"{a} × {b}"] = (Z[a] - self.means_[a]) * (Z[b] - self.means_[b])
        return Z

    def get_feature_names_out(self, input_features=None):
        return np.array(self.cols_ + [f"{a} × {b}" for a, b in self.pairs_], dtype=object)


def pipeline(estimator, pairs):
    return Pipeline([("prep", Prep(pairs)), ("scale", StandardScaler()), ("model", estimator)])


def year_folds(years):
    """Year-blocked folds, as scikit-learn's GroupKFold assigns them: years sorted by row count (largest first, ties
    to the later year), each placed in the fold with the fewest rows so far."""
    n_splits = min(K["cv_folds"], len(np.unique(years)))
    uniq, gidx = np.unique(years, return_inverse=True)
    counts = np.bincount(gidx)
    order = np.argsort(counts, kind="stable")[::-1]
    fold_rows, g2f = np.zeros(n_splits), np.zeros(len(uniq), dtype=int)
    for gi in order:
        f = int(np.argmin(fold_rows))
        fold_rows[f] += counts[gi]
        g2f[gi] = f
    fold = g2f[gidx]
    return [(np.where(fold != f)[0], np.where(fold == f)[0]) for f in range(n_splits)]


def ridge_alpha_by_cv(Xs, y, folds, alphas):
    """Closed-form ridge path by SVD per fold; mean fold R^2 (squared error when a fold has one row); first best."""
    score = np.zeros(len(alphas))
    use_sse = any(len(te) < 2 for _, te in folds)
    for tr, te in folds:
        xm, ym = Xs[tr].mean(axis=0), y[tr].mean()
        U, s, Vt = np.linalg.svd(Xs[tr] - xm, full_matrices=False)
        coef = ((s[None, :] / (s[None, :] ** 2 + alphas[:, None])) * (U.T @ (y[tr] - ym))[None, :]) @ Vt
        pred = (Xs[te] - xm) @ coef.T + ym
        sse = ((pred - y[te][:, None]) ** 2).sum(axis=0)
        score += -sse if use_sse else 1 - sse / ((y[te] - y[te].mean()) ** 2).sum()
    return float(alphas[int(np.argmax(score))])


def size_quantiles(res, size_tr, size_te):
    """Interval offsets: quantiles of out-of-fold residuals within county-size quartiles (pooled if too few rows)."""
    q = [(1 - K["interval"]) / 2, 1 - (1 - K["interval"]) / 2]
    pooled = np.quantile(res, q)
    lo, hi = np.full(len(size_te), pooled[0]), np.full(len(size_te), pooled[1])
    ok = ~np.isnan(size_tr)
    if ok.sum() < K["size_bins"] * K["min_bin_rows"]:
        return lo, hi
    edges_ = np.quantile(size_tr[ok], np.linspace(0, 1, K["size_bins"] + 1)[1:-1])
    bin_tr = np.where(ok, np.digitize(size_tr, edges_), -1)
    bin_te = np.where(np.isnan(size_te), -1, np.digitize(np.nan_to_num(size_te), edges_))
    for b in range(K["size_bins"]):
        r = res[bin_tr == b]
        if len(r) >= K["min_bin_rows"]:
            lo[bin_te == b], hi[bin_te == b] = np.quantile(r, q)
    return lo, hi


def clean_feature(name):
    return name.replace("missingindicator_", "") + " suppressed/missing" if name.startswith("missingindicator_") \
        else name


def cross_val_predict(make, X, y, folds):
    oof = np.full(len(y), np.nan)
    for tr, te in folds:
        oof[te] = make().fit(X.iloc[tr], y.iloc[tr]).predict(X.iloc[te])
    return oof


# ---------------------------------------------------------------------------------------------------------------------
# 5. Rolling-origin back-test: refit for every forecast year T on years before T
# ---------------------------------------------------------------------------------------------------------------------
def run_backtest(df, info, adj, fips, spec, models):
    models = [m for m in MODEL_ORDER if m in models]
    X, y, size = design_matrix(df, info, adj, fips, spec)
    pairs = interaction_pairs(spec, list(X.columns))
    years = X.index.get_level_values("year").to_numpy()
    ty = df.loc[(df["disease"] == spec["target"]) & df["fips"].isin(fips) & df["rate_used"].notna(), "year"]
    first_target, last_year = int(ty.min()) + spec["lags"], int(ty.max())
    own = [feature_name(spec["target"], k) for k in range(1, spec["lags"] + 1)]
    size, obs = size.to_numpy(), y.notna().to_numpy()
    preds, fits, coefs = [], [], []
    for T in range(first_target + K["min_train_years"], last_year + 2):
        train = (years >= first_target) & (years < T) & obs
        if len(np.unique(years[train])) < 2:
            continue
        Xtr, ytr, Xte = X[train], y[train], X[years == T]
        idx = Xte.index
        size_tr, size_te = size[train], size[years == T]
        folds = year_folds(years[train])

        def record(model, pred_log, lo_q, hi_q):
            preds.append(pd.DataFrame({"model": model, "fips": idx.get_level_values("fips"), "year": T,
                                       "pred_log": pred_log, "lo_log": pred_log + lo_q, "hi_log": pred_log + hi_q}))

        last_tr = Xtr[own].bfill(axis=1).iloc[:, 0]          # naive: the most recent observed own value
        last_te = Xte[own].bfill(axis=1).iloc[:, 0]
        resid = (ytr - last_tr).to_numpy()
        has = ~np.isnan(resid)
        record(NAIVE, last_te.to_numpy(), *size_quantiles(resid[has], size_tr[has], size_te))
        fits.append({"model": NAIVE, "year": T, "alpha": np.nan, "l1_ratio": np.nan, "n_train": int(has.sum()),
                     "n_nonzero": 1, "cv_rmse": float(np.sqrt(np.mean(resid[has] ** 2))), "r2": np.nan})
        for name in models:
            if name == "Ridge":
                Xs = pipeline(Ridge(), pairs)[:-1].fit_transform(Xtr)
                alpha, l1 = ridge_alpha_by_cv(np.asarray(Xs), ytr.to_numpy(), folds, np.array(K["ridge_alphas"])), 0.0
                pipe = pipeline(Ridge(alpha=alpha), pairs).fit(Xtr, ytr)
                make = lambda a=alpha: pipeline(Ridge(alpha=a), pairs)            # noqa: E731
            elif name == "LASSO":
                pipe = pipeline(LassoCV(alphas=np.array(K["sparse_alphas"]), cv=folds, max_iter=50_000),
                                pairs).fit(Xtr, ytr)
                alpha, l1 = float(pipe[-1].alpha_), 1.0
                make = lambda a=alpha: pipeline(Lasso(alpha=a, max_iter=50_000), pairs)   # noqa: E731
            else:
                pipe = pipeline(ElasticNetCV(l1_ratio=list(K["l1_ratios"]), alphas=np.array(K["sparse_alphas"]),
                                             cv=folds, max_iter=50_000), pairs).fit(Xtr, ytr)
                alpha, l1 = float(pipe[-1].alpha_), float(pipe[-1].l1_ratio_)
                make = lambda a=alpha, r=l1: pipeline(ElasticNet(alpha=a, l1_ratio=r, max_iter=50_000), pairs)  # noqa
            res = ytr.to_numpy() - cross_val_predict(make, Xtr, ytr, folds)
            record(name, pipe.predict(Xte), *size_quantiles(res, size_tr, size_te))
            coef = np.ravel(pipe[-1].coef_)
            fits.append({"model": name, "year": T, "alpha": alpha, "l1_ratio": l1, "n_train": int(len(ytr)),
                         "n_nonzero": int(np.sum(np.abs(coef) > 1e-10)), "cv_rmse": float(np.sqrt(np.mean(res ** 2))),
                         "r2": float(pipe.score(Xtr, ytr))})
            coefs.append(pd.DataFrame({"model": name, "year": T, "feature": [clean_feature(n) for n in
                                                                             pipe[:-1].get_feature_names_out()],
                                       "coef": coef}))
    p = pd.concat(preds, ignore_index=True)
    for c in ("pred", "lo", "hi"):
        p[c] = np.clip(np.expm1(p[f"{c}_log"]), 0, None)
    return {"preds": p, "fits": pd.DataFrame(fits),
            "coefs": pd.concat(coefs, ignore_index=True) if coefs else pd.DataFrame(),
            "first_forecast": int(p["year"].min()), "n_features": X.shape[1] + len(pairs)}


# ---------------------------------------------------------------------------------------------------------------------
# 6. Scoring, model choice, basket totals, specification comparison
# ---------------------------------------------------------------------------------------------------------------------
def actuals(df, fips, target):
    d = df[(df["disease"] == target) & df["fips"].isin(fips)]
    return d[["fips", "county", "year", "rate", "rate_used", "is_bound", "cases", "population", "obs_status"]].copy()


def backtest_errors(preds, actual):
    """Forecasts joined to published actuals, on the county-years every model forecast."""
    a = actual.loc[actual["rate"].notna(), ["fips", "year", "rate"]]
    out = preds[preds["pred_log"].notna()].merge(a, on=["fips", "year"], how="inner")
    out = out[out.groupby(["fips", "year"])["model"].transform("nunique") == preds["model"].nunique()]
    out["err_log"] = out["pred_log"] - np.log1p(out["rate"])
    out["abs_err"] = (out["pred"] - out["rate"]).abs()
    out["covered"] = (out["rate"] >= out["lo"]) & (out["rate"] <= out["hi"])
    return out


def rmse(e):
    return e.groupby("model")["err_log"].apply(lambda s: float(np.sqrt(np.mean(s ** 2))))


def model_comparison(bt, actual, county, year_t, models):
    """Per model (and the naive benchmark): the year_t + 1 forecast and interval, the year_t forecast, county and pool
    back-test errors through year_t, and the fit that makes the year_t + 1 forecast. Preferred model: lowest county
    back-test RMSE (pool if fewer than 3 county years), ties within 2% to the model with fewer non-zero coefficients."""
    preds, fits = bt["preds"], bt["fits"]
    models = [m for m in MODEL_ORDER if m in models]
    err_all = backtest_errors(preds[preds["year"] <= year_t], actual)
    ce = err_all[err_all["fips"] == county]
    fits_next = fits[fits["year"] == year_t + 1].set_index("model")
    use_county = ce["year"].nunique() >= K["min_county_backtest"]
    basis = rmse(ce if use_county else err_all)
    scores = basis.reindex(models)
    pick = ""
    if not scores.isna().all():
        tied = scores[scores <= scores.min() * (1 + K["tie_tolerance"])].index.tolist()
        pick = min(tied, key=lambda m: (fits_next["n_nonzero"].get(m, np.inf), scores[m]))
    pc = preds[preds["fips"] == county].set_index(["model", "year"])
    ca = actual[actual["fips"] == county].set_index("year")["rate"]
    rows = []
    for m in models + [NAIVE]:
        e, ea = ce[ce["model"] == m], err_all[err_all["model"] == m]
        rows.append({"model": m, "preferred": m == pick,
                     f"forecast_{year_t + 1}": pc["pred"].get((m, year_t + 1), np.nan),
                     f"lo_{year_t + 1}": pc["lo"].get((m, year_t + 1), np.nan),
                     f"hi_{year_t + 1}": pc["hi"].get((m, year_t + 1), np.nan),
                     f"actual_{year_t + 1}": ca.get(year_t + 1, np.nan),
                     f"forecast_{year_t}": pc["pred"].get((m, year_t), np.nan), f"actual_{year_t}": ca.get(year_t, np.nan),
                     "county_years": len(e), "county_rmse_log": float(np.sqrt(np.mean(e["err_log"] ** 2))) if len(e)
                     else np.nan, "county_mae": e["abs_err"].mean(), "county_coverage": e["covered"].mean(),
                     "pool_rmse_log": float(np.sqrt(np.mean(ea["err_log"] ** 2))) if len(ea) else np.nan,
                     **{k: fits_next[k].get(m, np.nan) for k in ("alpha", "l1_ratio", "n_nonzero", "cv_rmse", "r2",
                                                                 "n_train")}})
    return pd.DataFrame(rows), pick


def basket_total(preds, actual, basket):
    """Population-weighted forecast for the selected counties; actual = population-weighted published rate."""
    pop = actual[["fips", "year", "population"]].rename(columns={"population": "pop"})
    p = (preds[preds["fips"].isin(basket) & preds["pred"].notna()].merge(pop, on=["fips", "year"], how="left")
         .merge(actual[["fips", "year", "rate"]], on=["fips", "year"], how="left"))
    p = p[p["pop"].notna()]
    rows = []
    for (model, year), g in p.groupby(["model", "year"]):
        obs = g[g["rate"].notna()]
        use = obs if len(obs) else g
        w = use["pop"] / use["pop"].sum()
        rows.append({"model": model, "year": int(year), "pred": float((use["pred"] * w).sum()),
                     "lo": float((use["lo"] * w).sum()), "hi": float((use["hi"] * w).sum()),
                     "actual": float((use["rate"] * w).sum()) if len(obs) else np.nan, "n": len(use)})
    return pd.DataFrame(rows)


def ablation_specs(spec):
    covs = spec["covariates"]
    out = {"Own lags only": {**spec, "covariates": [], "interactions": [], "spatial": []}}
    if covs:
        out["+ STI covariates"] = {**spec, "interactions": [], "spatial": []}
        if spec["interactions"]:
            out["+ interactions"] = {**spec, "spatial": []}
    if spec["spatial"]:
        out["+ neighbour lags"] = {**spec, "interactions": []} if spec["interactions"] else spec
    out["Full specification"] = spec
    seen, uniq = [], {}
    for k, v in out.items():
        key = json.dumps(v, sort_keys=True)
        if key not in seen:
            uniq[k] = v
            seen.append(key)
    return uniq


def compare_specs(df, info, adj, fips, spec, model):
    specs = ablation_specs(spec)
    errs, nfeat, first = {}, {}, None
    for label, s in specs.items():
        bt = run_backtest(df, info, adj, fips, s, [model])
        first = first or bt
        p = bt["preds"]
        errs[label] = backtest_errors(p[p["model"] == model], actuals(df, fips, s["target"]))
        nfeat[label] = bt["n_features"]
    nb = first["preds"]
    errs["Naive (last value)"] = backtest_errors(nb[nb["model"] == NAIVE], actuals(df, fips, spec["target"]))
    keys = None
    for e in errs.values():
        k = set(zip(e["fips"], e["year"]))
        keys = k if keys is None else keys & k
    rows = []
    for label, e in errs.items():
        e = e[[(f, y) in keys for f, y in zip(e["fips"], e["year"])]]
        rows.append({"Specification": label, "RMSE (log)": float(np.sqrt(np.mean(e["err_log"] ** 2))),
                     "MAE per 100k": float(e["abs_err"].mean()), "95% coverage": float(e["covered"].mean()),
                     "County-years": len(e), "Features": nfeat.get(label, 1)})
    out = pd.DataFrame(rows)
    out["Skill vs naive"] = 1 - out["RMSE (log)"] / float(out.loc[out["Specification"] == "Naive (last value)",
                                                                   "RMSE (log)"].iloc[0])
    return out


# ---------------------------------------------------------------------------------------------------------------------
# 7. Figures
# ---------------------------------------------------------------------------------------------------------------------
def figures(bt, actual, basket, names, totals, moran):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    colors = {"Ridge": "#2a78d6", "LASSO": "#eb6834", "Elastic net": "#1baf7a", NAIVE: "#77756f"}
    show = basket[:12]
    if show:
        nc = 3
        nr = int(np.ceil(len(show) / nc))
        fig, axes = plt.subplots(nr, nc, figsize=(11, 3 * nr), squeeze=False)
        for ax, f in zip(axes.ravel(), show):
            # Published years: dots joined by a solid line. Suppressed or unpublished years are gaps, bridged by a
            # dashed segment from the last published value before the gap to the first after it.
            a = actual[actual["fips"] == f].set_index("year")["rate"]
            yrs = np.arange(int(a.index.min()), int(a.index.max()) + 1)
            v = a.reindex(yrs).to_numpy(dtype=float)
            ax.plot(yrs, v, "o-", color="#444", ms=3, lw=1, label="Actual (published)")
            idx = np.flatnonzero(np.isfinite(v))
            for i, j in zip(idx[:-1], idx[1:]):
                if j - i > 1:
                    ax.plot(yrs[[i, j]], v[[i, j]], "--", color="#444", lw=1)
            for m in [*CONFIG["models"], NAIVE]:
                p = bt["preds"][(bt["preds"]["fips"] == f) & (bt["preds"]["model"] == m)].sort_values("year")
                ax.plot(p["year"], p["pred"], ":" if m != NAIVE else "-.", color=colors.get(m, "k"), lw=1.2, label=m)
                if m == CONFIG["models"][0]:
                    ax.fill_between(p["year"], p["lo"], p["hi"], color=colors.get(m), alpha=0.15)
            ax.set_title(names.get(f, f), fontsize=9)
        for ax in axes.ravel()[len(show):]:
            ax.axis("off")
        axes[0, 0].legend(fontsize=6)
        fig.tight_layout()
        fig.savefig(OUT_DIR / "fig_forecasts.png", dpi=150)
        plt.close(fig)
    if len(totals):
        fig, ax = plt.subplots(figsize=(7, 4))
        for m, g in totals.groupby("model"):
            ax.plot(g["year"], g["pred"], ":" if m != NAIVE else "-.", color=colors.get(m, "k"), label=m)
        g = totals.drop_duplicates("year").sort_values("year")
        ax.plot(g["year"], g["actual"], "o-", color="#444", label="Actual")
        ax.set_title("Selected counties: population-weighted rate")
        ax.legend(fontsize=7)
        fig.savefig(OUT_DIR / "fig_basket_total.png", dpi=150)
        plt.close(fig)
    if len(moran):
        fig, ax = plt.subplots(figsize=(7, 3.5))
        ax.plot(moran["year"], moran["I"], "o-")
        ax.axhline(0, color="#999", lw=0.8)
        ax.set_title("Global Moran's I of log(1 + rate)")
        fig.savefig(OUT_DIR / "fig_moran.png", dpi=150)
        plt.close(fig)


# ---------------------------------------------------------------------------------------------------------------------
# 8. Run everything and write the outputs
# ---------------------------------------------------------------------------------------------------------------------
def main():
    check_inputs()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    df, info, adj = load()
    spec = {k: CONFIG[k] for k in ("target", "covariates", "lags", "cross_lags", "interactions", "spatial",
                                   "spatial_lags", "weights", "k", "band_km", "cross_state", "mode")}
    pool, models, year_t = CONFIG["pool"], CONFIG["models"], CONFIG["year_t"]
    parts = [run_backtest(df, info, adj, pool, spec, [m]) for m in models]
    preds = pd.concat([p["preds"] for p in parts]).drop_duplicates(["model", "fips", "year"]).reset_index(drop=True)
    fits = pd.concat([p["fits"] for p in parts]).drop_duplicates(["model", "year"]).reset_index(drop=True)
    coefs = pd.concat([p["coefs"] for p in parts if len(p["coefs"])], ignore_index=True)
    bt = {"preds": preds, "fits": fits, "coefs": coefs}
    actual = actuals(df, pool, spec["target"])
    names = actual.drop_duplicates("fips").set_index("fips")["county"].to_dict()
    preds.to_csv(OUT_DIR / "predictions.csv", index=False)
    fits.to_csv(OUT_DIR / "fits.csv", index=False)
    coefs.to_csv(OUT_DIR / "coefficients.csv", index=False)
    summ = backtest_errors(preds[preds["year"] <= year_t], actual).groupby("model").agg(
        rmse_log=("err_log", lambda s: float(np.sqrt(np.mean(s ** 2)))), mae=("abs_err", "mean"),
        coverage=("covered", "mean"), county_years=("err_log", "size")).reset_index()
    summ.to_csv(OUT_DIR / "backtest_summary.csv", index=False)
    if CONFIG["county"]:
        table, pick = model_comparison(bt, actual, CONFIG["county"], year_t, models)
        table.to_csv(OUT_DIR / "model_comparison.csv", index=False)
        print(f"Preferred model for {names.get(CONFIG['county'], CONFIG['county'])}: {pick}")
    totals = basket_total(preds, actual, CONFIG["basket"])
    totals.to_csv(OUT_DIR / "basket_total.csv", index=False)

    e = edges(pool, info, adj, spec)
    a = actual
    mor = []
    for yr, g in a.groupby("year"):
        g = g[g["rate"].notna()]
        if len(g) >= 5:
            mor.append({"year": int(yr), **morans_i(np.log1p(g["rate"].to_numpy()), weight_matrix(list(g["fips"]), e),
                                                    K["moran_permutations"], int(yr))})
    moran = pd.DataFrame(mor)
    moran.to_csv(OUT_DIR / "moran_by_year.csv", index=False)
    err = backtest_errors(preds[preds["model"] == models[0]], actual)
    rr = []
    for yr, g in err.groupby("year"):
        if len(g) >= 5:
            rr.append({"year": int(yr), **morans_i(g["err_log"].to_numpy(), weight_matrix(list(g["fips"]), e),
                                                   K["moran_permutations"], int(yr))})
    pd.DataFrame(rr).to_csv(OUT_DIR / "residual_moran.csv", index=False)
    v = a[(a["year"] == year_t) & a["rate"].notna()].set_index("fips")["rate"]
    v = np.log1p(v).dropna()
    v = v[v.index.isin(pool)]
    if len(v) >= 3:
        li = local_morans(v.to_numpy(), weight_matrix(list(v.index), e), K["lisa_permutations"])
        li.insert(0, "fips", list(v.index))
        li.insert(1, "value", v.to_numpy())
        li.to_csv(OUT_DIR / "lisa.csv", index=False)
    if CONFIG["run_ablation"]:
        compare_specs(df, info, adj, pool, spec, CONFIG["ablation_model"] or models[0]).to_csv(
            OUT_DIR / "spec_comparison.csv", index=False)
    figures(bt, actual, CONFIG["basket"], names, totals, moran)
    (OUT_DIR / "config_used.json").write_text(json.dumps(CONFIG, indent=2))
    print(f"Outputs written to {OUT_DIR}")


if __name__ == "__main__":
    main()
