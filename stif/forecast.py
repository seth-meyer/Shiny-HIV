"""County forecasting: Ridge, LASSO and elastic net with STI covariates, STI interactions and neighbouring-county
(space-time lag) covariates, rolling-origin back-tests, model choice and spatial diagnostics.

This is the HW5 forecaster (cs715-db-shiny.py) generalised. With the HW5 specification (`Spec.hw5(target)`: own lags
t-1..t-5, every other infection at t-1, no interactions, no spatial lags, suppressed excluded, all counties of the state
as the training pool) it returns HW5's numbers exactly; tests/test_reproduction.py checks this.

What is new:
  * Covariates are chosen: any subset of the other infections enters at t-1 ... t-CROSS_LAGS.
  * Interactions (on centred log rates, after imputation): own t-1 x each covariate t-1 ("HIV x gonorrhea" when the
    target is HIV), every pair of covariates at t-1 (STI x STI synergy), and own t-1 x the neighbours' own t-1.
  * Space-time lags: W y_{t-k} of the target and W x_{t-1} of each covariate, with W row-standardised over the
    neighbours observed that year (contiguity, k-nearest or inverse distance; neighbours may be out of state).
    Only lagged neighbour values enter, so every regressor is known at forecast time (no simultaneity, unlike a
    spatial-autoregressive W y_t term); the model is a penalised STARX / SLX-type forecaster.
  * Suppressed HIV county-years can be included at an interval bound (suppression.apply_mode); a bound indicator then
    enters for the own t-1 lag. Back-tests are always scored on published values only.
  * Training pool: the state, the state plus its out-of-state neighbours, or a hand-picked set of counties.

# R: the design matrix is dplyr::lag() within county on a complete fips x year grid; the models are glmnet::cv.glmnet()
#    with foldid = year group; recipes::step_impute_median() + step_indicate_na() + step_interact() + step_normalize().
"""
from __future__ import annotations

import functools
import itertools
import warnings
from dataclasses import asdict, dataclass, replace

import numpy as np
import pandas as pd
from sklearn.base import BaseEstimator, TransformerMixin

from . import data, spatial, watchdog
from .tables import LongTable
from .config import (CROSS_LAGS, CV_FOLDS, FORECAST_TARGETS, INTERVAL, L1_RATIOS, LAGS, MIN_BIN_ROWS,
                     MIN_COUNTY_BACKTEST, MIN_TRAIN_YEARS, MODELS, NAIVE, RIDGE_ALPHAS, SHORT, SIZE_BINS,
                     SPARSE_ALPHAS, TIE_TOLERANCE)


class ForecastError(ValueError):
    """The data cannot support the requested forecast."""


# =====================================================================================================================
# Specification
# =====================================================================================================================
@dataclass(frozen=True)
class Spec:
    """Everything that defines a model's inputs. Frozen, so it can key a cache and go into a report verbatim."""
    target: str = "hiv_diagnoses"
    covariates: tuple[str, ...] = ("chlamydia", "gonorrhea", "syphilis")
    lags: int = LAGS
    cross_lags: int = CROSS_LAGS
    interactions: tuple[str, ...] = ()          # subset of ("own_x_cov", "cov_x_cov", "own_x_wown")
    spatial: tuple[str, ...] = ()               # subset of ("own", "cov")
    spatial_lags: int = 1
    weights: str = "queen"                      # queen | knn | distance
    k: int = 5
    band_km: float = 100.0
    cross_state: bool = True
    mode: str = "exclude"                       # suppression mode (config.SUPPRESSION_MODES)

    @staticmethod
    def hw5(target: str) -> "Spec":
        return Spec(target=target, covariates=tuple(t for t in FORECAST_TARGETS if t != target))

    def label(self) -> str:
        parts = [f"own t-1..t-{self.lags}"]
        if self.covariates:
            parts.append("+ " + ", ".join(SHORT[c] for c in self.covariates) + f" t-1..t-{self.cross_lags}"
                         if self.cross_lags > 1 else "+ " + ", ".join(SHORT[c] for c in self.covariates) + " t-1")
        if self.interactions:
            parts.append("+ interactions (" + ", ".join(INTERACTION_LABELS[i] for i in self.interactions) + ")")
        if self.spatial:
            parts.append(f"+ neighbour lags ({', '.join(self.spatial)}; {WEIGHT_SHORT[self.weights]}"
                         + (", cross-state" if self.cross_state else ", in-state") + ")")
        return " ".join(parts)

    def as_record(self) -> dict:
        d = asdict(self)
        d["description"] = self.label()
        return d


INTERACTION_LABELS = {"own_x_cov": "own t-1 x each covariate t-1", "cov_x_cov": "covariate x covariate t-1",
                      "own_x_wown": "own t-1 x neighbours' own t-1"}
WEIGHT_SHORT = {"queen": "contiguity", "knn": "k-nearest", "distance": "inverse distance"}


def feature_name(disease: str, lag: int) -> str:
    return f"{SHORT.get(disease, disease)} t-{lag}"


def wfeature_name(disease: str, lag: int) -> str:
    return f"W·{SHORT.get(disease, disease)} t-{lag}"


# =====================================================================================================================
# Design matrix
# =====================================================================================================================
def _ring(state_fips: list[str], spec: Spec) -> list[str]:
    e = spatial.edges(tuple(state_fips), spec.weights, spec.k, spec.band_km, True)
    return sorted(set(state_fips) | set(e["nbr"]))


def pool_counties(state: str, pool: str, basket: tuple[str, ...], spec: Spec) -> list[str]:
    """Training-pool counties: the state's (with any published target value), plus the ring, or the basket."""
    df = data.analysis_frame(spec.mode)
    st = df[(df["state"] == state) & (df["disease"] == spec.target)]
    have = sorted(st.loc[st["rate_used"].notna(), "fips"].unique())
    if pool == "basket":
        return sorted(f for f in basket if f in set(have))
    if pool == "state_ring":
        ring = _ring(have, spec)
        t = df[(df["disease"] == spec.target) & df["fips"].isin(ring) & df["rate_used"].notna()]
        return sorted(t["fips"].unique())
    return have


def design_matrix(fips: list[str], spec: Spec):
    """Lagged features for every county x year, one row per (fips, year), up to the last data year + 1.

    Returns X, y (log(1 + rate)), observed (target usable for training), published (target published, for scoring),
    estimated_inputs (always False here: no modelled inputs), size (log denominator in t-1, for interval bins),
    bound_inputs (own t-1 is an interval bound).
    """
    df = data.analysis_frame(spec.mode)
    keys = [spec.target, *[c for c in spec.covariates if c != spec.target]]
    d = df[df["disease"].isin(keys) & df["fips"].isin(fips)]
    if d[d["disease"] == spec.target]["rate_used"].notna().sum() == 0:
        raise ForecastError(f"No {SHORT[spec.target]} rates for these counties.")
    rates = d.set_index(["fips", "year", "disease"])["rate_used"].unstack("disease")
    bound = d.set_index(["fips", "year", "disease"])["is_bound"].unstack("disease")
    pub = d.set_index(["fips", "year", "disease"])["rate"].unstack("disease")
    y0, y1 = int(d["year"].min()), int(d["year"].max())
    full = pd.MultiIndex.from_product([sorted(d["fips"].unique()), range(y0, y1 + 2)], names=["fips", "year"])
    logr = np.log1p(rates.reindex(full))
    bound = bound.reindex(full).astype(float).fillna(0.0) > 0
    pub = pub.reindex(full)

    g = logr.groupby(level="fips")
    cols = {feature_name(spec.target, k): g[spec.target].shift(k) for k in range(1, spec.lags + 1)}
    for c in spec.covariates:
        if c in logr.columns and c != spec.target:
            for k in range(1, spec.cross_lags + 1):
                cols[feature_name(c, k)] = g[c].shift(k)

    if spec.spatial:
        e = spatial.edges(tuple(sorted(d["fips"].unique())), spec.weights, spec.k, spec.band_km, spec.cross_state)
        nat = df[df["disease"].isin(keys)][["fips", "year", "disease", "rate_used"]].copy()
        nat["value"] = np.log1p(nat["rate_used"])
        targets = (["own"] if "own" in spec.spatial else []) + (["cov"] if "cov" in spec.spatial else [])
        diseases = ([spec.target] if "own" in targets else []) + (
            [c for c in spec.covariates if c != spec.target] if "cov" in targets else [])
        for dis in diseases:
            lag = spatial.spatial_lag(nat[nat["disease"] == dis], e)
            wl = lag.set_index(["fips", "year"])["wlag"].reindex(full)
            gw = wl.groupby(level="fips")
            max_k = spec.spatial_lags if dis == spec.target else 1
            for k in range(1, max_k + 1):
                cols[wfeature_name(dis, k)] = gw.shift(k)

    if spec.mode not in ("exclude", "impute") and spec.target in bound.columns:
        cols[f"{SHORT[spec.target]} t-1 is a bound"] = (
            bound[spec.target].groupby(level="fips").shift(1).fillna(False).astype(float))

    X = pd.DataFrame(cols)
    y = logr[spec.target]
    observed = y.notna()
    published = pub[spec.target].notna()
    estimated_inputs = pd.Series(False, index=full)
    bound_inputs = (bound[spec.target].groupby(level="fips").shift(1).fillna(False).astype(bool)
                    if spec.target in bound.columns else pd.Series(False, index=full))
    popcol = _hw5_population(df, fips, spec.target).reindex(full)
    popcol = popcol.groupby(level="fips").ffill().groupby(level="fips").bfill()
    size = np.log(popcol.groupby(level="fips").shift(1))
    return X, y, observed, published, estimated_inputs, size, bound_inputs


def _hw5_population(df: pd.DataFrame, fips: list[str], target: str) -> pd.Series:
    """County size for the interval bins, computed exactly as HW5's add_population (median of cases / rate x 1e5 over
    the measures sharing the target's denominator, carried to neighbouring years), so intervals match HW5."""
    group = ("hiv_diagnoses", "hiv_prevalence") if target.startswith("hiv") else ("chlamydia", "gonorrhea", "syphilis")
    d = df[df["fips"].isin(fips) & df["disease"].isin(group)]
    ok = (d["rate"] > 0) & d["cases"].notna()
    imp = pd.Series(np.where(ok, d["cases"] / d["rate"] * 1e5, np.nan), index=d.index)
    s = imp.groupby([d["fips"], d["year"]]).median().sort_index()
    s.index.names = ["fips", "year"]
    s = s.groupby(level="fips").ffill().groupby(level="fips").bfill()
    return s


def interaction_pairs(spec: Spec, columns: list[str]) -> list[tuple[str, str]]:
    own1 = feature_name(spec.target, 1)
    covs = [feature_name(c, 1) for c in spec.covariates if c != spec.target]
    pairs = []
    if "own_x_cov" in spec.interactions:
        pairs += [(own1, c) for c in covs]
    if "cov_x_cov" in spec.interactions:
        pairs += list(itertools.combinations(covs, 2))
    if "own_x_wown" in spec.interactions:
        pairs.append((own1, wfeature_name(spec.target, 1)))
    return [(a, b) for a, b in pairs if a in columns and b in columns]


# =====================================================================================================================
# Pipeline
# =====================================================================================================================
class Prep(BaseEstimator, TransformerMixin):
    """Median imputation with missing indicators (HW5's SimpleImputer step, unchanged), then interaction terms.

    An interaction is the product of the two imputed columns after centring each at its training mean, so a main
    effect keeps its meaning as the effect at the other variable's mean and the product is less collinear with them.
    # R: recipes::step_impute_median() |> step_indicate_na() |> step_center() |> step_interact(~ a:b)
    """

    def __init__(self, pairs=()):
        self.pairs = pairs

    def fit(self, X, y=None):
        from sklearn.impute import SimpleImputer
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


def _pipeline(estimator, pairs=()):
    from sklearn.pipeline import Pipeline
    from sklearn.preprocessing import StandardScaler
    return Pipeline([("prep", Prep(pairs)), ("scale", StandardScaler()), ("model", estimator)])


def _year_folds(years: np.ndarray) -> list:
    from sklearn.model_selection import GroupKFold
    n = min(CV_FOLDS, len(np.unique(years)))
    return list(GroupKFold(n_splits=n).split(np.zeros(len(years)), groups=years))


def ridge_alpha_by_cv(Xs: np.ndarray, y: np.ndarray, folds: list, alphas: np.ndarray) -> float:
    """HW5's exact SVD shortcut for RidgeCV on scaled features (mean fold R², first best alpha on ties).
    With a one-row test fold R² is undefined, so squared error is used instead (EHE dashboard rule)."""
    score = np.zeros(len(alphas))
    use_sse = any(len(te) < 2 for _, te in folds)
    for tr, te in folds:
        xm, ym = Xs[tr].mean(axis=0), y[tr].mean()
        U, s, Vt = np.linalg.svd(Xs[tr] - xm, full_matrices=False)
        shrink = s[None, :] / (s[None, :] ** 2 + alphas[:, None])
        coef = (shrink * (U.T @ (y[tr] - ym))[None, :]) @ Vt
        pred = (Xs[te] - xm) @ coef.T + ym
        sse = ((pred - y[te][:, None]) ** 2).sum(axis=0)
        if use_sse:
            score -= sse
        else:
            sst = ((y[te] - y[te].mean()) ** 2).sum()
            score += 1 - sse / sst
    return float(alphas[int(np.argmax(score))])


def size_conditional_quantiles(res, size_tr, size_te):
    """Interval offsets from out-of-fold residuals within county-size quartiles (HW5, unchanged)."""
    q = [(1 - INTERVAL) / 2, 1 - (1 - INTERVAL) / 2]
    pooled = np.quantile(res, q)
    lo = np.full(len(size_te), pooled[0])
    hi = np.full(len(size_te), pooled[1])
    ok = ~np.isnan(size_tr)
    if ok.sum() < SIZE_BINS * MIN_BIN_ROWS:
        return lo, hi
    edges = np.quantile(size_tr[ok], np.linspace(0, 1, SIZE_BINS + 1)[1:-1])
    bin_tr = np.where(ok, np.digitize(size_tr, edges), -1)
    bin_te = np.where(np.isnan(size_te), -1, np.digitize(np.nan_to_num(size_te), edges))
    for b in range(SIZE_BINS):
        r = res[bin_tr == b]
        if len(r) >= MIN_BIN_ROWS:
            lo[bin_te == b], hi[bin_te == b] = np.quantile(r, q)
    return lo, hi


def _clean_feature(name: str) -> str:
    return (name.replace("missingindicator_", "") + " suppressed/missing"
            if name.startswith("missingindicator_") else name)


# =====================================================================================================================
# Rolling-origin back-test
# =====================================================================================================================
def run_backtest(fips: list[str], spec: Spec, models=MODELS) -> dict:
    """One-step-ahead forecasts for every county in `fips`, refit for every forecast year T on years before T.

    Returns {"preds", "fits", "coefs", "first_forecast", "last_forecast"} as in HW5, plus "spec".
    """
    from sklearn.exceptions import ConvergenceWarning
    from sklearn.linear_model import ElasticNet, ElasticNetCV, Lasso, LassoCV, Ridge
    from sklearn.model_selection import cross_val_predict

    models = [m for m in MODELS if m in models]
    X, y, observed, published, est_inputs, size, bound_inputs = design_matrix(fips, spec)
    pairs = interaction_pairs(spec, list(X.columns))
    years = X.index.get_level_values("year").to_numpy()
    df = data.analysis_frame(spec.mode)
    ty = df.loc[(df["disease"] == spec.target) & df["fips"].isin(fips) & df["rate_used"].notna(), "year"]
    first_target = int(ty.min()) + spec.lags
    last_year = int(ty.max())
    own = [feature_name(spec.target, k) for k in range(1, spec.lags + 1)]
    size = size.to_numpy()
    obs = observed.to_numpy()

    preds, fits, coefs = [], [], []
    for T in range(first_target + MIN_TRAIN_YEARS, last_year + 2):
        train = (years >= first_target) & (years < T) & obs
        if len(np.unique(years[train])) < 2:
            continue
        Xtr, ytr = X[train], y[train]
        test = years == T
        Xte = X[test]
        idx = Xte.index
        size_tr, size_te = size[train], size[test]
        folds = _year_folds(years[train])

        def record(model, pred_log, lo_q, hi_q):
            preds.append(pd.DataFrame({
                "model": model, "fips": idx.get_level_values("fips"), "year": T,
                "pred_log": pred_log, "lo_log": pred_log + lo_q, "hi_log": pred_log + hi_q,
                "imputed_inputs": Xte[own].isna().any(axis=1).to_numpy(),
                "estimated_inputs": est_inputs[idx].to_numpy(),
                "bound_inputs": bound_inputs[idx].to_numpy(),
            }))

        last_obs_tr = Xtr[own].bfill(axis=1).iloc[:, 0]
        last_obs_te = Xte[own].bfill(axis=1).iloc[:, 0]
        resid_all = (ytr - last_obs_tr).to_numpy()
        has = ~np.isnan(resid_all)
        resid = resid_all[has]
        record(NAIVE, last_obs_te.to_numpy(), *size_conditional_quantiles(resid, size_tr[has], size_te))
        fits.append({"model": NAIVE, "year": T, "alpha": np.nan, "l1_ratio": np.nan, "n_train": int(resid.size),
                     "n_nonzero": 1, "cv_rmse": float(np.sqrt(np.mean(resid ** 2))), "r2": np.nan})

        for name in models:
            watchdog.beat(f"{SHORT[spec.target]} forecasts: {name}, forecast year {T} ({len(fips)} counties)")
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", ConvergenceWarning)
                warnings.filterwarnings("ignore", message="Skipping features without any observed")
                warnings.filterwarnings("ignore", category=RuntimeWarning)
                if name == "Ridge":
                    Xs = _pipeline(Ridge(), pairs)[:-1].fit_transform(Xtr)
                    alpha, l1 = ridge_alpha_by_cv(np.asarray(Xs), ytr.to_numpy(), folds, RIDGE_ALPHAS), 0.0
                    pipe = _pipeline(Ridge(alpha=alpha), pairs).fit(Xtr, ytr)
                    fixed = Ridge(alpha=alpha)
                elif name == "LASSO":
                    pipe = _pipeline(LassoCV(alphas=SPARSE_ALPHAS, cv=folds, max_iter=50_000), pairs).fit(Xtr, ytr)
                    alpha, l1 = float(pipe[-1].alpha_), 1.0
                    fixed = Lasso(alpha=alpha, max_iter=50_000)
                else:
                    pipe = _pipeline(ElasticNetCV(l1_ratio=list(L1_RATIOS), alphas=SPARSE_ALPHAS, cv=folds,
                                                  max_iter=50_000), pairs).fit(Xtr, ytr)
                    alpha, l1 = float(pipe[-1].alpha_), float(pipe[-1].l1_ratio_)
                    fixed = ElasticNet(alpha=alpha, l1_ratio=l1, max_iter=50_000)
                m = pipe[-1]
                oof = cross_val_predict(_pipeline(fixed, pairs), Xtr, ytr, cv=folds)
                res = ytr.to_numpy() - oof
                record(name, pipe.predict(Xte), *size_conditional_quantiles(res, size_tr, size_te))
                r2 = float(pipe.score(Xtr, ytr))
            names = [_clean_feature(n) for n in pipe[:-1].get_feature_names_out()]
            coef = np.ravel(m.coef_)
            fits.append({"model": name, "year": T, "alpha": alpha, "l1_ratio": l1, "n_train": int(len(ytr)),
                         "n_nonzero": int(np.sum(np.abs(coef) > 1e-10)),
                         "cv_rmse": float(np.sqrt(np.mean(res ** 2))), "r2": r2})
            coefs.append(pd.DataFrame({"model": name, "year": T, "feature": names, "coef": coef}))

    out = _package(preds, fits, coefs)
    out["spec"] = spec
    out["n_features"] = X.shape[1] + len(pairs)
    return out


def _package(preds: list, fits, coefs: list) -> dict:
    if not preds:
        return {"preds": pd.DataFrame(), "fits": pd.DataFrame(), "coefs": pd.DataFrame(),
                "first_forecast": None, "last_forecast": None}
    p = pd.concat(preds, ignore_index=True)
    for c in ("pred", "lo", "hi"):
        p[c] = np.clip(np.expm1(p[f"{c}_log"]), 0, None)
    return {"preds": p, "fits": pd.DataFrame(fits) if isinstance(fits, list) else fits,
            "coefs": pd.concat(coefs, ignore_index=True) if coefs else pd.DataFrame(
                columns=["model", "year", "feature", "coef"]),
            "first_forecast": int(p["year"].min()), "last_forecast": int(p["year"].max())}


@functools.lru_cache(maxsize=256)
def rolling_forecast(fips: tuple[str, ...], spec: Spec, model: str) -> dict:
    """One model's rolling forecasts (plus the naive benchmark), cached per (pool, spec, model)."""
    return run_backtest(list(fips), spec, models=(model,))


def combine_forecasts(parts: list[dict]) -> dict:
    parts = [p for p in parts if p["first_forecast"] is not None]
    if not parts:
        return _package([], [], [])
    preds = pd.concat([p["preds"] for p in parts]).drop_duplicates(["model", "fips", "year"])
    fits = pd.concat([p["fits"] for p in parts]).drop_duplicates(["model", "year"])
    coefs = [p["coefs"] for p in parts if len(p["coefs"])]
    out = _package([preds.drop(columns=["pred", "lo", "hi"])], fits.reset_index(drop=True), coefs)
    out["spec"] = parts[0].get("spec")
    out["n_features"] = parts[0].get("n_features")
    return out


# =====================================================================================================================
# Scoring and model choice (HW5)
# =====================================================================================================================
def actuals(fips, target: str, mode: str = "exclude") -> pd.DataFrame:
    """Published actuals for scoring: fips, year, rate (NaN when not published), population, obs_status."""
    df = data.analysis_frame(mode)
    d = df[(df["disease"] == target) & df["fips"].isin(fips)]
    return d[["fips", "county", "year", "rate", "rate_used", "is_bound", "cases", "population", "obs_status"]].copy()


def backtest_errors(preds: pd.DataFrame, actual: pd.DataFrame) -> pd.DataFrame:
    """Forecasts joined to published actuals; only county-years every model forecast are kept."""
    a = actual.loc[actual["rate"].notna(), ["fips", "year", "rate"]]
    out = preds[preds["pred_log"].notna()].merge(a, on=["fips", "year"], how="inner")
    n_models = preds["model"].nunique()
    out = out[out.groupby(["fips", "year"])["model"].transform("nunique") == n_models]
    out["err_log"] = out["pred_log"] - np.log1p(out["rate"])
    out["abs_err"] = (out["pred"] - out["rate"]).abs()
    out["covered"] = (out["rate"] >= out["lo"]) & (out["rate"] <= out["hi"])
    return out


def rmse(e: pd.DataFrame) -> pd.Series:
    return e.groupby("model")["err_log"].apply(lambda s: float(np.sqrt(np.mean(s ** 2))))


def choose_model(county_err, state_err, fits_next, models=MODELS):
    """Preferred model (HW5): lowest county back-test RMSE (state if < 3 county years); ties go to the sparser."""
    models = [m for m in MODELS if m in models]
    use_county = county_err["year"].nunique() >= MIN_COUNTY_BACKTEST
    basis = rmse(county_err if use_county else state_err)
    scores = basis.reindex(models)
    if scores.isna().all():
        return "", "No back-test years yet: choose a later year to compare the models.", basis
    best = scores.min()
    tied = scores[scores <= best * (1 + TIE_TOLERANCE)].index.tolist()
    nz = fits_next.set_index("model")["n_nonzero"] if len(fits_next) else pd.Series(dtype=float)
    pick = min(tied, key=lambda m: (nz.get(m, np.inf), scores[m]))
    where = "this county" if use_county else "the training pool (too few county years)"
    reason = (f"**{pick}** has the lowest one-year-ahead error of the models run, for {where}: RMSE "
              f"{scores[pick]:.3f} on the log scale (a factor of about {np.expm1(scores[pick]) * 100:.0f}% on 1 + rate).")
    if len(tied) > 1:
        reason += f" It ties with {', '.join(m for m in tied if m != pick)} and uses fewer coefficients."
    naive = basis.get(NAIVE, np.nan)
    if pd.notna(naive):
        reason += (f" It {'beats' if scores[pick] < naive else 'does **not** beat'} the naive last-value forecast "
                   f"(RMSE {naive:.3f}).")
    return pick, reason, basis


# =====================================================================================================================
# Basket totals (EHE dashboard)
# =====================================================================================================================
def basket_total(preds: pd.DataFrame, actual: pd.DataFrame, basket) -> pd.DataFrame:
    """Population-weighted basket forecast; actual = summed cases / summed population over reporting counties."""
    cols = ["model", "year", "pred", "lo", "hi", "actual", "n"]
    if preds.empty:
        return pd.DataFrame(columns=cols)
    pop = actual[["fips", "year", "population"]].rename(columns={"population": "pop"})
    p = (preds[preds["fips"].isin(basket) & preds["pred"].notna()]
         .merge(pop, on=["fips", "year"], how="left")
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
    return pd.DataFrame(rows, columns=cols)


# =====================================================================================================================
# Specification comparison (ablation) and spatial diagnostics
# =====================================================================================================================
def ablation_specs(spec: Spec) -> dict[str, Spec]:
    """Nested specifications from own lags only up to the full specification, for one comparison table."""
    covs = spec.covariates
    out = {"Own lags only": replace(spec, covariates=(), interactions=(), spatial=())}
    if covs:
        out["+ STI covariates"] = replace(spec, interactions=(), spatial=())
        if spec.interactions:
            out["+ interactions"] = replace(spec, spatial=())
    if spec.spatial:
        out["+ neighbour lags"] = replace(spec, interactions=()) if spec.interactions else spec
    out["Full specification"] = spec
    seen, uniq = set(), {}
    for k, v in out.items():
        if v not in seen:
            uniq[k] = v
            seen.add(v)
    return uniq


def compare_specs(fips: tuple[str, ...], spec: Spec, model: str) -> pd.DataFrame:
    """Back-test RMSE (log scale), MAE and coverage of each nested specification, on common county-years."""
    specs = ablation_specs(spec)
    errs = {}
    for label, s in specs.items():
        bt = rolling_forecast(fips, s, model)
        if bt["first_forecast"] is None:
            continue
        p = bt["preds"]
        errs[label] = backtest_errors(p[p["model"] == model], actuals(fips, s.target, "exclude")).assign(spec=label)
    if not errs:
        return pd.DataFrame()
    naive_bt = rolling_forecast(fips, specs[next(iter(specs))], model)["preds"]
    errs["Naive (last value)"] = backtest_errors(naive_bt[naive_bt["model"] == NAIVE],
                                                 actuals(fips, spec.target, "exclude")).assign(spec="Naive (last value)")
    keys = None
    for e in errs.values():
        k = set(zip(e["fips"], e["year"]))
        keys = k if keys is None else keys & k
    rows = []
    for label, e in errs.items():
        e = e[[(f, y) in keys for f, y in zip(e["fips"], e["year"])]]
        rows.append({"Specification": label, "RMSE (log)": float(np.sqrt(np.mean(e["err_log"] ** 2))),
                     "MAE per 100k": float(e["abs_err"].mean()), "95% coverage": float(e["covered"].mean()),
                     "County-years": len(e),
                     "Features": (specs[label] and rolling_forecast(fips, specs[label], model).get("n_features"))
                     if label in specs else 1})
    out = pd.DataFrame(rows)
    base = out.loc[out["Specification"] == "Naive (last value)", "RMSE (log)"]
    if len(base):
        out["Skill vs naive"] = 1 - out["RMSE (log)"] / float(base.iloc[0])
    return out


def moran_by_year(fips: list[str], target: str, spec: Spec, years=None, permutations: int = 499) -> pd.DataFrame:
    """Global Moran's I of log(1 + published rate) across the pool counties, year by year."""
    e = spatial.edges(tuple(fips), spec.weights, spec.k, spec.band_km, spec.cross_state)
    a = actuals(fips, target, "exclude")
    rows = []
    for yr, g in a.groupby("year"):
        if years is not None and yr not in years:
            continue
        g = g[g["rate"].notna()]
        if len(g) < 5:
            continue
        W = spatial.weight_matrix(list(g["fips"]), e)
        r = spatial.morans_i(np.log1p(g["rate"].to_numpy()), W, permutations, seed=int(yr))
        rows.append({"year": int(yr), **r})
    return pd.DataFrame(rows)


def residual_moran(bt: dict, fips: list[str], model: str, spec: Spec, permutations: int = 499) -> pd.DataFrame:
    """Global Moran's I of the out-of-sample forecast errors, forecast year by forecast year."""
    e = spatial.edges(tuple(fips), spec.weights, spec.k, spec.band_km, spec.cross_state)
    err = backtest_errors(bt["preds"][bt["preds"]["model"] == model], actuals(fips, spec.target, "exclude"))
    rows = []
    for yr, g in err.groupby("year"):
        if len(g) < 5:
            continue
        W = spatial.weight_matrix(list(g["fips"]), e)
        r = spatial.morans_i(g["err_log"].to_numpy(), W, permutations, seed=int(yr))
        rows.append({"year": int(yr), **r})
    return pd.DataFrame(rows)


def lisa(fips: list[str], values: pd.Series, spec: Spec, permutations: int = 499) -> pd.DataFrame:
    """Local Moran clusters for one cross-section (values indexed by fips; NaN dropped)."""
    v = values.dropna()
    v = v[v.index.isin(fips)]
    if len(v) < 3:        # e.g. Rhode Island 2023: one published HIV county; nothing local to compare
        return pd.DataFrame(columns=["fips", "value", "Ii", "lag", "p_sim", "quadrant", "cluster"])
    e = spatial.edges(tuple(fips), spec.weights, spec.k, spec.band_km, spec.cross_state)
    W = spatial.weight_matrix(list(v.index), e)
    out = spatial.local_morans(v.to_numpy(), W, permutations)
    out.insert(0, "fips", list(v.index))
    out.insert(1, "value", v.to_numpy())
    return out


# =====================================================================================================================
# Model comparison table for one county (HW5 summary_table, generalised to the pool and the new features)
# =====================================================================================================================
def summary_table(bt: dict, actual: pd.DataFrame, fips: str, year_t: int, models=MODELS):
    """Forecasts, actuals, back-test errors, fit statistics and coefficients for each model run, plus the naive
    benchmark, the preferred model and the reason (HW5). Back-test years run from the first forecast to year_t; the
    fit and coefficients are those of the models trained through year_t (which make the year_t + 1 forecast)."""
    preds, fits, coefs = bt["preds"], bt["fits"], bt["coefs"]
    models = [m for m in MODELS if m in models]
    nxt = year_t + 1
    ca = actual[actual["fips"] == fips].set_index("year")
    err_all = backtest_errors(preds[preds["year"] <= year_t], actual)
    county_err = err_all[err_all["fips"] == fips]
    fits_next = fits[fits["year"] == nxt]
    pick, reason, _ = choose_model(county_err, err_all, fits_next, models)

    def actual_cell(y):
        """(fmt, value, text): the published rate, or the observation status when it is not published."""
        if y not in ca.index:
            return ("text", np.nan, "not yet available")
        r = ca.loc[y]
        if pd.isna(r["rate"]):
            st = str(r["obs_status"])
            return ("text", np.nan, st.replace("_", " ") + (f" (bound {r['rate_used']:.2f} used)" if r["is_bound"]
                                                             else ""))
        return ("f1", float(r["rate"]), "")

    cols = models + [NAIVE]
    star = {pick: f"{pick} ★"} if pick else {}
    rows = []                         # long form: one row per cell, numbers at full precision (tables.LongTable)

    def add(section, stat, values):
        """values: {model: (fmt, value[, lo, hi][, text])}; models left out print blank."""
        for m in cols:
            fmt, *v = values.get(m, ("blank",))
            value = v[0] if v else np.nan
            lo, hi = (v[1], v[2]) if fmt == "interval1" else (np.nan, np.nan)
            text = v[-1] if fmt == "text" else ""
            rows.append({"Section": section, "Statistic": stat, "Model": star.get(m, m), "value": value, "lo": lo,
                         "hi": hi, "fmt": fmt, "text": text})

    p_c = preds[preds["fips"] == fips].set_index(["model", "year"])

    def pv(m, y, col):
        return p_c[col].get((m, y), np.nan)

    add("Forecast", f"Forecast {nxt}", {m: ("f1", pv(m, nxt, "pred")) for m in cols})
    add("Forecast", f"{INTERVAL:.0%} interval {nxt}",
        {m: ("interval1", np.nan, pv(m, nxt, "lo"), pv(m, nxt, "hi")) for m in cols})
    add("Forecast", f"Actual {nxt}", {m: actual_cell(nxt) for m in cols})
    add("Forecast", f"Forecast {year_t} (data through {year_t - 1})", {m: ("f1", pv(m, year_t, "pred")) for m in cols})
    add("Forecast", f"Actual {year_t}", {m: actual_cell(year_t) for m in cols})
    obs_t = ca["rate"].get(year_t, np.nan)
    add("Forecast", f"Error {year_t} (forecast − actual)", {m: ("f1", pv(m, year_t, "pred") - obs_t) for m in cols})
    span = f"{bt['first_forecast']}–{year_t}"
    ce, se = county_err.groupby("model"), err_all.groupby("model")
    add("Back-test " + span, "Years back-tested (county)", {m: ("int", float(ce.size().get(m, 0))) for m in cols})
    add("Back-test " + span, "County RMSE, log scale",
        {m: ("f3", np.sqrt((ce["err_log"].apply(lambda s: np.mean(s ** 2))).get(m, np.nan))) for m in cols})
    add("Back-test " + span, "County MAE, per 100,000", {m: ("f1", ce["abs_err"].mean().get(m, np.nan)) for m in cols})
    add("Back-test " + span, f"County {INTERVAL:.0%} interval coverage",
        {m: ("pct0", ce["covered"].mean().get(m, np.nan)) for m in cols})
    add("Back-test " + span, "Pool RMSE, log scale",
        {m: ("f3", np.sqrt((se["err_log"].apply(lambda s: np.mean(s ** 2))).get(m, np.nan))) for m in cols})
    f = fits_next.set_index("model")
    sec = f"Fit (trained through {year_t})"
    add(sec, "Penalty α", {m: ("g3", f.at[m, "alpha"]) for m in MODELS if m in f.index})
    add(sec, "L1 ratio", {m: ("f1", f.at[m, "l1_ratio"]) for m in MODELS if m in f.index})
    add(sec, "Non-zero coefficients", {m: ("int", float(f.at[m, "n_nonzero"])) for m in cols if m in f.index})
    add(sec, "CV RMSE, log scale", {m: ("f3", f.at[m, "cv_rmse"]) for m in cols if m in f.index})
    add(sec, "In-sample R²", {m: ("f3", f.at[m, "r2"]) for m in MODELS if m in f.index})
    add(sec, "Training county-years", {m: ("int", float(f.at[m, "n_train"])) for m in cols if m in f.index})
    c = coefs[coefs["year"] == nxt].pivot_table(index="feature", columns="model", values="coef", sort=False)
    own1 = f"{SHORT[bt['spec'].target]} t-1"
    for feat in c.index:
        vals = {m: ("coef", float(c.at[feat, m])) for m in MODELS if m in c.columns and pd.notna(c.at[feat, m])}
        if feat == own1:                                   # the naive forecast is the last value: weight 1
            vals[NAIVE] = ("text", np.nan, "1 (fixed)")
        add("Coefficients (standardized)", feat, vals)
    long = LongTable(pd.DataFrame(rows), keys=["Section", "Statistic"], column="Model",
                     order=[star.get(m, m) for m in cols])
    table = long.display()
    table.attrs["long"] = long
    return table, pick, reason

