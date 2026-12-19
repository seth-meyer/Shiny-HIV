"""Regional STI and HIV indexes for any state and any four hand-drawn regions, with a selectable base year, optional
population weighting, the 24 HIV-on-STI regressions and the predictive check that compares weighting configurations.

Port of Paper STI Index v2 (R/STI_index_v2.r, STI_regressions_v2.r, STI_outputs_v2.r), generalised:
  * any state; regions R1-R4 are any partition of any subset of its counties (unassigned counties are left out);
  * base year b (default 2019) for the regional base and for the statewide base;
  * population weighting (toggle): fixed base-period county populations P_i from the population parquet weight the
    base mean, the regional mean and the regressions (WLS); off reproduces the paper's unweighted county means;
  * the suppression mode of suppression.apply_mode (exclude reproduces the paper);
  * a rolling-origin predictive check of the HIV index from lagged HIV and STI indexes, computed under both weighting
    configurations so every report can say whether weighting improved prediction.

With California, the v2 regions, base 2019, no weighting and suppressed excluded, the county indexes, Table 1, the OLS
quantities and CR2 reproduce the R outputs exactly (tests/test_reproduction.py).

# R: dplyr::group_by(region, disease) |> mutate(base = mean(rate[year == 2019], na.rm = TRUE), w = rate / base);
#    weighted: weighted.mean(rate[year == b], P[year == b], na.rm = TRUE).
"""
from __future__ import annotations

import functools
import itertools
import warnings
from dataclasses import asdict, dataclass

import numpy as np
import pandas as pd
from scipy import stats

from . import data
from . import imputation as imp
from . import inference as inf
from . import watchdog
from .region_suggest import RegionSource
from .tables import NumTable
from .config import (DEFAULT_BASE_YEAR, DEFAULT_INFERENCE, DEFAULT_MODE, DEFAULT_STI_FORECAST, HIV_MEASURES,
                     INFERENCE_METHODS, LABEL, MI_IMPUTATIONS, MI_PREDICTIVE, PLACEBO_DRAWS, PLACEBO_REPS, POP_SOURCES,
                     REGIONS, SEED, STI_FORECAST_FIT_START, STIS, WCB_DRAWS)

MI_SEED = SEED + 44                                   # the imputation stream (D-44); the bootstrap keeps SEED

MEASURE_ORDER = ("chlamydia", "gonorrhea", "syphilis", "hiv_diagnoses", "hiv_prevalence")
R2_LABEL = {"chlamydia": "R² chl.", "gonorrhea": "R² gon.", "syphilis": "R² syph."}


@dataclass(frozen=True)
class IndexConfig:
    state: str
    assignment: tuple[tuple[str, str], ...]               # ((fips, "R1"), ...); counties absent are excluded
    region_names: tuple[tuple[str, str], ...] = (("R1", "Region 1"), ("R2", "Region 2"), ("R3", "Region 3"),
                                                 ("R4", "Region 4"))
    base_year: int = DEFAULT_BASE_YEAR
    weighted: bool = False
    pop_source: str = "atlas_total"
    pop_year: int | None = None                          # None -> the index base year
    mode: str = DEFAULT_MODE                             # "impute" (D-44) | "exclude" | "lower" | "mid" | "upper"
    forecast_2024: bool = True
    inference: str = DEFAULT_INFERENCE                   # CR2 (D-55) | WCB | placebo (choose by the placebo test)
    eval_years: tuple[int, int] = (2017, 2024)           # predictive check: forecast years
    wcb_draws: int = WCB_DRAWS
    placebo_reps: int = PLACEBO_REPS
    placebo_draws: int = PLACEBO_DRAWS
    mi_imputations: int = MI_IMPUTATIONS                 # used when mode == "impute"
    sti_forecast: str = DEFAULT_STI_FORECAST             # 2024 STI values: "ml" (D-45, by region) | "ols" (D-25)
    region_source: RegionSource | None = None            # set only when the regions were suggested (D-86)

    def __post_init__(self):
        # One spelling per method (D-55): regressions() picks the CR2 table only for exactly "CR2", so the CLI's "cr2"
        # used to return the WCB table labelled "cr2". # R: match.arg(toupper(inference), ...)
        canon = {m.lower(): m for m in INFERENCE_METHODS}.get(str(self.inference).lower())
        if canon is None:
            raise ValueError(f"inference must be one of {INFERENCE_METHODS}, not {self.inference!r}")
        object.__setattr__(self, "inference", canon)

    @property
    def regions(self) -> dict[str, list[str]]:
        out = {r: [] for r in REGIONS}
        for f, r in self.assignment:
            out.setdefault(r, []).append(f)
        return {r: sorted(v) for r, v in out.items() if v}

    @property
    def names(self) -> dict[str, str]:
        return dict(self.region_names)

    def region_label(self, r: str) -> str:
        n = self.names.get(r, "")
        return f"{r} {n}".strip() if n and n != r else r

    @property
    def pop_year_used(self) -> int:
        return self.pop_year or self.base_year

    def as_record(self) -> dict:
        d = asdict(self)
        d["assignment"] = {r: v for r, v in self.regions.items()}
        d["region_names"] = self.names
        d["pop_year"] = self.pop_year_used
        if self.region_source is None:                   # D-86: absent, as before, when no suggestion was used
            d.pop("region_source")
        return d


# =====================================================================================================================
# Rates, with the 2024 STI forecast
# =====================================================================================================================
@functools.lru_cache(maxsize=32)
def state_rates(state: str, mode: str, forecast_2024: bool) -> pd.DataFrame:
    """fips, geography, disease, year, rate (the analysis rate), rate_lwr, rate_upr, cases, obs_status, is_bound,
    is_estimate. STIs 2000-2023, HIV 2008-2024; 2024 STIs forecast as in STI_index_v2.r when forecast_2024."""
    df = data.state_frame(state, mode)
    df = df[df["disease"].isin(MEASURE_ORDER)].copy()
    hiv = df["disease"].isin(HIV_MEASURES)
    df = df[(hiv & df["year"].between(2008, 2024)) | (~hiv & df["year"].between(2000, 2023))]
    out = df[["fips", "county", "disease", "year", "rate_used", "cases", "obs_status", "is_bound", "population"]]
    out = out.rename(columns={"rate_used": "rate"}).assign(rate_lwr=np.nan, rate_upr=np.nan, is_estimate=False)
    if forecast_2024:
        out = pd.concat([out, forecast_sti_2024(out)], ignore_index=True)
    return out.sort_values(["disease", "fips", "year"]).reset_index(drop=True)


def index_rates(cfg: IndexConfig, mode: str | None = None) -> pd.DataFrame:
    """The rates an index run uses: state_rates, with the 2024 STI values from the forecaster fitted region by region
    when cfg.sti_forecast is "ml" (stif/sti_forecast.py, D-45), else the pooled OLS of D-25."""
    mode = cfg.mode if mode is None else mode
    from . import sti_forecast as sf
    if not sf.uses_ml(cfg):
        return state_rates(cfg.state, mode, cfg.forecast_2024)
    base = state_rates(cfg.state, mode, False)
    out = pd.concat([base, sf.ml_forecasts(cfg.state, sf.region_key(cfg))["forecasts"]], ignore_index=True)
    return out.sort_values(["disease", "fips", "year"]).reset_index(drop=True)


def forecast_sti_2024(rates: pd.DataFrame) -> pd.DataFrame:
    """One OLS per STI, pooled over the state's counties, of the rate on the prior-year rate (2015-2023), predicted
    for 2024 from 2023 with a 95% prediction interval, floored at zero (R: predict(lm(rate ~ lag_rate), interval =
    "prediction"))."""
    rows = []
    for j in STIS:
        d = rates[rates["disease"] == j].sort_values(["fips", "year"])
        d = d.assign(lag_rate=d.groupby("fips")["rate"].shift(1))
        fit = d[(d["year"] >= STI_FORECAST_FIT_START) & d["rate"].notna() & d["lag_rate"].notna()]
        new = d[d["year"] == 2023]
        if len(fit) < 3 or new.empty:
            continue
        X = np.column_stack([np.ones(len(fit)), fit["lag_rate"]])
        beta, *_ = np.linalg.lstsq(X, fit["rate"].to_numpy(), rcond=None)
        resid = fit["rate"].to_numpy() - X @ beta
        dof = len(fit) - 2
        s2 = resid @ resid / dof
        XtXi = np.linalg.inv(X.T @ X)
        x0 = np.column_stack([np.ones(len(new)), new["rate"]])
        pred = x0 @ beta
        se = np.sqrt(s2 * (1 + np.einsum("ij,jk,ik->i", x0, XtXi, x0)))
        t = stats.t.ppf(0.975, dof)
        rows.append(pd.DataFrame({
            "fips": new["fips"].to_numpy(), "county": new["county"].to_numpy(), "disease": j, "year": 2024,
            "rate": np.maximum(pred, 0), "rate_lwr": np.maximum(pred - t * se, 0),
            "rate_upr": np.maximum(pred + t * se, 0), "cases": np.nan, "obs_status": "estimate",
            "is_bound": False, "population": np.nan, "is_estimate": True}))
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame(columns=rates.columns)


# =====================================================================================================================
# Population weights
# =====================================================================================================================
def pop_weights(state: str, source: str, year: int, among: tuple[str, ...] | None = None) -> tuple[pd.Series, list[str]]:
    """Fixed county weights P_i for the state: the chosen source and year; the nearest available year of that source
    if the year is absent; AtlasPlus-implied total population for any county the source lacks. Returns (P, notes).

    Every county of the state gets a weight (the statewide base uses them all, D-12). `among` (the assigned counties)
    only sharpens the note: a code that exists in AtlasPlus but not in that ACS vintage (Connecticut's planning regions
    before 2022, its legacy counties after) matters to the reader only if it is in a region."""
    p = data.population()
    p = p[p["state"] == state]
    notes = []
    src = p[p["source"] == source]
    if src.empty:
        notes.append(f"{POP_SOURCES.get(source, source)} has no rows for this state; used AtlasPlus-implied totals.")
        source, src = "atlas_total", p[p["source"] == "atlas_total"]
    years = np.sort(src["year"].unique())
    use = int(years[np.argmin(np.abs(years - year))])
    if use != year:
        notes.append(f"{POP_SOURCES.get(source, source)} has no {year} values; used {use}.")
    w = src[src["year"] == use].set_index("fips")["population"]
    fb = p[(p["source"] == "atlas_total")]
    fb_years = np.sort(fb["year"].unique())
    fb = fb[fb["year"] == int(fb_years[np.argmin(np.abs(fb_years - year))])].set_index("fips")["population"]
    missing = sorted(set(fb.index) - set(w.index))
    if missing:
        w = pd.concat([w, fb.loc[missing]])
        inside = [f for f in missing if among is None or f in set(among)]
        if inside:
            notes.append(f"{len(inside)} {'assigned ' if among is not None else ''}counties missing from the source "
                         f"were weighted by AtlasPlus-implied totals: {', '.join(inside)}.")
    return w.astype(float), notes


# =====================================================================================================================
# Indexes
# =====================================================================================================================
def _wmean(v: pd.Series, w: pd.Series | None) -> float:
    ok = v.notna()
    if w is not None:
        ok &= w.notna()
    if not ok.any():
        return np.nan
    if w is None:
        return float(v[ok].mean())
    return float(np.average(v[ok], weights=w[ok]))


@functools.lru_cache(maxsize=32)
def compute(cfg: IndexConfig) -> dict:
    """Everything the tab and the report need for one configuration (cached per configuration). Under multiple
    imputation (mode "impute", the default) every estimate is computed on each completed panel and pooled; with no
    suppressed HIV county-year to impute, that is the published-data analysis."""
    from . import sti_forecast as sf
    info = sf.info(cfg)                     # the 2024 STI forecasts come first: they are inputs to everything below
    if cfg.mode == "impute":
        out = compute_mi(cfg)
        if out is not None:
            out["sti_forecast"] = info
            return out
    res = _compute_published(cfg)
    if cfg.mode == "impute":
        res["mi"] = {"M": 0, "draws": pd.DataFrame(), "diagnostics": pd.DataFrame(), "note":
                     "No assigned county has a suppressed HIV count, so there is nothing to impute: the estimates are "
                     "the published-data ones."}
        res["imputed_keys"] = frozenset()
    res["sti_forecast"] = info
    return res


def _compute_published(cfg: IndexConfig) -> dict:
    watchdog.beat("indexes and regressions")
    rates = index_rates(cfg)
    weights, wnotes = pop_weights(cfg.state, cfg.pop_source, cfg.pop_year_used, tuple(f for f, _ in cfg.assignment))
    ci = county_index(cfg, rates, weights if cfg.weighted else None)
    ri = region_index(ci, weights if cfg.weighted else None)
    regs = regressions(cfg, ci, weights)
    return {"cfg": cfg, "rates": rates, "county_index": ci, "region_index": ri, "weights": weights,
            "weight_notes": wnotes, "zero_base_note": zero_base_note(ci, cfg), **regs,
            "missing": missing_cells(cfg, ci, regs["results"], regs["main_sample"])}


# =====================================================================================================================
# Multiple imputation of suppressed HIV counts (D-44; stif/imputation.py; Methods M2)
# =====================================================================================================================
def compute_mi(cfg: IndexConfig) -> dict | None:
    """compute() with every suppressed HIV count of an assigned county multiply imputed.

    Imputation: one negative binomial per region and HIV measure with county effects, year effects and the three STI
    indexes, suppressed counts censored to 1-4, M draws by data augmentation (imputation.impute_state). Analysis: the
    whole published-data pipeline (index, base, regressions, CR2, robustness, cross-sections) on each completed
    panel. Pooling: slopes, standard errors, intervals and p-values by Rubin's rules with Barnard-Rubin df (the
    complete-data df are CR2's Satterthwaite df, the same in every imputation because the design does not change);
    R², robustness slopes, cross-sections and the county and regional indexes are computed on each completed panel
    and then averaged over imputations. That order matters: an index is divided by an imputed base-year average, so it
    is not linear in the counts, and a slope is linear in its completed, normalised outcome, not in the counts. The wild bootstrap and the placebo test have no standard multiple-imputation pooling, so inference here
    is CR2 pooled by Rubin's rules; they remain available in exclude mode. Returns None when nothing is suppressed.
    """
    rates0 = index_rates(cfg, "exclude")
    weights, wnotes = pop_weights(cfg.state, cfg.pop_source, cfg.pop_year_used, tuple(f for f, _ in cfg.assignment))
    P = weights if cfg.weighted else None
    ci0 = county_index(cfg, rates0, P)
    M = int(cfg.mi_imputations)
    draws, diag = imp.impute_state(cfg, ci0, M, np.random.default_rng(MI_SEED))
    if draws.empty:
        return None
    end = 2024 if cfg.forecast_2024 else 2023
    samples = {f"2008-{end}": end} if end == 2023 else {"2008-2024": 2024, "2008-2023": 2023}
    main_sample = next(iter(samples))
    designs = list(itertools.product(samples.items(), HIV_MEASURES, STIS, list(cfg.regions)))
    fits, fits_fe, robs, xs, stack, hiv_series, county_hiv = [], [], [], [], [], [], []
    ci_m = None
    for m in range(M):
        watchdog.beat(f"multiple imputation: completed panel {m + 1} of {M}")
        ci_m = county_index(cfg, imp.complete(rates0, draws, m), P)
        wide_m = index_wide(ci_m)
        for (sample, last), hiv, sti, r in designs:
            watchdog.beat()
            d = get_panel(wide_m, r, hiv, sti, last, P)
            if len(d) < 3:
                continue
            fits.append({"m": m, "sample": sample, "hiv": hiv, "sti": sti, "region": r, **inf.ols_summary(d),
                         **inf.cr2_inference(d)})
            fits_fe.append({"m": m, "sample": sample, "hiv": hiv, "sti": sti, "region": r,   # two-way FE (D-60)
                            **inf.ols_summary(d, county_fe=True), **inf.cr2_inference(d, county_fe=True)})
        robs.append(_robust_parts(cfg, wide_m, P, samples[main_sample]).assign(m=m))
        xs.append(cross_section(cfg, wide_m, P).assign(m=m))
        stack.append(ci_m[["rate", "w", "w_state", "base", "base_state"]].to_numpy(float))
        # the regional HIV index of this completed panel, for the Index OLS time-series models (D-50)
        hiv_series.append(region_index(ci_m[ci_m["disease"].isin(HIV_MEASURES)], P)[
            ["region", "disease", "year", "w_bar"]].assign(m=m))
        # the county HIV index of this completed panel, for the pooled county-year OLS (D-53)
        county_hiv.append(ci_m.loc[ci_m["disease"].isin(HIV_MEASURES) & ci_m["w"].notna(),
                                   ["fips", "disease", "year", "w"]].assign(m=m))
    F = pd.DataFrame(fits)
    results = pool_results(F, M)
    ci = ci_m.copy()
    with warnings.catch_warnings():  # cells missing in every imputation (never imputed) stay NaN, as they should
        warnings.filterwarnings("ignore", "Mean of empty slice", RuntimeWarning)
        ci[["rate", "w", "w_state", "base", "base_state"]] = np.nanmean(np.stack(stack), axis=0)
    ri = region_index(ci, P)
    pub = ci.assign(pub=ci["w"].notna() & ~ci["is_imputed"], imp=ci["w"].notna() & ci["is_imputed"])
    cnt = pub.groupby(["region", "disease", "year"])[["pub", "imp"]].sum().reset_index()
    ri = ri.drop(columns="n_obs").merge(cnt.rename(columns={"pub": "n_obs", "imp": "n_imputed"}),
                                        on=["region", "disease", "year"], how="left")
    wide = index_wide(ci)
    X = pd.concat(xs, ignore_index=True)
    cross = (X.groupby(["hiv", "sti", "region", "year"], sort=False)
             .agg(counties=("counties", "first"), slope=("slope", "mean"), r=("r", "mean"),
                  sti_estimated=("sti_estimated", "first")).reset_index()) if len(X) else X
    mean_counts = draws[["fips", "disease", "year"]].assign(m0=draws.filter(regex=r"^m\d+$").mean(axis=1))
    rates = imp.complete(rates0, mean_counts, 0)
    keys = frozenset(zip(draws["fips"], draws["disease"], draws["year"].astype(int)))
    return {"cfg": cfg, "rates": rates, "county_index": ci, "region_index": ri, "weights": weights,
            "weight_notes": wnotes, "zero_base_note": zero_base_note(ci, cfg),
            "results_cr2": results, "results_wcb": pd.DataFrame(columns=results.columns), "results": results,
            "results_twfe": pool_results(pd.DataFrame(fits_fe), M), "method": "CR2", "main_sample": main_sample, "samples": samples, "placebo": None, "choice": None,
            "robustness": pool_robustness(pd.concat(robs, ignore_index=True)), "cross_section": cross,
            "wide": wide, "missing": missing_cells(cfg, ci, results, main_sample), "imputed_keys": keys,
            "mi": {"M": M, "draws": draws, "diagnostics": diag, "per_imputation": F,
                   "region_hiv": pd.concat(hiv_series, ignore_index=True),
                   "county_hiv": pd.concat(county_hiv, ignore_index=True)}}


def pool_results(F: pd.DataFrame, M: int) -> pd.DataFrame:
    """Rubin's rules per design: slope, CR2 standard error, Barnard-Rubin df, interval and p; R² averaged; lambda
    (the between-imputation share of the slope's total variance, not the share of counts imputed) and the Monte Carlo SE of the pooled slope."""
    rows = []
    for k, g in F.groupby(["sample", "hiv", "sti", "region"], sort=False):
        r = imp.rubin(g["slope"], g["se"] ** 2, g["df"].iat[0])
        ols = imp.rubin(g["slope"], g["se_ols"] ** 2, max(g["n"].iat[0] - 2, 1))
        rows.append({"sample": k[0], "hiv": k[1], "sti": k[2], "region": k[3], "n": int(g["n"].iat[0]),
                     "counties": int(g["counties"].iat[0]), "slope": r["est"], "r2_partial": g["r2_partial"].mean(),
                     "r2_full": g["r2_full"].mean(), "se_ols": ols["se"], "p_ols": ols["p"], "se": r["se"],
                     "df": r["df"], "p": r["p"], "ci_l": r["ci_l"], "ci_u": r["ci_u"], "method": "CR2",
                     "mi_lambda": r["lambda"], "mi_mc_se": r["mc_se"], "mi_imputations": M})
    return pd.DataFrame(rows)


def _robust_parts(cfg, wide, P, last) -> pd.DataFrame:
    """robustness() on one completed panel, in long form so that every slope can be averaged over imputations."""
    rows = []
    for hiv, sti, r in itertools.product(HIV_MEASURES, STIS, cfg.regions):
        d = get_panel(wide, r, hiv, sti, last, P)
        if len(d) < 3:
            continue
        key = {"hiv": hiv, "sti": sti, "region": r}
        rows += [{**key, "kind": "slope", "geography": "", "county": "", "value": _slope(d)},
                 {**key, "kind": "no_fe", "geography": "", "county": "",
                  "value": inf.ols_summary(d.assign(geography="all"))["slope"]}]
        if d["geography"].nunique() < 2:
            continue
        rows.append({**key, "kind": "county_fe", "geography": "", "county": "",
                     "value": inf.ols_summary(d.assign(year=d["geography"]))["slope"]})
        for g in d["geography"].unique():
            rows.append({**key, "kind": "loo", "geography": g, "county": d.loc[d["geography"] == g, "county"].iat[0],
                         "value": _slope(d[d["geography"] != g])})
    return pd.DataFrame(rows, columns=["hiv", "sti", "region", "kind", "geography", "county", "value"])


def pool_robustness(R: pd.DataFrame) -> pd.DataFrame:
    """robustness()'s table from the imputation-averaged slopes (the leave-one-out range over the averaged slopes)."""
    pooled = R.groupby(["hiv", "sti", "region", "kind", "geography", "county"], sort=False)["value"].mean().reset_index()
    rows = []
    for (hiv, sti, r), g in pooled.groupby(["hiv", "sti", "region"], sort=False):
        val = {k: g.loc[g["kind"] == k, "value"] for k in ("slope", "no_fe", "county_fe")}
        base = {"hiv": hiv, "sti": sti, "region": r, "slope": float(val["slope"].iat[0]),
                "slope_no_fe": float(val["no_fe"].iat[0])}
        loo = g[(g["kind"] == "loo") & np.isfinite(g["value"])]
        if val["county_fe"].empty:
            rows.append({**base, "slope_county_fe": np.nan, "loo_min": np.nan, "loo_max": np.nan, "loo_county": ""})
            continue
        infl = loo.loc[(loo["value"] - base["slope"]).abs().idxmax()] if len(loo) else None
        rows.append({**base, "slope_county_fe": float(val["county_fe"].iat[0]),
                     "loo_min": loo["value"].min() if len(loo) else np.nan,
                     "loo_max": loo["value"].max() if len(loo) else np.nan,
                     "loo_county": infl["county"] if infl is not None else ""})
    return pd.DataFrame(rows)


def mi_warnings(res: dict) -> list[str]:
    """One plain sentence for each imputation model whose fit is not to be trusted (audit A04, D-81): final-draw IRLS
    fits that did not converge even with the Newton fallback (D-82), or a covariance with a negative eigenvalue beyond
    rounding. Empty when every model is clean, and for runs made before D-81 (no such diagnostics). What D-82 changed
    in a model is in mi_adjustments.
    # R: subset(diagnostics, fits_unconverged > 0 | v_indefinite > 0)"""
    dg = (res.get("mi") or {}).get("diagnostics")
    if dg is None or dg.empty or "fits_unconverged" not in dg:
        return []
    cfg, out = res["cfg"], []
    for _, q in dg[dg["n_suppressed"] > 0].iterrows():
        bad = []
        if q["fits_unconverged"] > 0:
            bad.append(f"{int(q['fits_unconverged'])} of {int(q['fits'])} final model fits did not converge")
        if q["v_indefinite"] > 0:
            bad.append(f"{int(q['v_indefinite'])} coefficient covariances were not positive semi-definite")
        if bad:
            out.append(f"{cfg.region_label(q['region'])}, {LABEL[q['hiv']]}: " + "; ".join(bad) + ". The "
                       f"{int(q['n_suppressed'])} imputed county-years of this model are less reliable than the "
                       "others; compare with 'Exclude suppressed counts'.")
    return out


def mi_adjustments(res: dict) -> list[str]:
    """One sentence per imputation model that D-82 changed: separated published zeros left out, Newton fallbacks, a
    linear trend in place of year effects. Information, not a warning: each makes the model fit as it should.
    # R: subset(diagnostics, n_separated > 0 | fits_newton + grid_newton > 0 | trend_by_positives)"""
    dg = (res.get("mi") or {}).get("diagnostics")
    if dg is None or dg.empty or "fits_newton" not in dg:
        return []
    cfg = res["cfg"]
    return [f"{cfg.region_label(q['region'])}, {LABEL[q['hiv']]}: " + "; ".join(ph) + "."
            for _, q in dg[dg["n_suppressed"] > 0].iterrows() if (ph := imp.adjustment_phrases(q))]


def mi_table_num(res: dict) -> NumTable | None:
    """The imputation model behind each region x HIV measure: suppressed county-years imputed, the mean imputed
    count, the dispersion, the STI coefficients (log-rate change per index unit; median and 95% of draws) and the
    largest between-imputation share of a slope's total variance (lambda, over the three STIs)."""
    mi = res.get("mi") or {}
    dg = mi.get("diagnostics")
    if dg is None or dg.empty or "mean_imputed" not in dg:
        return None
    cfg, rs = res["cfg"], res["results"]
    rs = rs[rs["sample"] == res["main_sample"]]
    rows = []
    for _, q in dg[dg["n_suppressed"] > 0].iterrows():
        lam = rs.loc[(rs["region"] == q["region"]) & (rs["hiv"] == q["hiv"]), "mi_lambda"]
        row = {"Region": cfg.region_label(q["region"]), "HIV measure": LABEL[q["hiv"]],
               "Imputed": int(q["n_suppressed"]), "Mean count": q["mean_imputed"], "Dispersion": q["alpha"],
               "Max lambda": float(lam.max()) if lam.notna().any() else np.nan,
               "Unconverged": q.get("fits_unconverged", np.nan), "Zeros left out": q.get("n_separated", np.nan)}
        for s in STIS:
            for k in ("median", "lo", "hi"):
                row[f"{s} {k}"] = q.get(f"g_{s}_{k}", np.nan)
        rows.append(row)
    if not rows:
        return None
    cols = [("Region", "text", "Region"), ("HIV measure", "text", "HIV measure"),
            ("Imputed", "fixed", "Imputed", 0), ("Mean count", "fixed", "Mean count", 2),
            ("Dispersion", "fixed", "Dispersion", 3)]
    cols += [(f"g {LABEL[s].split(' ')[0].lower()}", "ci", f"{s} median", f"{s} lo", f"{s} hi", 3, "-")
             for s in STIS]
    cols.append(("Max λ", "fixed", "Max lambda", 2))
    if "fits_unconverged" in dg:                                     # D-81; runs made before it lack the columns
        cols += [("Unconverged", "fixed", "Unconverged", 0), ("Zeros left out", "fixed", "Zeros left out", 0)]
    return NumTable(pd.DataFrame(rows), cols)


def county_index(cfg: IndexConfig, rates: pd.DataFrame, P: pd.Series | None) -> pd.DataFrame:
    """w_ijtR = y_ijt / ybar_jR,b and s_ijt = y_ijt / ybar_j,b (statewide base over all the state's counties)."""
    region = pd.Series(dict(cfg.assignment), name="region")
    b = cfg.base_year
    base_rows = rates[rates["year"] == b]
    pw = None if P is None else base_rows["fips"].map(P)
    state_base = base_rows.groupby("disease").apply(
        lambda g: _wmean(g["rate"], None if pw is None else pw.loc[g.index]), include_groups=False)
    ci = rates[rates["fips"].isin(region.index)].copy()
    ci["region"] = ci["fips"].map(region)
    ci["pw"] = ci["fips"].map(P) if P is not None else 1.0
    bb = ci[ci["year"] == b]
    base = bb.groupby(["region", "disease"]).apply(
        lambda g: _wmean(g["rate"], None if P is None else g["pw"]), include_groups=False).rename("base")
    ci = ci.join(base, on=["region", "disease"])
    ci["base_state"] = ci["disease"].map(state_base)
    # A zero base (every county's base-year rate published as 0, as for HIV diagnoses in small states) leaves the
    # index undefined: w is missing, never infinite (D-30).
    ci["w"] = ci["rate"] / ci["base"].where(ci["base"] > 0)
    ci["w_state"] = ci["rate"] / ci["base_state"].where(ci["base_state"] > 0)
    return ci.reset_index(drop=True)


def missing_cells(cfg: IndexConfig, ci: pd.DataFrame, results: pd.DataFrame, main_sample: str) -> pd.DataFrame:
    """Every HIV x STI x assigned-region design with no slope in the main sample, and why (figures and captions).

    Reasons, in order: an index undefined because its base-year mean is 0 (D-30); no published rates for a measure in
    the region; otherwise fewer than three county-years with both indexes.
    """
    m = results[(results["sample"] == main_sample) & results["slope"].notna()] if len(results) else results
    have = set(zip(m["hiv"], m["sti"], m["region"])) if len(m) else set()
    base = ci.groupby(["region", "disease"])["base"].first()
    has_w = ci.groupby(["region", "disease"])["w"].apply(lambda s: bool(s.notna().any()))
    rows = []
    for hiv, sti, r in itertools.product(HIV_MEASURES, STIS, list(cfg.regions)):
        if (hiv, sti, r) in have:
            continue
        why = []
        for j in (hiv, sti):
            b = base.get((r, j), np.nan)
            if pd.notna(b) and b <= 0:
                why.append(f"the {LABEL[j]} index is undefined (its {cfg.base_year} base-year mean is 0)")
            elif not has_w.get((r, j), False):
                why.append(f"no published {LABEL[j]} rates")
        rows.append({"hiv": hiv, "sti": sti, "region": r,
                     "reason": "; ".join(why) or "fewer than three county-years with both indexes"})
    return pd.DataFrame(rows, columns=["hiv", "sti", "region", "reason"])


def missing_note(res: dict, hiv: str | None = None) -> str:
    """Sentences naming the designs with no estimate, grouped by reason ('' when every design has one)."""
    miss = res.get("missing")
    if miss is None or miss.empty:
        return ""
    if hiv is not None:
        miss = miss[miss["hiv"] == hiv]
    cfg, out = res["cfg"], []
    for (h, reason), g in miss.groupby(["hiv", "reason"], sort=False):
        regs = [cfg.region_label(r) for r in REGIONS if r in set(g["region"])]
        stis = [s for s in STIS if s in set(g["sti"])]
        what = LABEL[h] if len(stis) == len(STIS) else f"{LABEL[h]} on {', '.join(LABEL[s] for s in stis)}"
        out.append(f"No estimate for {what} in {', '.join(regs)}: {reason}.")
    return " ".join(out)


def scatter_regions(res: dict, hiv: str) -> list[str]:
    """Assigned regions with at least one county-year where the HIV index and some STI index are both observed."""
    wide = res["wide"]
    if hiv not in wide:
        return []
    out = []
    for r in res["cfg"].regions:
        d = wide[wide["region"] == r]
        if any(s in d and (d[hiv].notna() & d[s].notna()).any() for s in STIS):
            out.append(r)
    return out


def scatter_points(res: dict, hiv: str, sti: str, region: str) -> pd.DataFrame:
    """County-years behind one slope, exactly as the regression sees them: the main sample's years, and both indexes
    as differences from the region's mean that year (population-weighted means in a weighted run), so the slope is
    sum(w x y) / sum(w x^2), the line through the origin (Frisch-Waugh-Lovell). Columns fips, county, year, x, y and
    w (the county's weight, mean 1; all 1 when unweighted)."""
    cols = ["fips", "county", "year", "x", "y", "w", "imputed"]
    cfg = res["cfg"]
    last = int(str(res["main_sample"])[-4:])
    d = get_panel(res["wide"], region, hiv, sti, last, res["weights"] if cfg.weighted else None)
    if d.empty:
        return pd.DataFrame(columns=cols)
    yr, w = d["year"].to_numpy(), d["w"].to_numpy(float)
    keys = res.get("imputed_keys") or frozenset()
    return pd.DataFrame({"fips": d["geography"], "county": d["county"], "year": d["year"],
                         "x": inf.demean(d["x"].to_numpy(float), yr, w),
                         "y": inf.demean(d["y"].to_numpy(float), yr, w), "w": w,
                         "imputed": [(f, hiv, int(t)) in keys for f, t in zip(d["geography"], d["year"])]})[cols]


def main_slope(res: dict, hiv: str, sti: str, region: str) -> float:
    m = res["results"]
    q = m[(m["sample"] == res["main_sample"]) & (m["hiv"] == hiv) & (m["sti"] == sti) & (m["region"] == region)]
    return float(q["slope"].iat[0]) if len(q) else np.nan


def performance_rows(pc: pd.DataFrame, cfg: IndexConfig) -> pd.DataFrame:
    """Index-performance designs in reading order: region R1 to R4, then HIV diagnoses before HIV prevalence, then
    chlamydia, gonorrhea, syphilis; one row per design with both skills (missing when not estimable)."""
    rows = [{"region": r, "hiv": h, "sti": s} for r in cfg.regions for h in HIV_MEASURES for s in STIS]
    out = pd.DataFrame(rows, columns=["region", "hiv", "sti"])
    if len(pc):
        w = pc.pivot_table(index=["region", "hiv", "sti"], columns="weighting", values="skill").reset_index()
        out = out.merge(w, on=["region", "hiv", "sti"], how="left")
    for c in ("unweighted", "population-weighted"):
        if c not in out:
            out[c] = np.nan
    return out


def unavailable_note(res: dict, hiv: str, regions: list[str]) -> str:
    """'Data are not available for R1, R2: <reason>.' for regions left out of a figure for an HIV measure."""
    if not regions:
        return ""
    cfg, miss = res["cfg"], res.get("missing")
    reasons = []
    if miss is not None and len(miss):
        q = miss[(miss["hiv"] == hiv) & miss["region"].isin(regions)]
        reasons = list(dict.fromkeys(q["reason"]))
    return (f"Data are not available for {', '.join(cfg.region_label(r) for r in regions)}"
            + (f": {'; '.join(reasons)}." if reasons else "."))


def gap_bridges(years, values, positive: bool = True) -> tuple[np.ndarray, list, list, list]:
    """A trend line drawn only through reported years (D-34, D-42).

    Reported years are joined by a solid line with a dot at each; a year with no reported value is a gap, and a
    dashed bridge joins the last reported point before each interior gap to the first after it, so the line neither
    drops nor jumps to an imputed value. With `positive` (log axes) a value <= 0 is also a gap (log 0 = -inf); on a
    linear axis (`positive=False`) a published 0 is reported and drawn.

    Returns the drawable values (NaN in the gaps, so solid lines break there), the x and y of the dashed bridges
    (None-separated), and the gap years. `years` must be consecutive (reindex first).
    # R: ok <- is.finite(v) & (!positive | v > 0); i <- which(ok); k <- which(diff(i) > 1)
    #    bridges: x = years[i[k]], xend = years[i[k + 1]]  (geom_segment(linetype = "dashed"))
    """
    x = np.asarray(years)
    y = np.asarray(values, dtype=float)
    ok = np.isfinite(y) & ((y > 0) if positive else True)
    bx, by, gaps = [], [], []
    idx = np.flatnonzero(ok)
    for a, b in zip(idx[:-1], idx[1:]):
        if b - a > 1:
            bx += [x[a], x[b], None]
            by += [y[a], y[b], None]
            gaps += [int(v) for v in x[a + 1:b]]
    return np.where(ok, y, np.nan), bx, by, gaps


def no_index_regions(ri: pd.DataFrame, cfg: IndexConfig, measure: str) -> list[str]:
    """Assigned regions with no positive regional index in any year for a measure (nothing to draw)."""
    d = ri[(ri["disease"] == measure) & (ri["w_bar"] > 0)]
    return [r for r in cfg.regions if r not in set(d["region"])]


def zero_base_note(ci: pd.DataFrame, cfg: IndexConfig) -> str:
    """One sentence naming the region x measure cells whose base-year mean is zero (index undefined), or ''."""
    z = ci.groupby(["region", "disease"])["base"].first()
    z = z[z.notna() & (z <= 0)]
    if z.empty:
        return ""
    by = {}
    for (r, j) in z.index:
        by.setdefault(LABEL.get(j, j), []).append(cfg.region_label(r))
    parts = "; ".join(f"{j} in {', '.join(rs)}" for j, rs in by.items())
    return (f"The {cfg.base_year} base-year mean is zero for {parts}: every county with a published rate that "
            "year had a rate of 0, so the index (rate ÷ base) is undefined there and those cells are left out of the index, the "
            "regressions and the figures. A later base year, or including suppressed cells as bounds, may define it.")


def region_index(ci: pd.DataFrame, P: pd.Series | None) -> pd.DataFrame:
    rows = []
    for (r, j, t), g in ci.groupby(["region", "disease", "year"]):
        pw = None if P is None else g["pw"]
        rows.append({"region": r, "disease": j, "year": int(t), "w_bar": _wmean(g["w"], pw),
                     "w_state_bar": _wmean(g["w_state"], pw), "n_obs": int(g["w"].notna().sum()),
                     "n_counties": len(g), "n_bound": int(g["is_bound"].sum()), "base": g["base"].iat[0],
                     "base_state": g["base_state"].iat[0], "is_estimate": bool(g["is_estimate"].any())})
    return pd.DataFrame(rows)


def index_wide(ci: pd.DataFrame) -> pd.DataFrame:
    """One row per county-year, a column of w per measure (kept, all missing, when the measure's index is undefined)."""
    w = ci.pivot_table(index=["region", "fips", "county", "year"], columns="disease", values="w")
    return w.reindex(columns=sorted(set(ci["disease"]))).reset_index()


def get_panel(wide: pd.DataFrame, region: str, hiv: str, sti: str, max_year: int, P: pd.Series | None):
    if hiv not in wide or sti not in wide:
        return pd.DataFrame(columns=["geography", "county", "year", "y", "x", "w"])
    d = wide[(wide["region"] == region) & (wide["year"] <= max_year)]
    d = pd.DataFrame({"geography": d["fips"], "county": d["county"], "year": d["year"], "y": d[hiv],
                      "x": d[sti]}).dropna()
    d["w"] = 1.0 if P is None else d["geography"].map(P).fillna(np.nan)
    d = d.dropna(subset=["w"])
    if P is not None and len(d):
        d["w"] = d["w"] / d["w"].mean()
    return d.reset_index(drop=True)


# =====================================================================================================================
# Regressions, inference choice, robustness, cross-section
# =====================================================================================================================
def regressions(cfg: IndexConfig, ci: pd.DataFrame, P_all: pd.Series) -> dict:
    P = P_all if cfg.weighted else None
    wide = index_wide(ci)
    end = 2024 if cfg.forecast_2024 else 2023
    samples = {f"2008-{end}": end} if end == 2023 else {"2008-2024": 2024, "2008-2023": 2023}
    regions = list(cfg.regions)
    rng = np.random.default_rng(SEED)
    shared, cr2, wcb = [], [], []
    for (sample, last), hiv, sti, r in itertools.product(samples.items(), HIV_MEASURES, STIS, regions):
        watchdog.beat(f"regressions: {r}, {LABEL[hiv]} on {LABEL[sti]} ({sample})")
        d = get_panel(wide, r, hiv, sti, last, P)
        key = {"sample": sample, "hiv": hiv, "sti": sti, "region": r}
        if len(d) < 3:
            continue
        o = inf.ols_summary(d)
        shared.append({**key, **o})
        cr2.append({**key, **o, **inf.cr2_inference(d), "method": "CR2"})
        wcb.append({**key, **o, **inf.wcb_inference(d, cfg.wcb_draws, rng), "method": "WCB"})
    res_cr2, res_wcb = pd.DataFrame(cr2), pd.DataFrame(wcb)

    placebo_tab, choice = None, None
    if cfg.inference == "placebo":
        placebo_tab = run_placebo(cfg, wide, P)
        choice = {"rej_cr2_mean": placebo_tab["rej_cr2"].mean(), "rej_cr2_max": placebo_tab["rej_cr2"].max(),
                  "rej_wcb_mean": placebo_tab["rej_wcb"].mean(), "rej_wcb_max": placebo_tab["rej_wcb"].max(),
                  "mad_cr2": (placebo_tab["rej_cr2"] - 0.05).abs().mean(),
                  "mad_wcb": (placebo_tab["rej_wcb"] - 0.05).abs().mean()}
        choice["chosen"] = "CR2" if choice["mad_cr2"] <= choice["mad_wcb"] else "WCB"
        method = choice["chosen"]
    else:
        method = cfg.inference
    best = res_cr2 if method == "CR2" else res_wcb
    main_sample = next(iter(samples))
    return {"results_cr2": res_cr2, "results_wcb": res_wcb, "results": best, "method": method,
            "results_twfe": twfe_regressions(cfg, wide, samples, P, method),
            "main_sample": main_sample, "samples": samples, "placebo": placebo_tab, "choice": choice,
            "robustness": robustness(cfg, wide, P, samples[main_sample]),
            "cross_section": cross_section(cfg, wide, P),
            "wide": wide}


def twfe_regressions(cfg: IndexConfig, wide: pd.DataFrame, samples: dict, P, method: str) -> pd.DataFrame:
    """The same 24 designs per sample with county and year fixed effects (two-way, D-60), a default output beside the
    year-effects regressions: w_HIV(i,t) = a_i + g_t + b w_STI(i,t) + e, clustered by county, with the run's
    inference method (CR2, or the WCB when that is the method or the placebo test chose it). The bootstrap draws come
    from their own stream (SEED + 2), so every year-effects bootstrap result is unchanged by adding them.
    # R: lm(y ~ x + factor(year) + factor(county), weights = w); clubSandwich::coef_test(vcov = "CR2", cluster = county)
    """
    rng = np.random.default_rng(SEED + 2)
    rows = []
    for (sample, last), hiv, sti, r in itertools.product(samples.items(), HIV_MEASURES, STIS, list(cfg.regions)):
        watchdog.beat(f"two-way fixed effects: {r}, {LABEL[hiv]} on {LABEL[sti]} ({sample})")
        d = get_panel(wide, r, hiv, sti, last, P)
        if len(d) < 3:
            continue
        key = {"sample": sample, "hiv": hiv, "sti": sti, "region": r}
        o = inf.ols_summary(d, county_fe=True)
        if method == "WCB":
            rows.append({**key, **o, **inf.wcb_inference(d, cfg.wcb_draws, rng, county_fe=True), "method": "WCB"})
        else:
            rows.append({**key, **o, **inf.cr2_inference(d, county_fe=True), "method": "CR2"})
    return pd.DataFrame(rows)


def run_placebo(cfg: IndexConfig, wide: pd.DataFrame, P) -> pd.DataFrame:
    rng = np.random.default_rng(SEED + 1)
    rows = []
    for hiv, sti, r in itertools.product(HIV_MEASURES, STIS, cfg.regions):
        watchdog.beat(f"placebo test: {r}, {LABEL[hiv]} on {LABEL[sti]}")
        sub = wide[wide["region"] == r]
        if hiv not in sub or sti not in sub:
            continue
        pan = pd.DataFrame({"geography": sub["fips"], "year": sub["year"], "y": sub[hiv], "x": sub[sti]})
        pan["w"] = 1.0 if P is None else pan["geography"].map(P)
        if pan["geography"].nunique() < 3:
            continue
        rows.append({"region": r, "hiv": hiv, "sti": sti,
                     **inf.placebo(pan, cfg.placebo_reps, cfg.placebo_draws, rng)})
    return pd.DataFrame(rows)


def _slope(d: pd.DataFrame) -> float:
    return inf.ols_summary(d)["slope"] if len(d) > 2 else np.nan


def robustness(cfg, wide, P, last) -> pd.DataFrame:
    rows = []
    for hiv, sti, r in itertools.product(HIV_MEASURES, STIS, cfg.regions):
        watchdog.beat(f"robustness: {r}, {LABEL[hiv]} on {LABEL[sti]}")
        d = get_panel(wide, r, hiv, sti, last, P)
        if len(d) < 3:
            continue
        base = {"hiv": hiv, "sti": sti, "region": r, "slope": _slope(d),
                "slope_no_fe": inf.ols_summary(d.assign(geography="all"))["slope"]}
        if d["geography"].nunique() < 2:
            rows.append({**base, "slope_county_fe": np.nan, "loo_min": np.nan, "loo_max": np.nan, "loo_county": ""})
            continue
        fe = d.assign(year=d["geography"])          # county fixed effects in place of year fixed effects
        loo = {g: _slope(d[d["geography"] != g]) for g in d["geography"].unique()}
        loo = {g: v for g, v in loo.items() if np.isfinite(v)}
        infl = max(loo, key=lambda g: abs(loo[g] - base["slope"])) if loo else ""
        name = d.loc[d["geography"] == infl, "county"].iat[0] if infl else ""
        rows.append({**base, "slope_county_fe": inf.ols_summary(fe)["slope"],
                     "loo_min": min(loo.values()) if loo else np.nan, "loo_max": max(loo.values()) if loo else np.nan,
                     "loo_county": name})
    return pd.DataFrame(rows)


def cross_section(cfg, wide, P) -> pd.DataFrame:
    years = [2023, 2024] if cfg.forecast_2024 else [2022, 2023]
    rows = []
    for hiv, sti, r, yr in itertools.product(HIV_MEASURES, STIS, cfg.regions, years):
        d = get_panel(wide, r, hiv, sti, 2024, P)
        d = d[d["year"] == yr]
        if len(d) < 3:
            continue
        w = d["w"].to_numpy()
        x, y = d["x"].to_numpy(), d["y"].to_numpy()
        mx, my = np.average(x, weights=w), np.average(y, weights=w)
        sxy = np.sum(w * (x - mx) * (y - my))
        sxx, syy = np.sum(w * (x - mx) ** 2), np.sum(w * (y - my) ** 2)
        rows.append({"hiv": hiv, "sti": sti, "region": r, "year": yr, "counties": len(d),
                     "slope": sxy / sxx if sxx > 0 else np.nan,
                     "r": sxy / np.sqrt(sxx * syy) if sxx > 0 and syy > 0 else np.nan,
                     "sti_estimated": yr == 2024 and cfg.forecast_2024})
    return pd.DataFrame(rows)


# =====================================================================================================================
# STI forecast back-test (Table A1) and the predictive check (weighted vs unweighted)
# =====================================================================================================================
def forecast_backtest(state: str, mode: str) -> pd.DataFrame:
    """Predict each of the last three STI years from earlier years only: prior-year OLS (the 2024 method), repeat last
    year, county linear trend (R: backtest_one in STI_outputs_v2.r)."""
    r = state_rates(state, mode, False)
    obs = r[r["disease"].isin(STIS) & r["rate"].notna()].sort_values(["disease", "fips", "year"]).copy()
    obs["lag_rate"] = obs.groupby(["disease", "fips"])["rate"].shift(1)
    last = int(obs["year"].max())
    rows = []
    for target, j in itertools.product(range(last - 2, last + 1), STIS):
        test = obs[(obs["disease"] == j) & (obs["year"] == target) & obs["lag_rate"].notna()]
        train = obs[(obs["disease"] == j) & obs["year"].between(STI_FORECAST_FIT_START, target - 1)
                    & obs["lag_rate"].notna()]
        if len(test) == 0 or len(train) < 3:
            continue
        b = np.polyfit(train["lag_rate"], train["rate"], 1)
        lag_pred = np.maximum(np.polyval(b, test["lag_rate"]), 0)
        trend = []
        for f in test["fips"]:
            t = obs[(obs["disease"] == j) & (obs["fips"] == f) & obs["year"].between(STI_FORECAST_FIT_START,
                                                                                     target - 1)]
            trend.append(max(np.polyval(np.polyfit(t["year"], t["rate"], 1), target), 0) if len(t) > 1 else np.nan)
        trend = np.array(trend)
        rows.append({"disease": j, "target": target,
                     "Prior-year model (used)": np.mean(np.abs(lag_pred - test["rate"])),
                     "Repeat last year": np.mean(np.abs(test["lag_rate"] - test["rate"])),
                     "County linear trend": np.nanmean(np.abs(trend - test["rate"].to_numpy())),
                     "Bias, prior-year model": np.mean(lag_pred - test["rate"]), "Mean rate": test["rate"].mean()})
    out = pd.DataFrame(rows)
    if out.empty:
        return out
    out = out.groupby("disease").mean(numeric_only=True).drop(columns="target").reset_index()
    out["Disease"] = out["disease"].map(LABEL)
    return out[["Disease", "Mean rate", "Prior-year model (used)", "Repeat last year", "County linear trend",
                "Bias, prior-year model"]]


def predictive_check(cfg: IndexConfig) -> pd.DataFrame:
    """Rolling-origin one-step forecasts of each county's HIV rate through its index, unweighted vs weighted.

    For each forecast year t in the evaluation period: fit (W)LS of w^HIV_{i,s} on w^HIV_{i,s-1} and w^STI_{i,s-1}
    over the region's county-years s <= t-1, predict w^HIV_{i,t}, convert to a rate with the region's HIV base, and
    compare with the published rate. The benchmark is the naive w^HIV_{i,t-1}. Skill = 1 - RMSE / RMSE_naive. Errors
    are on the rate scale, so the two weighting configurations (different bases) are compared on the same footing.
    """
    rates = index_rates(cfg)
    if cfg.mode == "impute":
        mi = compute(cfg).get("mi") or {}
        draws = mi.get("draws")
        if draws is not None and len(draws):
            # Each completed panel is refitted; the model is scored on published rates only (D-03). The pooled skill
            # is the mean over the first MI_PREDICTIVE imputations (each takes a rolling refit per year).
            parts = [_predictive(cfg, imp.complete(rates, draws, m), rates).assign(m=m)
                     for m in range(min(mi["M"], MI_PREDICTIVE))]
            pc = pd.concat(parts, ignore_index=True)
            return (pc.groupby(["weighting", "region", "hiv", "sti"], sort=False)
                    .agg(n=("n", "first"), rmse_model=("rmse_model", "mean"), rmse_naive=("rmse_naive", "mean"),
                         skill=("skill", "mean")).reset_index())
    return _predictive(cfg, rates, rates)


def _predictive(cfg: IndexConfig, rates: pd.DataFrame, published: pd.DataFrame) -> pd.DataFrame:
    """predictive_check on one panel: fitted on `rates`, scored against `published` (the same frame except under
    multiple imputation, where `rates` is a completed panel)."""
    P, _ = pop_weights(cfg.state, cfg.pop_source, cfg.pop_year_used)
    t0, t1 = cfg.eval_years
    rows = []
    actual = published.set_index(["fips", "disease", "year"])["rate"]
    for weighted in (False, True):
        ci = county_index(cfg, rates, P if weighted else None)
        wide = index_wide(ci)
        base = ci.drop_duplicates(["region", "disease"]).set_index(["region", "disease"])["base"]
        for hiv, sti, r in itertools.product(HIV_MEASURES, STIS, cfg.regions):
            watchdog.beat(f"index performance: {r}, {LABEL[hiv]} on {LABEL[sti]}"
                          f"{', weighted' if weighted else ''}")
            if hiv not in wide or sti not in wide:
                continue
            d = wide[wide["region"] == r][["fips", "year", hiv, sti]].sort_values(["fips", "year"])
            d["y_lag"] = d.groupby("fips")[hiv].shift(1)
            d["x_lag"] = d.groupby("fips")[sti].shift(1)
            d["pw"] = d["fips"].map(P) if weighted else 1.0
            errs_m, errs_n, ww = [], [], []
            for t in range(t0, t1 + 1):
                tr = d[(d["year"] <= t - 1)].dropna(subset=[hiv, "y_lag", "x_lag", "pw"])
                te = d[(d["year"] == t)].dropna(subset=["y_lag", "x_lag"])
                if len(tr) < 5 or te.empty:
                    continue
                X = np.column_stack([np.ones(len(tr)), tr["y_lag"], tr["x_lag"]])
                sw = np.sqrt(tr["pw"].to_numpy())
                beta, *_ = np.linalg.lstsq(X * sw[:, None], tr[hiv].to_numpy() * sw, rcond=None)
                pred_w = np.column_stack([np.ones(len(te)), te["y_lag"], te["x_lag"]]) @ beta
                b = base.get((r, hiv), np.nan)
                act = np.array([actual.get((f, hiv, t), np.nan) for f in te["fips"]])
                ok = np.isfinite(act) & np.isfinite(pred_w)
                errs_m += list((np.maximum(pred_w, 0) * b - act)[ok])
                errs_n += list((te["y_lag"].to_numpy() * b - act)[ok])
                ww += list(te["pw"].to_numpy()[ok] if weighted else np.ones(ok.sum()))
            if not errs_m:
                continue
            em, en, wv = np.array(errs_m), np.array(errs_n), np.array(ww)
            rm, rn = np.sqrt(np.average(em ** 2, weights=wv)), np.sqrt(np.average(en ** 2, weights=wv))
            rows.append({"weighting": "population-weighted" if weighted else "unweighted", "region": r, "hiv": hiv,
                         "sti": sti, "n": len(em), "rmse_model": rm, "rmse_naive": rn,
                         "skill": 1 - rm / rn if rn > 0 else np.nan})
    return pd.DataFrame(rows)


# =====================================================================================================================
# Report tables (Paper STI Index Tables 1-3)
# =====================================================================================================================
def table1_num(res: dict) -> NumTable:
    """Base-year regional means per 100,000, with observed / assigned counties (numbers + display rule)."""
    cfg = res["cfg"]
    ri = res["region_index"]
    t = ri[ri["year"] == cfg.base_year]
    rows = []
    for r in cfg.regions:
        row = {"Region": cfg.region_label(r) + f" ({len(cfg.regions.get(r, []))})"}
        for j in MEASURE_ORDER:
            q = t[(t["region"] == r) & (t["disease"] == j)]
            row[f"{LABEL[j]}"] = float(q["base"].iat[0]) if len(q) else np.nan
            row[f"{LABEL[j]} observed"] = int(q["n_obs"].iat[0]) if len(q) else 0
            row[f"{LABEL[j]} counties"] = int(q["n_counties"].iat[0]) if len(q) else len(cfg.regions.get(r, []))
        rows.append(row)
    cols = [("Region", "text", "Region")] + [(LABEL[j], "count", LABEL[j], f"{LABEL[j]} observed",
                                              f"{LABEL[j]} counties", 1) for j in MEASURE_ORDER]
    return NumTable(pd.DataFrame(rows), cols)


def table1(res: dict) -> pd.DataFrame:
    return table1_num(res).display()


def table2_num(res: dict, which: str = "results") -> NumTable | None:
    """Slope [95% interval] and partial R² by HIV measure x region x STI; every assigned region keeps its rows.
    `which`: "results" (year fixed effects, the paper's model) or "results_twfe" (county and year fixed effects, D-60;
    R² is then the within-county-and-year share)."""
    cfg = res["cfg"]
    tab = res.get(which)
    if tab is None or tab.empty:
        return None
    m = tab[tab["sample"] == res["main_sample"]]
    if m.empty:
        return None
    rows = []
    for hiv in HIV_MEASURES:
        for r in cfg.regions:
            s = m[(m["hiv"] == hiv) & (m["region"] == r)]
            row = {"HIV measure": LABEL[hiv],
                   "Region (counties)": f"{cfg.region_label(r)} ({s['counties'].max() if len(s) else len(cfg.regions[r])})"}
            for sti in STIS:
                q = s[s["sti"] == sti]
                for k in ("slope", "ci_l", "ci_u", "r2_partial"):
                    row[f"{LABEL[sti]} {k}"] = float(q[k].iat[0]) if len(q) else np.nan
            row["county-years min"] = int(s["n"].min()) if len(s) else 0
            row["county-years max"] = int(s["n"].max()) if len(s) else 0
            rows.append(row)
    cols = [("HIV measure", "text", "HIV measure"), ("Region (counties)", "text", "Region (counties)")]
    for sti in STIS:
        L = LABEL[sti]
        cols += [(L, "ci", f"{L} slope", f"{L} ci_l", f"{L} ci_u", 2, "no estimate"),
                 (R2_LABEL[sti], "fixed", f"{L} r2_partial", 2)]
    cols.append(("County-years", "range", "county-years min", "county-years max"))
    return NumTable(pd.DataFrame(rows), cols)


def table2_df_num(res: dict, which: str = "results") -> NumTable | None:
    """Beside Table 2: each design's CR2 Satterthwaite degrees of freedom and, under multiple imputation, its fraction
    of missing information lambda (audit A20, D-80). Both are already in the results; nothing is recomputed. None when
    no design has a df (the wild bootstrap reports none).
    # R: tidyr::pivot_wider(res, id_cols = c(hiv, region), names_from = sti, values_from = c(df, mi_lambda))"""
    cfg = res["cfg"]
    tab = res.get(which)
    if tab is None or tab.empty or "df" not in tab or not tab["df"].notna().any():
        return None
    m = tab[tab["sample"] == res["main_sample"]]
    if m.empty or not m["df"].notna().any():
        return None
    lam = "mi_lambda" in m and m["mi_lambda"].notna().any()
    rows = []
    for hiv in HIV_MEASURES:
        for r in cfg.regions:
            s = m[(m["hiv"] == hiv) & (m["region"] == r)]
            row = {"HIV measure": LABEL[hiv],
                   "Region (counties)": f"{cfg.region_label(r)} ({s['counties'].max() if len(s) else len(cfg.regions[r])})"}
            for sti in STIS:
                q = s[s["sti"] == sti]
                row[f"{LABEL[sti]} df"] = float(q["df"].iat[0]) if len(q) else np.nan
                if lam:
                    row[f"{LABEL[sti]} lambda"] = float(q["mi_lambda"].iat[0]) if len(q) else np.nan
            rows.append(row)
    cols = [("HIV measure", "text", "HIV measure"), ("Region (counties)", "text", "Region (counties)")]
    for sti in STIS:
        L = LABEL[sti]
        cols.append((f"{L} df", "fixed", f"{L} df", 1))
        if lam:
            cols.append((f"{L} λ", "fixed", f"{L} lambda", 2))
    return NumTable(pd.DataFrame(rows), cols)


def table2(res: dict, which: str = "results") -> pd.DataFrame:
    t = table2_num(res, which)
    return pd.DataFrame() if t is None else t.display()


def twfe_facts(res: dict) -> dict:
    """How the two-way model compares with the year-effects model on the main sample (D-60): designs estimated, how many
    keep the sign, how many intervals exclude zero, and the median ratio of the slopes."""
    a, b = res["results"], res.get("results_twfe")
    if b is None or b.empty or a.empty:
        return {}
    k = ["sample", "hiv", "sti", "region"]
    m = a[a["sample"] == res["main_sample"]].merge(b, on=k, suffixes=("", "_fe"))
    m = m[(m["counties"] > 1) & m["slope"].notna() & m["slope_fe"].notna()]
    if m.empty:
        return {}
    ok = m["slope"].abs() > 0
    return {"n": len(m), "same_sign": int((np.sign(m["slope"]) == np.sign(m["slope_fe"])).sum()),
            "n_sig": int(((m["ci_l_fe"] > 0) | (m["ci_u_fe"] < 0)).sum()),
            "n_sig_year": int(((m["ci_l"] > 0) | (m["ci_u"] < 0)).sum()),
            "median_ratio": float((m.loc[ok, "slope_fe"] / m.loc[ok, "slope"]).median()) if ok.any() else np.nan}


def table3_num(res: dict) -> NumTable:
    """Statewide-base index (2 decimals) by year and region."""
    t = table3(res)
    return NumTable(t, [("Year", "cell", "Year"), ("Region", "text", "Region")]
                    + [(c, "fixed", c, 2) for c in t.columns[2:]])


def table3(res: dict) -> pd.DataFrame:
    cfg = res["cfg"]
    ri = res["region_index"]
    years = [cfg.base_year, 2023] + ([2024] if cfg.forecast_2024 else [])
    t = ri[ri["year"].isin(years)]
    out = t.pivot_table(index=["year", "region"], columns="disease", values="w_state_bar").reindex(
        columns=list(MEASURE_ORDER))
    out.columns = [LABEL[c] for c in out.columns]
    out = out.reset_index()
    out["Region"] = out["region"].map(cfg.region_label)
    return out.drop(columns="region").rename(columns={"year": "Year"})[["Year", "Region", *[LABEL[c] for c in
                                                                                           MEASURE_ORDER]]]


def summary_facts(res: dict) -> dict:
    """Numbers behind the report's auto-written summary (Paper STI Index 'Summary' bullets)."""
    m = res["results"][res["results"]["sample"] == res["main_sample"]]
    m = m[m["counties"] > 1]
    rob = res["robustness"]
    sig = (m["ci_l"] > 0) | (m["ci_u"] < 0)
    out = {"n_designs": len(m), "n_positive": int((m["slope"] > 0).sum()), "n_sig": int(sig.sum())}
    for hiv in HIV_MEASURES:
        mm = m[m["hiv"] == hiv]
        out[f"n_sig_{hiv}"] = int(((mm["ci_l"] > 0) | (mm["ci_u"] < 0)).sum())
        out[f"n_{hiv}"] = len(mm)
        out[f"r2_range_{hiv}"] = (mm["r2_partial"].min(), mm["r2_partial"].max()) if len(mm) else (np.nan, np.nan)
    if len(rob):
        ok = rob["slope_county_fe"].notna() & (rob["slope"].abs() > 0)
        ratio = (rob.loc[ok, "slope_county_fe"] / rob.loc[ok, "slope"])
        out["fe_median_ratio"] = float(ratio.median()) if ok.any() else np.nan
        out["fe_n_negative"] = int((rob.loc[ok, "slope_county_fe"] < 0).sum())
        out["fe_n_shrink"] = int((rob.loc[ok, "slope_county_fe"].abs() < rob.loc[ok, "slope"].abs()).sum())
        out["fe_n"] = int(ok.sum())
        out["influential"] = rob["loo_county"].value_counts().head(3).to_dict()
    samples = list(res["samples"])
    if len(samples) == 2:
        a = res["results"][res["results"]["sample"] == samples[0]].set_index(["hiv", "sti", "region"])["slope"]
        b = res["results"][res["results"]["sample"] == samples[1]].set_index(["hiv", "sti", "region"])["slope"]
        diff = (a - b).abs().dropna()
        out["slope_change_2024_median"] = float(diff.median()) if len(diff) else np.nan
        out["slope_change_2024_max"] = float(diff.max()) if len(diff) else np.nan
    by_sti = {}
    for sti in STIS:
        mm = m[m["sti"] == sti]
        by_sti[sti] = {hiv: [r for r in mm.loc[(mm["hiv"] == hiv) & ((mm["ci_l"] > 0) | (mm["ci_u"] < 0)),
                                               "region"]] for hiv in HIV_MEASURES}
    out["by_sti"] = by_sti
    return out
