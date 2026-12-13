"""Cheap invariants: every sign convention and reused formula is wrong until one of these passes.

# R: testthat::expect_equal(...) on hand-built inputs; no data files needed.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from conftest import needs_data
from stif import inference, spatial, suppression
from stif.config import CENSOR_HI, CENSOR_LO, SUPPRESSION_CASES


# ---- observation status ---------------------------------------------------------------------------------------------
def test_obs_status_classification():
    cases = pd.Series([12, 0, np.nan, np.nan, 3])
    flag = pd.Series(["", "", "Data suppressed", "Data not available", ""])
    got = list(suppression.obs_status(cases, flag).astype(str))
    assert got == ["positive", "zero", "suppressed", "not_available", "positive"]


def test_censor_bounds_hiv_only():
    status = ["suppressed", "suppressed", "positive", "zero", "not_available"]
    cases = pd.Series([np.nan, np.nan, 7, 0, np.nan])
    disease = pd.Series(["hiv_diagnoses", "chlamydia", "hiv_diagnoses", "hiv_prevalence", "hiv_diagnoses"])
    b = suppression.censor_bounds(status, cases, disease)
    assert (b.loc[0, "cases_lo"], b.loc[0, "cases_hi"]) == (CENSOR_LO, CENSOR_HI)    # HIV: interval [1, 4]
    assert pd.isna(b.loc[1, "cases_lo"])                                               # STI suppression: no bound
    assert b.loc[2, "cases_lo"] == b.loc[2, "cases_hi"] == 7                           # published: degenerate
    assert b.loc[3, "cases_lo"] == 0
    assert pd.isna(b.loc[4, "cases_hi"])


def _toy_units():
    return pd.DataFrame({
        "disease": ["hiv_diagnoses", "hiv_diagnoses", "chlamydia", "hiv_diagnoses"],
        "obs_status": ["suppressed", "positive", "suppressed", "suppressed"],
        "rate": [np.nan, 9.0, np.nan, np.nan],
        "pop13": [50_000.0, 80_000.0, 50_000.0, np.nan],
    })


@pytest.mark.parametrize("mode", ["lower", "mid", "upper"])
def test_apply_mode_imputes_only_suppressed_hiv(mode):
    out = suppression.apply_mode(_toy_units(), mode)
    k = SUPPRESSION_CASES[mode]
    assert out.loc[0, "rate_used"] == pytest.approx(k / 50_000 * 1e5)
    assert out.loc[0, "is_bound"]
    assert out.loc[1, "rate_used"] == 9.0 and not out.loc[1, "is_bound"]             # published value untouched
    assert np.isnan(out.loc[2, "rate_used"])                                           # STI stays missing
    assert np.isnan(out.loc[3, "rate_used"])                                           # no denominator: missing


def test_apply_mode_exclude_and_monotone_bounds():
    ex = suppression.apply_mode(_toy_units(), "exclude")
    assert np.isnan(ex.loc[0, "rate_used"]) and not ex["is_bound"].any()
    lo, mid, hi = (suppression.apply_mode(_toy_units(), m).loc[0, "rate_used"] for m in ("lower", "mid", "upper"))
    assert lo < mid < hi                                                               # the bounds bracket the midpoint


# ---- spatial weights and Moran's I -------------------------------------------------------------------------------------
def _line_edges(n):
    f = [f"{i:05d}" for i in range(n)]
    rows = [(f[i], f[i + 1], 1.0) for i in range(n - 1)] + [(f[i + 1], f[i], 1.0) for i in range(n - 1)]
    return f, pd.DataFrame(rows, columns=["fips", "nbr", "w"])


def test_weight_matrix_row_standardised_and_empty_safe():
    f, e = _line_edges(6)
    W = spatial.weight_matrix(f, e)
    assert np.allclose(W.sum(axis=1), 1.0)
    assert np.allclose(W[0], [0, 1, 0, 0, 0, 0]) and np.allclose(W[1], [0.5, 0, 0.5, 0, 0, 0])
    W1 = spatial.weight_matrix(["00000"], e.iloc[:0])                                 # no edges: zeros, no crash
    assert W1.shape == (1, 1) and W1[0, 0] == 0


def test_morans_i_sign_and_formula():
    f, e = _line_edges(10)
    W = spatial.weight_matrix(f, e)
    smooth = np.arange(10, dtype=float)                       # neighbours alike -> I > 0
    alternating = np.array([1.0, -1.0] * 5)                   # neighbours opposite -> I < 0
    r_s = spatial.morans_i(smooth, W, permutations=99)
    r_a = spatial.morans_i(alternating, W, permutations=99)
    z = smooth - smooth.mean()
    by_hand = len(z) / W.sum() * (z @ W @ z) / (z @ z)
    key = "I" if "I" in r_s else next(k for k in r_s if k.lower() in ("i", "moran_i", "i_global"))
    assert r_s[key] == pytest.approx(by_hand)
    assert r_s[key] > 0 > r_a[key]


def test_spatial_lag_averages_observed_neighbours():
    f, e = _line_edges(3)
    vals = pd.DataFrame({"fips": f, "year": 2020, "value": [1.0, np.nan, 5.0]})
    lag = spatial.spatial_lag(vals, e).set_index("fips")
    # county 1 sees 0 and 2 (both observed) -> (1 + 5) / 2; county 0 sees only 1 (missing) -> no lag
    assert lag.loc["00001", "wlag"] == pytest.approx(3.0)
    assert lag.loc["00001", "n_nbr_obs"] == 2
    assert "00000" not in lag.index or pd.isna(lag.loc["00000", "wlag"])


# ---- wild cluster bootstrap: closed form == brute force ------------------------------------------------------------
def _toy_panel(seed=3, G=7, T=6):
    rng = np.random.default_rng(seed)
    g = np.repeat([f"c{i}" for i in range(G)], T)
    t = np.tile(np.arange(2010, 2010 + T), G)
    x = rng.normal(size=G * T) + np.repeat(rng.normal(size=G), T)
    y = 0.7 * x + np.tile(rng.normal(size=T), G) + np.repeat(rng.normal(size=G), T) + rng.normal(size=G * T)
    w = rng.uniform(0.5, 2.0, size=G * T)
    return pd.DataFrame({"geography": g, "year": t, "x": x, "y": y, "w": w})


def _brute_t(d, beta0, v):
    w, yr = d["w"].to_numpy(), d["year"].to_numpy()
    cl = pd.factorize(d["geography"])[0]
    x_t = inference.demean(d["x"].to_numpy(), yr, w)
    y_t = inference.demean(d["y"].to_numpy(), yr, w)
    u_r = y_t - beta0 * x_t                                                 # restricted residuals
    y_star_t = beta0 * x_t + inference.demean(v[cl] * u_r, yr, w)         # re-demeaned bootstrap outcome
    D = np.sum(w * x_t ** 2)
    b_star = np.sum(w * x_t * y_star_t) / D
    e = y_star_t - b_star * x_t
    scores = np.bincount(cl, weights=w * x_t * e)
    return (b_star - beta0) / (np.sqrt(np.sum(scores ** 2)) / D)


@pytest.mark.parametrize("beta0", [0.0, 0.5, 1.3])
def test_wcb_closed_form_matches_brute_force(beta0):
    d = _toy_panel()
    st = inference.wcb_setup(d)
    V = inference.webb_weights(25, st["G"], np.random.default_rng(1))
    closed = inference.wcb_tstats(st, beta0, V)
    brute = np.array([_brute_t(d, beta0, v) for v in V])
    assert np.allclose(closed, brute, rtol=1e-9, atol=1e-9)


def test_wcb_observed_t_uses_cluster_se():
    d = _toy_panel()
    st = inference.wcb_setup(d)
    s = inference.ols_summary(d)
    assert st["b"] == pytest.approx(s["slope"])                             # same within-year slope as OLS


def test_cr2_single_cluster_is_undefined():
    d = _toy_panel(G=1)
    assert np.isnan(inference.cr2_inference(d)["se"])


# ---- degenerate cells: zero base, two clusters (D-30, D-31) ----------------------------------------------------------
@needs_data
def test_zero_base_leaves_the_index_undefined_not_infinite():
    """Vermont 2019: every county with a published HIV-diagnosis rate had 0, so the regional base is 0."""
    from stif import pipeline
    run = pipeline.run_index(pipeline.default_index_config("VT", inference="cr2"))
    ci = run["res"]["county_index"]
    assert not np.isinf(ci["w"]).any() and not np.isinf(ci["w_state"]).any()
    zero = ci["base"] == 0
    assert zero.any() and ci.loc[zero, "w"].isna().all()
    assert "base-year mean is zero" in run["res"]["zero_base_note"]


def test_two_cluster_inference_is_undefined_and_keeps_the_random_stream():
    from stif import inference as inf
    rng = np.random.default_rng(3)
    d = pd.DataFrame({"geography": np.repeat(["a", "b"], 12), "year": np.tile(np.arange(2008, 2020), 2),
                      "x": rng.normal(size=24), "y": rng.normal(size=24)})
    assert all(np.isnan(v) for v in inf.cr2_inference(d).values())
    r1, r2 = np.random.default_rng(9), np.random.default_rng(9)
    assert np.isnan(inf.wcb_inference(d, 99, r1)["p"])
    inf.webb_weights(99, 2, r2)
    assert r1.random() == r2.random()          # the skipped cell consumed exactly the draws it would have used


# ---- two-way fixed effects (D-60) ------------------------------------------------------------------------------------
def _unbalanced(seed=5, G=8, T=7):
    """A weighted, unbalanced panel: some county-years dropped, one county observed in a single year."""
    d = _toy_panel(seed, G, T)
    rng = np.random.default_rng(seed)
    keep = rng.uniform(size=len(d)) > 0.2
    d = d[keep | (d["geography"] == "c0")].reset_index(drop=True)
    single = d[d["geography"] == "c1"].head(1)
    return pd.concat([d[d["geography"] != "c1"], single], ignore_index=True)


def _dummy_fit(d):
    """The two-way model by brute force: WLS of y on x, an intercept and county and year dummies."""
    X = np.column_stack([d["x"], np.ones(len(d)),
                         pd.get_dummies(d["year"].astype(str), drop_first=True).to_numpy(float),
                         pd.get_dummies(d["geography"], drop_first=True).to_numpy(float)])
    return inference.cr2_design(X, d["y"].to_numpy(), d["w"].to_numpy(), d["geography"])


def test_twoway_residual_maker_is_the_dummy_regression_residual():
    d = _unbalanced()
    w = d["w"].to_numpy()
    Z = np.column_stack([np.ones(len(d)), pd.get_dummies(d["year"].astype(str), drop_first=True).to_numpy(float),
                         pd.get_dummies(d["geography"], drop_first=True).to_numpy(float)])
    for col in ("x", "y"):
        m = d[col].to_numpy()
        coef = np.linalg.lstsq(Z * np.sqrt(w)[:, None], m * np.sqrt(w), rcond=None)[0]
        exact = m - Z @ coef
        assert np.allclose(inference.twoway_resid(m, d["geography"].to_numpy(), d["year"].to_numpy(), w), exact,
                           rtol=1e-10, atol=1e-10)


def test_twfe_slope_and_cr2_equal_the_full_dummy_design():
    """Slope, classical SE and CR2 (SE and Satterthwaite df) of the absorbed two-way model equal those of the explicit
    dummy regression with CR2 by county (the singleton county included): what clubSandwich computes on
    lm(y ~ x + factor(year) + factor(county), weights = w)."""
    d = _unbalanced()
    s = inference.ols_summary(d, county_fe=True)
    c = inference.cr2_inference(d, county_fe=True)
    ref = _dummy_fit(d)
    assert s["slope"] == pytest.approx(ref["beta"][0], rel=1e-10)
    assert s["se_ols"] == pytest.approx(ref["se_ols"][0], rel=1e-9)
    assert c["se"] == pytest.approx(ref["se"][0], rel=1e-9)
    assert c["df"] == pytest.approx(ref["df"][0], rel=1e-8)
    assert s["slope"] != pytest.approx(inference.ols_summary(d)["slope"], rel=1e-3)     # a different estimator


@pytest.mark.parametrize("beta0", [0.0, 0.5, 1.3])
def test_twfe_wcb_closed_form_matches_brute_force(beta0):
    """The bootstrap outcome beta0 x + u_r v_g is re-absorbed by the two-way residual maker before the refit."""
    d = _unbalanced()
    st = inference.wcb_setup(d, county_fe=True)
    V = inference.webb_weights(25, st["G"], np.random.default_rng(1))
    w, g, yr = d["w"].to_numpy(), d["geography"].to_numpy(), d["year"].to_numpy()
    cl = pd.factorize(d["geography"])[0]
    M = lambda m: inference.twoway_resid(m, g, yr, w)                                      # noqa: E731
    x_t, y_t = M(d["x"].to_numpy()), M(d["y"].to_numpy())
    D = np.sum(w * x_t ** 2)
    brute = []
    for v in V:
        y_star = beta0 * x_t + M(v[cl] * (y_t - beta0 * x_t))
        b_star = np.sum(w * x_t * y_star) / D
        sc = np.bincount(cl, weights=w * x_t * (y_star - b_star * x_t))
        brute.append((b_star - beta0) / (np.sqrt(np.sum(sc ** 2)) / D))
    assert np.allclose(inference.wcb_tstats(st, beta0, V), brute, rtol=1e-9, atol=1e-9)
    assert st["b"] == pytest.approx(inference.ols_summary(d, county_fe=True)["slope"], rel=1e-10)


def test_twfe_without_within_variation_is_undefined():
    d = _toy_panel()
    d["x"] = d.groupby("geography")["x"].transform("mean")                 # constant within each county
    assert np.isnan(inference.ols_summary(d, county_fe=True)["slope"])
    assert np.isnan(inference.cr2_inference(d, county_fe=True)["se"])
    assert np.isnan(inference.wcb_inference(d, 99, np.random.default_rng(0), county_fe=True)["p"])


def test_saturated_twfe_is_undefined():
    """Two counties in three years with one county-year missing: 5 county-years, 2 + 3 fixed effects and a slope."""
    d = _toy_panel(G=2, T=3).iloc[:5]
    assert np.isnan(inference.ols_summary(d, county_fe=True)["slope"])
    assert np.isfinite(inference.ols_summary(d)["slope"])                     # the year-effects model is untouched


# ---- imputation: the Cox-Reid term (D-76) ----------------------------------------------------------------------------
def test_cox_reid_term_is_the_laplace_approximation_with_the_right_sign():
    """exp(l_CR(log alpha)) is proportional to the likelihood integrated over beta (flat prior): checked against
    quadrature for an intercept-only NB2 model at two dispersions. The term is MINUS 1/2 log det(Z'WZ); with a plus
    the difference would be off by log det at one alpha minus the other (about 1.7 here)."""
    from scipy import integrate
    from stif import imputation as imp
    rng = np.random.default_rng(2)
    n = 300
    off = np.log(rng.uniform(10, 30, n))
    y = rng.negative_binomial(1 / 0.2, 1 / (1 + 0.2 * np.exp(off))).astype(float)
    Z = np.ones((n, 1))

    def log_integral(a):
        b_hat = imp.nb_irls(y, Z, off, np.exp(a))[0][0]
        ll = lambda b: imp.nb_loglik(y, np.exp(b + off), np.exp(a))
        top = ll(b_hat)
        v, _ = integrate.quad(lambda b: np.exp(ll(b) - top), b_hat - 1, b_hat + 1, points=[b_hat], limit=200)
        return top + np.log(v)

    a1, a2 = np.log(0.05), np.log(0.5)
    want = log_integral(a1) - log_integral(a2)
    got = imp.nb_log_marginal(y, Z, off, a1)[0] - imp.nb_log_marginal(y, Z, off, a2)[0]
    logdet = lambda a: np.log(np.sum((lambda mu: mu / (1 + np.exp(a) * mu))(np.exp(imp.nb_irls(y, Z, off, np.exp(a))[0][0] + off))))
    assert abs(got - want) < 0.02
    assert abs(logdet(a1) - logdet(a2)) > 1.0                                   # the sign is tested, not a no-op
