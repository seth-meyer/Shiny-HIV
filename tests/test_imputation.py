"""Multiple imputation of suppressed HIV counts (stif/imputation.py; DECISIONS D-44; Methods M2).

# R: testthat::test_that() blocks; the sampler's R equivalent is MASS::glm.nb plus dnbinom-based draws.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from scipy import stats

from conftest import needs_data


def test_truncated_draws_stay_in_the_interval_and_match_the_distribution():
    from stif import imputation as imp
    rng = np.random.default_rng(1)
    d = imp.draw_truncated_nb(np.full(40000, 1.5), 1e-8, rng)
    assert d.min() >= 1 and d.max() <= 4
    p = stats.poisson.pmf(imp.K, 1.5)
    assert np.allclose(np.bincount(d, minlength=5)[1:] / len(d), p / p.sum(), atol=0.01)
    big = imp.draw_truncated_nb(np.full(20000, 500.0), 0.05, rng)         # far above the interval: mostly 3-4
    q = stats.nbinom.pmf(imp.K, 20, 20 / 520)
    assert big.min() >= 1 and big.max() <= 4
    assert np.allclose(np.bincount(big, minlength=5)[1:] / len(big), q / q.sum(), atol=0.01)


def test_negative_binomial_fit_recovers_a_known_model():
    from stif import imputation as imp
    rng = np.random.default_rng(3)
    n = 4000
    Z = np.column_stack([np.ones(n), rng.normal(size=n)])
    off = np.log(rng.uniform(50, 500, n))
    mu = np.exp(Z @ np.array([-3.0, 0.4]) + off)
    y = rng.negative_binomial(1 / 0.2, 1 / (1 + 0.2 * mu)).astype(float)
    b, V, _, alpha, _ = imp.nb_fit(y, Z, off)
    assert np.allclose(b, [-3.0, 0.4], atol=0.06) and 0.15 < alpha < 0.25


def test_rubin_without_missing_information_is_the_complete_data_answer():
    from stif import imputation as imp
    r = imp.rubin(np.full(20, 0.3), np.full(20, 0.01), 5.0)
    assert np.isclose(r["lambda"], 0, atol=1e-12) and np.isclose(r["se"], 0.1) and np.isclose(r["df"], 5.0)
    assert np.isclose(r["ci_u"], 0.3 + stats.t.ppf(0.975, 5.0) * 0.1)
    r2 = imp.rubin(np.array([0.1, 0.5, 0.3, 0.7]), np.full(4, 0.01), 5.0)       # between variance widens and cuts df
    assert r2["se"] > 0.1 and 0 < r2["df"] < 5 and 0 < r2["lambda"] < 1


def test_mixture_interval_of_identical_components_is_the_t_interval():
    from stif import imputation as imp
    lo, hi = imp.mixture_interval(np.zeros(5), np.full(5, 0.04), 10)
    assert np.isclose(hi, 0.2 * stats.t.ppf(0.975, 10)) and np.isclose(lo, -hi)


@pytest.fixture(scope="module")
def ca_mi():
    from stif import pipeline, sti_index as si
    cfg_mi = pipeline.default_index_config("CA", inference="CR2", mi_imputations=6)
    cfg_ex = pipeline.default_index_config("CA", inference="CR2", mode="exclude")
    return si.compute(cfg_mi), si.compute(cfg_ex)


@needs_data
def test_imputation_fills_only_suppressed_hiv_counts(ca_mi):
    from stif import imputation as imp
    mi, ex = ca_mi
    draws = mi["mi"]["draws"]
    assert mi["mi"]["M"] == 6 and len(draws) == mi["mi"]["diagnostics"]["n_suppressed"].sum()
    assert draws.filter(regex=r"^m\d+$").isin([1, 2, 3, 4]).all().all()
    sup = ex["county_index"]
    sup = sup[sup["disease"].isin(["hiv_diagnoses", "hiv_prevalence"]) & (sup["obs_status"].astype(str) == "suppressed")
              & (sup["population"] > 0)]
    assert set(zip(sup["fips"], sup["disease"], sup["year"].astype(int))) == set(mi["imputed_keys"])
    c = mi["county_index"].merge(ex["county_index"], on=["fips", "disease", "year"], suffixes=("_mi", "_ex"))
    pub = c["rate_ex"].notna()
    assert np.allclose(c.loc[pub, "rate_mi"], c.loc[pub, "rate_ex"])                  # published values never change
    filled = c[c["is_imputed"]]
    k = filled["rate_mi"] * filled["population_mi"] / 1e5                             # mean imputed count
    assert ((k >= 1 - 1e-9) & (k <= 4 + 1e-9)).all()
    comp = imp.complete(ex["rates"], draws, 0)
    assert int(comp["is_imputed"].sum()) == len(draws)


@needs_data
def test_designs_with_nothing_imputed_keep_their_published_data_interval(ca_mi):
    mi, ex = ca_mi
    m = mi["results"].merge(ex["results"], on=["sample", "hiv", "sti", "region"], suffixes=("_mi", "_ex"))
    same = m[m["n_mi"] == m["n_ex"]]
    imputed_regions = {(r, h) for _, r, h in
                       mi["mi"]["diagnostics"].loc[mi["mi"]["diagnostics"]["n_suppressed"] > 0,
                                                   ["region", "hiv"]].itertuples()}
    same = same[[(r, h) not in imputed_regions for r, h in zip(same["region"], same["hiv"])]]
    assert len(same)
    for c in ("slope", "se", "ci_l", "ci_u"):
        assert np.allclose(same[f"{c}_mi"], same[f"{c}_ex"], rtol=1e-9, atol=1e-12), c
    assert ((m["mi_lambda"] >= 0) & (m["mi_lambda"] <= 1)).all()


@needs_data
def test_pooled_slope_is_the_slope_through_the_pooled_points(ca_mi):
    """The scatter draws the mean imputed points and the pooled slope; they agree exactly (FWL, linear in y)."""
    from stif import sti_index as si
    mi = ca_mi[0]
    for (hiv, sti, r) in [("hiv_diagnoses", "gonorrhea", "R1"), ("hiv_diagnoses", "chlamydia", "R3")]:
        d = si.scatter_points(mi, hiv, sti, r)
        slope = (d["w"] * d["x"] * d["y"]).sum() / (d["w"] * d["x"] ** 2).sum()
        assert np.isclose(slope, si.main_slope(mi, hiv, sti, r), rtol=1e-9)
        assert d["imputed"].any() or r == "R3"


@needs_data
def test_exclude_mode_is_unchanged_by_the_new_default():
    """The published-data analysis (D-44 keeps it as an option) still gives the report's numbers."""
    import json
    from stif import config, pipeline, sti_index as si
    rec_path = config.REPORTS_DIR / "20261119-185758_sti_index_CA_6b3303d839c8.json"
    if not rec_path.exists():
        pytest.skip("the California base-2010 report record is not in reports/")
    cfg = pipeline.index_config_from_record(json.loads(rec_path.read_text()), mode="exclude", wcb_draws=199)
    r = si.compute(cfg)["results"]
    q = r[(r["sample"] == "2008-2024") & (r["hiv"] == "hiv_diagnoses") & (r["sti"] == "gonorrhea") & (r["region"] == "R3")]
    assert round(float(q["slope"].iat[0]), 4) == 0.2944 and round(float(q["ci_l"].iat[0]), 2) == 0.21


@needs_data
def test_a_region_with_no_positive_count_is_defined_under_imputation_and_honestly_uncertain():
    """Vermont R2-R4 HIV diagnoses publish only zeros and suppressed cells. Exclude mode: zero 2019 base, index
    undefined (D-30). Imputation: a suppressed base-year cell means the true base is positive, so the index exists;
    its slope is identified only by which county-years are zero and which are 1-4, and the pooled interval says so."""
    import dataclasses
    from stif import pipeline, sti_index as si
    cfg = dataclasses.replace(pipeline.default_index_config("VT", inference="CR2"), mi_imputations=6)
    assert cfg.mode == "impute"
    ex = si.compute(dataclasses.replace(cfg, mode="exclude"))
    mi = si.compute(cfg)
    first = lambda r: r[(r["sample"] == r["sample"].iloc[0]) & (r["hiv"] == "hiv_diagnoses")]
    assert first(ex["results"]).empty                                   # D-30 in exclude mode
    got = first(mi["results"])
    assert set(got["region"]) == set(cfg.regions)                        # every region estimated under imputation
    assert (got["mi_lambda"] > 0).all()                                  # all of it rests partly on imputation
    assert ((got["ci_u"] - got["ci_l"]) > 2 * got["slope"].abs()).all()  # and none of it is precise



# ---- D-76: the sampler gives the same imputations on any computer -------------------------------------------------
def test_truncated_weights_are_finite_and_exact_at_the_extremes():
    """Every mu > 0 and alpha in [0, inf] gives finite weights. The Mac's failing row (alpha* = 4e9, mu = 1.07e13; the
    old log1p form gave -inf and the row was drawn as 1) is the logarithmic-series limit 1/k; alpha -> 0 is Poisson;
    in between they are dnbinom's."""
    from stif import imputation as imp
    K = imp.K
    for mu in (1e-13, 0.3, 2.0, 694.0, 1.07e13):
        for a in (0.0, 1e-13, 6e-6, 0.01, 0.3, 20.0, 4e9, np.inf):
            lp = imp.truncated_nb_logweights(np.array([mu]), a)
            assert np.isfinite(lp).all(), (mu, a)
    norm = lambda lp: (lambda p: p / p.sum())(np.exp(lp - lp.max()).ravel())
    assert np.allclose(norm(imp.truncated_nb_logweights(np.array([1.07e13]), 4e9)), (1 / K) / (1 / K).sum())
    for a in (0.0, 1e-13, 1e-9):
        q = stats.poisson.pmf(K, 0.3)
        assert np.allclose(norm(imp.truncated_nb_logweights(np.array([0.3]), a)), q / q.sum(), rtol=1e-8)
    for mu, a in ((2.0, 0.3), (694.0, 0.01), (0.3, 20.0)):
        q = stats.nbinom.pmf(K, 1 / a, 1 / (1 + a * mu))
        assert np.allclose(norm(imp.truncated_nb_logweights(np.array([mu]), a)), q / q.sum(), rtol=1e-10)
    d = imp.draw_truncated_nb(np.full(5000, 1.07e13), 4e9, np.random.default_rng(0))   # not all 1 any more
    assert np.allclose(np.bincount(d, minlength=5)[1:] / 5000, (1 / K) / (1 / K).sum(), atol=0.02)


def _flipping_eigh(monkeypatch):
    orig = np.linalg.eigh

    def eigh(M, *a, **k):
        v, Q = orig(M, *a, **k)
        return v, Q * np.where(np.arange(Q.shape[1]) % 3 == 0, -1.0, 1.0)
    monkeypatch.setattr(np.linalg, "eigh", eigh)


def test_coefficient_draw_does_not_depend_on_eigenvector_signs(monkeypatch):
    """Apple Accelerate and OpenBLAS return eigenvectors with different signs; the symmetric square root
    Q diag(sqrt lambda) Q' is the same either way, and its draws have covariance V."""
    from stif import imputation as imp
    X = np.random.default_rng(0).standard_normal((20, 8))
    A = X.T @ X + np.eye(8)
    a = imp._mvn(np.zeros(8), A, np.random.default_rng(1))
    with monkeypatch.context() as m:
        _flipping_eigh(m)
        b = imp._mvn(np.zeros(8), A, np.random.default_rng(1))
    assert np.array_equal(a, b)
    draws = np.array([imp._mvn(np.zeros(8), A, np.random.default_rng(i)) for i in range(20000)])
    assert np.abs(np.cov(draws.T) - A).max() < 0.05 * np.abs(A).max()


def test_grid_draw_reproduces_a_known_density():
    from stif import imputation as imp
    rng = np.random.default_rng(5)
    g = np.linspace(-1, 1, 41)
    d = np.array([imp.draw_on_grid(g, -0.5 * (g / 0.12) ** 2, rng) for _ in range(20000)])
    assert abs(d.mean()) < 0.005 and abs(d.std() - 0.12) < 0.004                  # sd 0.12 on a step of 0.05
    g = np.linspace(-12, -2, 41)                                                    # linear log density: exact
    x = np.array([imp.draw_on_grid(g, -0.8 * (g + 12), rng) for _ in range(20000)]) + 12
    assert stats.kstest(x, lambda t: -np.expm1(-0.8 * t) / -np.expm1(-8)).pvalue > 0.01
    assert 0 <= imp.draw_on_grid(np.linspace(0, 1, 3), np.array([0.0, 400.0, 800.0]), rng) <= 1   # no overflow


def _county_panel(rng, alpha, counties=30, years=17, level=3.0):
    fips = np.repeat(np.arange(counties), years)
    t = np.tile(np.arange(years), counties)
    a = rng.normal(0, 0.7, counties)
    mu = np.exp(level + a[fips] + 0.02 * (t - 8))
    y = rng.poisson(mu) if alpha == 0 else rng.negative_binomial(1 / alpha, 1 / (1 + alpha * mu))
    Z = np.column_stack([(fips[:, None] == np.arange(counties)).astype(float), (t - 8) / 5.0])
    return y.astype(float), Z, np.zeros(len(y))


def test_dispersion_draw_stays_bounded_at_the_poisson_boundary_and_recovers_alpha():
    """Poisson counts put the dispersion's ML on the lower bound, where the old normal step drew alpha* across 30
    orders of magnitude; the grid draw stays in [-12, 3] and near the Poisson end. Overdispersed counts: it recovers
    alpha."""
    from stif import imputation as imp
    rng = np.random.default_rng(11)
    y, Z, off = _county_panel(rng, 0.0)
    g, lg, _ = imp.log_alpha_density(y, Z, off, rank=Z.shape[1])
    la = np.array([imp.draw_on_grid(g, lg, rng) for _ in range(4000)])
    assert la.min() >= -12 and la.max() <= 3 and np.quantile(np.exp(la), 0.975) < 0.05
    y, Z, off = _county_panel(rng, 0.3, counties=60)
    g, lg, _ = imp.log_alpha_density(y, Z, off, rank=Z.shape[1])
    la = np.array([imp.draw_on_grid(g, lg, rng) for _ in range(4000)])
    assert 0.22 < np.exp(np.median(la)) < 0.4


def test_imputations_do_not_depend_on_eigenvector_signs(monkeypatch):
    """A whole data-augmentation run (synthetic region, suppressed counts) gives the same draws with flipped
    eigenvector signs: the source of the Mac / Linux difference before D-76."""
    from stif import imputation as imp
    from stif.config import STIS
    rng = np.random.default_rng(4)
    n_c, n_t = 12, 17
    d = pd.DataFrame({"fips": np.repeat([f"{i:05d}" for i in range(n_c)], n_t), "year": np.tile(np.arange(2008, 2025), n_c)})
    d["county"] = d["fips"]
    d["population"] = np.repeat(rng.uniform(2e3, 2e5, n_c), n_t)
    d["cases"] = rng.poisson(d["population"] * 2e-5).astype(float)
    d["obs_status"] = np.where(d["cases"] == 0, "zero", np.where(d["cases"] <= 4, "suppressed", "positive"))
    d.loc[d["obs_status"] == "suppressed", "cases"] = np.nan
    d["rate"] = d["cases"] / d["population"] * 1e5
    for s in STIS:
        d[f"x_{s}"] = rng.normal(size=len(d))
    assert (d["obs_status"] == "suppressed").sum() > 20
    a, _ = imp.impute_frame(d, 4, np.random.default_rng(7), burn=30, thin=3)
    with monkeypatch.context() as m:
        _flipping_eigh(m)
        b, _ = imp.impute_frame(d, 4, np.random.default_rng(7), burn=30, thin=3)
    assert np.array_equal(a, b)


@needs_data
def test_indexes_are_computed_per_completed_panel_then_averaged(ca_mi):
    """Audit residual note R02 (D-83): an HIV index is divided by an imputed base-year average, so it is not linear
    in the counts. The pooled county index must be the mean of the completed-panel indexes (analysis first, pooling
    second), and in California that differs from the index of the mean counts.
    # R: stopifnot(all.equal(pooled$w, dplyr::summarise(per_m, w = mean(w), .by = c(fips, disease, year))$w))"""
    from stif import sti_index as si
    assert 0.5 * (20 / 10 + 20 / 20) == 1.5 and 20 / ((10 + 20) / 2) == 4 / 3   # the auditor's counterexample
    mi = ca_mi[0]
    per_m = mi["mi"]["county_hiv"].groupby(["fips", "disease", "year"])["w"].mean().rename("w_mean").reset_index()
    pooled = mi["county_index"].merge(per_m, on=["fips", "disease", "year"])
    assert len(pooled) > 1000
    assert np.allclose(pooled["w"], pooled["w_mean"], rtol=1e-12, equal_nan=True)
    P = mi["weights"] if mi["cfg"].weighted else None
    at_mean = si.county_index(mi["cfg"], mi["rates"], P)        # the index of the mean imputed counts
    both = pooled.merge(at_mean[["fips", "disease", "year", "w"]], on=["fips", "disease", "year"],
                        suffixes=("", "_at_mean")).dropna(subset=["w", "w_at_mean"])
    gap = (both["w"] - both["w_at_mean"]).abs()
    assert gap.max() > 1e-3                                        # the order matters in this run
