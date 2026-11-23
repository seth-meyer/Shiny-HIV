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

