"""Reproduction against stored outputs of the earlier projects (fixtures copied from them, 2026-11-18):

* hw5_wi_backtest.parquet  - HW5 `cs715-db-shiny.py` back-test, Wisconsin (HIV Ridge, gonorrhea LASSO);
* r_ca_sti_index.parquet, results_*.csv - the Paper STI Index R pipeline (v2 regions, unweighted, base 2019).

The wild cluster bootstrap is stochastic and its R draws are not reproducible in numpy, so only its deterministic
parts (slope, cluster SE) are compared; tests/test_signs_and_invariants.py checks the closed form exactly.

# R: testthat::expect_equal(python_output, read.csv("fixture.csv"), tolerance = 1e-6)
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from conftest import FIXTURES, needs_data

pytestmark = needs_data


# ---- HW5 parity --------------------------------------------------------------------------------------------------
@pytest.mark.parametrize("target,model", [("hiv_diagnoses", "Ridge"), ("gonorrhea", "LASSO")])
def test_hw5_backtest_parity(target, model):
    from stif import forecast as fc
    ref = pd.read_parquet(FIXTURES / "hw5_wi_backtest.parquet")
    ref = ref[(ref["target"] == target) & (ref["model"] == model)]
    spec = fc.Spec.hw5(target)
    pool = fc.pool_counties("WI", "state", (), spec)
    got = fc.run_backtest(pool, spec, models=(model,))["preds"]
    got = got[got["model"] == model]
    m = ref.merge(got, on=["model", "fips", "year"], suffixes=("_hw5", "_stif"), how="outer", indicator=True)
    assert (m["_merge"] == "both").all(), "different county-years forecast"
    for c in ("pred_log", "lo_log", "hi_log"):
        assert np.nanmax(np.abs(m[f"{c}_hw5"] - m[f"{c}_stif"])) < 1e-8, c


# ---- Paper STI Index (R) -----------------------------------------------------------------------------------------
def test_county_index_matches_r(ca_index):
    r = pd.read_parquet(FIXTURES / "r_ca_sti_index.parquet")
    ci = ca_index["res"]["county_index"]
    m = r.merge(ci[["fips", "disease", "year", "rate", "w", "w_state"]], on=["fips", "disease", "year"],
                suffixes=("_r", "_p"))
    assert len(m) == len(r)
    for c in ("rate", "w", "w_state"):
        assert np.nanmax(np.abs(m[f"{c}_r"] - m[f"{c}_p"])) < 1e-9, c


def test_cr2_matches_clubsandwich(ca_index):
    R = pd.read_csv(FIXTURES / "results_cr2.csv")
    P = ca_index["res"]["results_cr2"]
    m = R.merge(P, on=["sample", "hiv", "sti", "region"], suffixes=("_r", "_p"))
    assert len(m) == len(R)
    for c, tol in (("slope", 1e-8), ("r2_partial", 1e-8), ("se", 1e-6), ("df", 1e-4), ("ci_l", 1e-5),
                   ("ci_u", 1e-5)):
        assert np.nanmax(np.abs(m[f"{c}_r"].astype(float) - m[f"{c}_p"].astype(float))) < tol, c


def test_robustness_matches_r(ca_index):
    R = pd.read_csv(FIXTURES / "results_robustness.csv")
    m = R.merge(ca_index["res"]["robustness"], on=["hiv", "sti", "region"], suffixes=("_r", "_p"))
    assert len(m) == len(R)
    for c in ("slope", "slope_no_fe", "slope_county_fe", "loo_min", "loo_max"):
        assert np.nanmax(np.abs(m[f"{c}_r"] - m[f"{c}_p"])) < 1e-8, c


def test_cross_section_matches_r(ca_index):
    R = pd.read_csv(FIXTURES / "results_2024_crosssection.csv")
    m = R.merge(ca_index["res"]["cross_section"], on=["hiv", "sti", "region", "year"], suffixes=("_r", "_p"))
    assert len(m) == len(R)
    assert np.nanmax(np.abs(m["slope_r"] - m["slope_p"])) < 1e-8


def test_sti_forecast_backtest_matches_r():
    from stif import sti_index as si
    R = pd.read_csv(FIXTURES / "tableA1_forecast_backtest.csv")
    P = si.forecast_backtest("CA", "exclude")
    num = [c for c in R.columns if c in P.columns and pd.api.types.is_numeric_dtype(R[c])]
    assert num, "no shared numeric columns"
    assert np.allclose(R[num].to_numpy(float), P[num].to_numpy(float), atol=1e-6)


# ---- index invariants ------------------------------------------------------------------------------------------
def test_base_year_region_index_is_one(ca_index):
    ri = ca_index["res"]["region_index"]
    b = ri[ri["year"] == ca_index["cfg"].base_year]
    assert np.allclose(b["w_bar"].dropna(), 1.0)


def test_base_year_region_index_is_one_weighted():
    from stif import pipeline
    run = pipeline.run_index(pipeline.default_index_config("CA", weighted=True, wcb_draws=199, mode="exclude",
                                                           sti_forecast="ols"))
    ri = run["res"]["region_index"]
    assert np.allclose(ri.loc[ri["year"] == 2019, "w_bar"].dropna(), 1.0)


def test_statewide_base_averages_to_one(ca_index):
    ci = ca_index["res"]["county_index"]
    b = ci[ci["year"] == 2019].groupby("disease")["w_state"].mean()     # all 58 counties assigned
    assert np.allclose(b, 1.0)
