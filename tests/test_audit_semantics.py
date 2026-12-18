"""Semantic regression tests for the manual audit of 2026-12-14 (audits/; Phase B, 2026-12-17).

Each test pins a behaviour that the corrected manual now describes, so that a later change to the code that would make
the wording false again fails here first (the audit's "an estimator can pass numerical tests while its interpretation
fails"):

- A09: a county that is never suppressed keeps its rate under every suppression setting, but its index moves with the
  setting whenever its region has a suppressed county in the base year (the base-year average is the denominator);
  in a region with no suppressed base-year county it does not move.
- A03: the two uniform endpoint settings are scenarios, not bounds on a slope (the audit's toy counterexample).
- A15: a back-test forecast made at origin T does not change when later years' values change (no leakage).
- A14 / A16: the preferred model is one of the penalised models, never the naive benchmark, and the verdict states
  exp(RMSE) - 1 as a factor on (1 + rate), not as a percentage error.

# R: testthat::test_that() blocks over the same fixtures.
"""
from __future__ import annotations

import itertools
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from conftest import needs_data

LA = "06037"


# ---- A03: endpoint settings do not bound a slope ------------------------------------------------------------------
def test_uniform_endpoints_do_not_bound_an_ols_slope():
    """x = 0..3; counts 5 and 6 published at x = 1, 2; hidden counts a (x = 0), b (x = 3) in 1..4. Both uniform settings
    give +0.1, yet a mixed completion gives -0.8 (sign reversed) and another +1.0."""
    x = np.arange(4.0)
    slope = {(a, b): np.polyfit(x, np.array([a, 5, 6, b], float), 1)[0]
             for a, b in itertools.product(range(1, 5), repeat=2)}
    assert slope[(1, 1)] == pytest.approx(0.1) and slope[(4, 4)] == pytest.approx(0.1)
    assert slope[(4, 1)] == pytest.approx(-0.8) and slope[(1, 4)] == pytest.approx(1.0)
    assert sum(v < 0 for v in slope.values()) == 6


# ---- A09: a published county's index depends on its region's base-year suppression -----------------------------------
@pytest.fixture(scope="module")
def ca_modes():
    """California, preset regions, base year 2010, unweighted: the county index under the lower and upper bounds and
    exclude mode (OLS for the 2024 STI values: they do not enter an HIV index)."""
    from stif import pipeline
    from stif import sti_index as si
    cfg = pipeline.default_index_config("CA", base_year=2010, sti_forecast="ols")
    out = {m: si.county_index(cfg, si.index_rates(cfg, m), None) for m in ("lower", "upper", "exclude")}
    return cfg, out


def _base_rows(ci, cfg):
    return ci[(ci["disease"] == "hiv_diagnoses") & (ci["year"] == cfg.base_year)]


@needs_data
def test_published_county_rate_fixed_but_index_moves_with_the_base(ca_modes):
    cfg, out = ca_modes
    rows = {m: _base_rows(ci, cfg).set_index("fips").loc[LA] for m, ci in out.items()}
    region = rows["lower"]["region"]
    sup = _base_rows(out["exclude"], cfg)
    sup = sup[(sup["region"] == region) & (sup["obs_status"].astype(str) == "suppressed")]
    assert len(sup) > 0, "the test needs a suppressed base-year county in Los Angeles's region"
    assert rows["lower"]["rate"] == rows["upper"]["rate"] == rows["exclude"]["rate"]
    # the hidden counts sit in the denominator: 4 cases gives the LOWEST index for a published county (A09 / A03)
    assert rows["upper"]["w"] < rows["lower"]["w"]


@needs_data
def test_index_unaffected_where_no_base_year_county_is_suppressed(ca_modes):
    cfg, out = ca_modes
    lo, hi = _base_rows(out["lower"], cfg), _base_rows(out["upper"], cfg)
    by_region = lo.assign(sup=lo["obs_status"].astype(str) == "suppressed").groupby("region")["sup"].sum()
    clean = by_region[by_region == 0].index
    assert len(clean) > 0, "the test needs a region with no suppressed base-year county"
    def w(ci):
        keep = ((ci["disease"] == "hiv_diagnoses") & ci["region"].isin(clean)
                & (ci["obs_status"].astype(str) != "suppressed"))
        return ci[keep].set_index(["fips", "year"])["w"].sort_index()

    a, b = w(out["lower"]), w(out["upper"])
    assert len(a) > 0
    pd.testing.assert_series_equal(a, b)


# ---- A15: no leakage from later years into an earlier back-test origin ------------------------------------------------
@needs_data
def test_backtest_origin_does_not_see_later_years(monkeypatch):
    from stif import data
    from stif import forecast as fc
    spec = fc.Spec.hw5("hiv_diagnoses")
    pool = sorted(data.county_names("CA"))
    base = fc.run_backtest(pool, spec)["preds"]
    orig = data.analysis_frame

    def perturbed(*a, **k):
        d = orig(*a, **k).copy()
        m = (d["fips"] == LA) & d["year"].isin([2022, 2023])
        for col in ("rate", "rate_used"):
            d.loc[m, col] = d.loc[m, col] * 10
        return d

    monkeypatch.setattr(data, "analysis_frame", perturbed)
    pert = fc.run_backtest(pool, spec)["preds"]
    k = ["model", "fips", "year"]
    j = base.merge(pert, on=k, suffixes=("_b", "_p"))
    early = j[j["year"] <= 2022]
    assert len(early) > 0
    for c in ("pred_log", "lo_log", "hi_log"):
        np.testing.assert_array_equal(early[f"{c}_b"].to_numpy(), early[f"{c}_p"].to_numpy())
    late = j[j["year"] == 2023]
    assert (late["pred_log_b"] - late["pred_log_p"]).abs().max() > 0, "the perturbation should reach origin 2023"


# ---- A14 / A16: the preferred model and the verdict's wording ---------------------------------------------------------
def test_naive_is_never_preferred_and_the_verdict_names_the_scale():
    from stif import forecast as fc
    from stif.config import NAIVE
    rng = np.random.default_rng(1)
    rows = []
    for m, s in (("Ridge", 0.30), ("LASSO", 0.20), ("Elastic net", 0.25), (NAIVE, 0.05)):
        for y in range(2016, 2022):
            rows.append({"fips": "x", "year": y, "model": m, "err_log": s * rng.choice([-1, 1])})
    err = pd.DataFrame(rows)
    fits = pd.DataFrame({"model": ["Ridge", "LASSO", "Elastic net"], "n_nonzero": [10, 3, 5]})
    pick, reason, _ = fc.choose_model(err, err, fits)
    assert pick == "LASSO"                               # lowest RMSE among the three; naive is lower but not a candidate
    assert "does **not** beat" in reason
    assert "typical error" not in reason and "1 + rate" in reason


# ---- A07: the funnel's chance benchmark allows for suppression -------------------------------------------------------
def _fig_start():
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
    from manual_pages import fig_start
    return fig_start


def test_funnel_chance_benchmark_large_county_unaffected_by_suppression():
    """A county with ~1,000 expected cases always publishes, so conditioning on publication changes nothing."""
    fs = _fig_start()
    exact, shown = fs.chance_outside(13.6, np.array([7_500_000.0]))
    assert shown == pytest.approx(exact, abs=1e-12)
    assert 0.03 < exact < 0.07


def test_funnel_chance_benchmark_small_counties_more_outside_when_shown():
    """Small counties: counts of 1-4 (mostly inside the limits) are hidden, so a county that is shown is more likely
    to be outside than the unconditional probability."""
    fs = _fig_start()
    exact, shown = fs.chance_outside(13.6, np.array([10_000.0, 20_000.0, 30_000.0]))
    assert shown > exact


# ---- A20: degrees of freedom shown, low-df rule, coverage harness (D-80) ------------------------------------------
_CACHE = Path(__file__).resolve().parents[1] / "docs" / "manual_cache" / "california.pkl"
needs_cache = pytest.mark.skipif(not _CACHE.exists(), reason="manual cache not built")


@pytest.fixture(scope="module")
def ca_cache():
    import pickle
    return pickle.load(open(_CACHE, "rb"))


@needs_cache
def test_table2_df_shows_the_results_df_and_lambda(ca_cache):
    from stif import sti_index as si
    res = dict(ca_cache["run"]["res"], cfg=ca_cache["run"]["cfg"])
    nt = si.table2_df_num(res)
    m = res["results"][res["results"]["sample"] == res["main_sample"]]
    r2 = m[(m.region == "R2") & (m.hiv == "hiv_diagnoses") & (m.sti == "gonorrhea")].iloc[0]
    row = nt.data[(nt.data["HIV measure"] == "HIV diagnoses") & nt.data["Region (counties)"].str.startswith("R2")].iloc[0]
    assert row["Gonorrhea df"] == pytest.approx(r2.df) and row["Gonorrhea lambda"] == pytest.approx(r2.mi_lambda)
    no_df = dict(res, results=res["results"].assign(df=np.nan))                 # the wild bootstrap reports no df
    assert si.table2_df_num(no_df) is None


@needs_cache
def test_low_df_rule_names_the_county_that_dominates_the_design(ca_cache):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
    from manual_pages import fig_wrapup as fw
    res, cfg = ca_cache["run"]["res"], ca_cache["run"]["cfg"]
    cty, share = fw.dominant_county(res, "R2", "hiv_diagnoses", "gonorrhea")
    assert cty == "San Francisco County" and share > 0.7
    rules = dict(fw.sentences(res, cfg, "R2", "hiv_diagnoses", "gonorrhea"))
    assert "San Francisco County" in rules["IDX-REG-12"]
    assert "IDX-REG-12" not in dict(fw.sentences(res, cfg, "R1", "hiv_prevalence", "syphilis"))   # df 10.9


@needs_cache
def test_coverage_harness_reproduces_the_apps_cr2_and_stays_near_nominal(ca_cache):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
    import audit_cr2_coverage as ac
    t = ac.main(ca_cache, write=False)          # asserts its CR2 equals inference.cr2_inference on every design
    assert len(t) == 144 and t["coverage"].between(0.9, 1.0).all()


# ---- A04: the imputation model reports convergence and separation, and draws are unchanged (D-81) ----------------
def _frame(all_zero_year: int | None, seed: int = 1) -> pd.DataFrame:
    """A synthetic region: 6 counties x 2008-2024, published zeros and positives, some suppressed (1-4)."""
    r = np.random.default_rng(seed)
    rows = []
    for c in range(6):
        pop = 20000 * (c + 1)
        for yr in range(2008, 2025):
            k = r.poisson(pop * 4e-5)
            st = "zero" if k == 0 else ("suppressed" if k < 5 else "positive")
            if yr == all_zero_year:
                k, st = 0, "zero"
            rows.append({"fips": f"9900{c}", "county": f"C{c}", "year": yr, "cases": np.nan if st == "suppressed"
                         else float(k), "rate": np.nan, "obs_status": st, "population": float(pop),
                         "x_chlamydia": r.normal(1, .3), "x_gonorrhea": r.normal(1, .4), "x_syphilis": r.normal(1, .5)})
    return pd.DataFrame(rows)


def test_irls_reports_convergence_without_changing_the_fit():
    from stif import imputation as imp
    d = _frame(None)
    f = d[d.obs_status != "suppressed"]
    Z, _, _ = imp._design(f)
    y, off = f.cases.to_numpy(float), np.log(f.population.to_numpy(float))
    info = {}
    b1, V1, _ = imp.nb_irls(y, Z, off, 0.1)
    b2, V2, _ = imp.nb_irls(y, Z, off, 0.1, info=info)
    assert np.array_equal(b1, b2) and np.array_equal(V1, V2) and info["converged"] and info["iterations"] < 100


def test_separation_is_found_where_a_year_is_all_published_zeros():
    from stif import imputation as imp
    for yr, expect in [(None, 0), (2008, 6), (2015, 6)]:
        d = _frame(yr)
        Z, _, _ = imp._design(d)
        sep = imp.separated_rows(Z, d.obs_status.to_numpy() != "zero")
        assert sep.sum() == expect
        if expect:
            assert set(d.loc[sep, "year"]) == {yr}
    # the IRLS cannot converge there: the year effect walks to the e^-30 clip
    d = _frame(2008)
    Z, _, _ = imp._design(d)
    y = d.cases.fillna(2.0).to_numpy(float)
    info = {}
    imp.nb_irls(y, Z, np.log(d.population.to_numpy(float)), 0.1, info=info)
    assert not info["converged"]


def test_imputation_diagnostics_name_the_separated_year():
    from stif import imputation as imp
    try:
        _, diag = imp.impute_frame(_frame(2008), 2, np.random.default_rng(0), burn=4, thin=1)
    except imp.ImputationError as e:            # the rounding can also leave no finite fit: then it must say why
        assert "2008" in str(e) and "separation" in str(e)
    else:                                       # D-82: the separated zeros are left out and every fit converges
        assert diag["n_separated"] == 6 and diag["separated_years"] == [2008] and diag["fits"] == 6
        assert diag["fits_unconverged"] == 0 and diag["v_indefinite"] == 0
    _, diag = imp.impute_frame(_frame(None), 2, np.random.default_rng(0), burn=4, thin=1)
    assert diag["n_separated"] == 0 and diag["fits_unconverged"] == 0 and diag["v_indefinite"] == 0


def test_mi_warnings_speak_only_for_flagged_models():
    from stif import sti_index as si

    class Cfg:
        @staticmethod
        def region_label(r):
            return r
    dg = pd.DataFrame([{"region": "R1", "hiv": "hiv_diagnoses", "n_suppressed": 25, "fits": 400, "fits_unconverged": 400,
                        "v_indefinite": 0, "n_separated": 14, "separated_years": [2008]},
                       {"region": "R2", "hiv": "hiv_prevalence", "n_suppressed": 9, "fits": 400, "fits_unconverged": 0,
                        "v_indefinite": 0, "n_separated": 0, "separated_years": []}])
    w = si.mi_warnings({"cfg": Cfg, "mi": {"diagnostics": dg}})
    assert len(w) == 1 and "400 of 400" in w[0] and "R1" in w[0]
    assert si.mi_warnings({"cfg": Cfg, "mi": {"diagnostics": dg.drop(columns=["fits_unconverged"])}}) == []



# ---- A04 fix (D-82): separated zeros left out, Newton fallback, year effects need positive county-years -----------
def _cycling_case():
    """Three counties x 13 years, three small counts among zeros, alpha = e^1.5: Fisher scoring does not converge."""
    r = np.random.default_rng(13)
    nc, ny = 3, 13
    y = np.zeros(nc * ny)
    y[r.choice(nc * ny, 3, replace=False)] = r.integers(1, 5, 3)
    Z = np.column_stack([np.kron(np.eye(nc), np.ones((ny, 1))), r.normal(size=(nc * ny, 1))])
    return y, Z, np.full(nc * ny, np.log(1e4) - 12), float(np.exp(1.5))


def test_newton_fallback_converges_where_fisher_scoring_cycles():
    from stif import imputation as imp
    y, Z, off, a = _cycling_case()
    _, fisher_ok, _, _ = imp._nb_fisher(y, Z, off, a, None, 1e-9, 100)
    info = {}
    b, _, mu = imp.nb_irls(y, Z, off, a, info=info)
    assert not fisher_ok and info["newton"] and info["converged"]
    score = Z.T @ ((y - mu) / (1 + a * mu))                      # the NB2 score is zero at the maximum
    assert np.max(np.abs(score)) < 1e-6


def test_newton_fallback_leaves_converging_fits_untouched():
    from stif import imputation as imp
    d = _frame(None)
    f = d[d.obs_status != "suppressed"]
    Z, _, _ = imp._design(f)
    y, off = f.cases.to_numpy(float), np.log(f.population.to_numpy(float))
    info = {}
    b, _, _ = imp.nb_irls(y, Z, off, 0.1, info=info)
    b0, ok, _, _ = imp._nb_fisher(y, Z, off, 0.1, None, 1e-9, 100)
    assert ok and not info["newton"] and np.array_equal(b, b0)


def test_year_effects_need_as_many_positive_county_years_as_parameters():
    from stif import imputation as imp
    d = _frame(None)
    _, names, info = imp._design(d)
    assert info["year_terms"] == "year effects" and not info["trend_by_positives"]
    few = d.copy()                                                     # keep 5 positive county-years, the rest zeros
    pos = np.flatnonzero(few.obs_status.to_numpy() != "zero")
    few.loc[few.index[pos[5:]], ["obs_status", "cases"]] = ["zero", 0.0]
    _, names, info = imp._design(few)
    assert info["year_terms"] == "linear trend" and info["trend_by_positives"] and "trend" in names


def test_only_runs_the_fix_changed_carry_the_hashed_adjustments_key():
    from stif import records
    clean = pd.DataFrame([{"region": "R1", "hiv": "hiv_diagnoses", "n_suppressed": 5, "n_separated": 0,
                           "separated_years": [], "fits_newton": 0, "grid_newton": 0, "trend_by_positives": False}])
    assert records._mi_adjustments(clean) == []
    changed = clean.assign(n_separated=14, separated_years=[[2008]], fits_newton=3)
    adj = records._mi_adjustments(changed)
    assert len(adj) == 1 and "14 separated published zeros left out (2008)" in adj[0] and "Newton fallback in 3" in adj[0]
    assert records._mi_adjustments(clean.drop(columns=["fits_newton"])) == []          # runs from before D-82


# ---- D-84: the A04 fix is described as tested, not as proved for every design (follow-up audit, section 4.4) -------
def _owning_text(rel):
    """A source file's text with adjacent string literals joined, so a phrase split across lines is still found.
    # R: gsub('"\\s*\\n\\s*"', "", paste(readLines(f), collapse = "\\n"))"""
    import re
    root = Path(__file__).resolve().parents[1]
    s = (root / rel).read_text(encoding="utf-8")
    return re.sub(r"\s+", " ", re.sub(r"\"\s*\n\s*\"", "", s))


@pytest.mark.parametrize("rel", ["stif/methods.py", "stif/imputation.py", "scripts/manual_pages/p10_data.py",
                                 "scripts/manual_pages/p95_audit.py"])
def test_convergence_wording_claims_no_more_than_was_tested(rel):
    s = _owning_text(rel)
    for overclaim in ("without bound", "always converges", "make every model converge", "a third to a half",
                      "strictly concave in beta, so", "strictly concave in $\\\\beta$, so"):
        assert overclaim not in s, f"{rel}: '{overclaim}'"
    if rel in ("stif/methods.py", "stif/imputation.py"):
        assert "finite supremum" in s and "full column rank" in s
