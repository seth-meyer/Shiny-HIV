"""Index LASSO (stif/index_lasso.py; Methods M11; D-85): the LASSO path against its optimality conditions and
scikit-learn, the lags, the rolling origin (no test year may see a later one), the ACF and PACF, the uniform tables,
the sentences, Section 2's condition, the report section and the reproduction scripts in Python and R.

# R: testthat::test_file("test_index_lasso.R"), with lars::lars, stats::acf, stats::pacf and lmtest::bgtest as references
"""
from __future__ import annotations

import io
import re
import shutil
import zipfile

import numpy as np
import pandas as pd
import pytest

from conftest import needs_data
from stif import index_lasso as il
from test_codegen import data_dir, max_diff, r_has, run_python, run_r, write_scripts      # noqa: F401  (a fixture)

SENTENCE = "The following lags were selected by LASSO and are available for subsequent predictive analysis."


def walk(rng, n, rho=0.9, level=3.0):
    x = np.zeros(n)
    e = rng.standard_normal(n)
    for t in range(1, n):
        x[t] = rho * x[t - 1] + e[t]
    return x + level


def make_store(seed=0, region="R1") -> dict:
    rng = np.random.default_rng(seed)
    s = {(region, j): pd.Series(walk(rng, 24), index=range(2000, 2024)) for j in il.SERIES[1:]}
    for h in il.HIV_MEASURES:
        s[(region, h)] = pd.Series(walk(rng, 17), index=range(2008, 2025))
    return s


# ---- LASSO -----------------------------------------------------------------------------------------------------------
def test_the_path_satisfies_the_lasso_optimality_conditions_and_matches_scikit_learn():
    from sklearn.linear_model import lars_path
    rng = np.random.default_rng(1)
    dropped = 0
    for _ in range(300):
        n = int(rng.integers(9, 25))
        p = int(rng.integers(1, min(12, n - 4) + 1))
        X = np.cumsum(rng.normal(size=(n, 1)), axis=0) * rng.normal(size=(1, p)) + rng.normal(size=(n, p))
        y = X @ (rng.normal(size=p) * (rng.random(p) < 0.5)) + rng.normal(size=n)
        Z, yc = (X - X.mean(0)) / X.std(0), y - y.mean()
        G, c = Z.T @ Z / n, Z.T @ yc / n
        knots = il.lasso_path(G, c, p)
        size = [int((b != 0).sum()) for _, b in knots]
        dropped += any(np.diff(size) < 0)                       # a coefficient that returns to zero
        alphas, _, coefs = lars_path(Z, yc, method="lasso", alpha_min=0)
        for lam, b in knots:
            grad, on = c - G @ b, b != 0
            assert np.max(np.abs(grad)) <= lam + 1e-9                               # |x_j'e/n| <= lambda
            assert np.allclose(grad[on], lam * np.sign(b[on]), atol=1e-9)           # equality where b_j is not 0
            ref = [np.interp(lam, alphas[::-1], coefs[j][::-1]) for j in range(p)]
            assert np.allclose(b, ref, atol=1e-7 * max(1, np.abs(b).max()))
        assert knots[-1][0] < 1e-9 and np.allclose(knots[-1][1], np.linalg.solve(G, c), atol=1e-6 * max(
            1, np.abs(knots[-1][1]).max()))                                          # ends at OLS
    assert dropped > 0


def test_no_penalty_between_the_knots_has_a_smaller_aicc():
    rng = np.random.default_rng(2)
    for _ in range(50):
        n, p = 20, 5
        X = rng.normal(size=(n, p))
        y = X[:, 0] - 0.5 * X[:, 1] + rng.normal(size=n)
        best = il.lasso_aicc(y, X)
        Z, yc = (X - X.mean(0)) / X.std(0), y - y.mean()
        G, c = Z.T @ Z / n, Z.T @ yc / n
        K = il.lasso_path(G, c, p)
        for (l0, b0), (l1, b1) in zip(K, K[1:]):
            for u in (0.1, 0.5, 0.9):
                b = (1 - u) * b0 + u * b1
                crit = il.aicc(float(np.sum((yc - Z @ b) ** 2)), n, int((b != 0).sum()))
                assert crit >= best["aicc"] - 1e-9
    assert il.aicc(1.0, 10, 2) == pytest.approx(10 * np.log(0.1) + 8 + 40 / 5)       # K = 4
    assert il.aicc(1.0, 10, 7) == np.inf


def test_rescaling_the_index_changes_nothing_but_the_scale():
    """The base year divides a series by a constant, so it must not change which lags are selected."""
    s = make_store(3)
    big = {k: 7.3 * v for k, v in s.items()}
    for j in il.SERIES[1:]:
        assert il.select_lags([s], "R1", j) == il.select_lags([big], "R1", j)
    a = il.fit_target([s], "R1", "gonorrhea", [("gonorrhea", k) for k in il.LAGS])["fit"]
    b = il.fit_target([big], "R1", "gonorrhea", [("gonorrhea", k) for k in il.LAGS])["fit"]
    assert b["rmse_lasso"] == pytest.approx(7.3 * a["rmse_lasso"]) and b["skill_lasso"] == pytest.approx(a["skill_lasso"])


# ---- lags and the rolling origin -------------------------------------------------------------------------------------
def test_lags_point_backwards_and_a_gap_removes_the_years_that_need_it():
    y = pd.Series(np.arange(2000, 2012, dtype=float), index=range(2000, 2012))
    y[2005] = np.nan
    g = pd.Series(np.arange(1990, 2012, dtype=float) / 10, index=range(1990, 2012))
    f = il.lag_frame({("R1", "a"): y, ("R1", "b"): g}, "R1", "a", [("a", 1), ("a", 3), ("b", 2)])
    assert list(f.index) == [2003, 2004, 2007, 2009, 2010, 2011]               # 2005 itself, then its lags 1 and 3
    assert (f[("a", 1)] == f.index - 1).all() and (f[("a", 3)] == f.index - 3).all()
    assert np.allclose(f[("b", 2)], (f.index - 2) / 10)


@pytest.mark.parametrize("stis", [None, ("gonorrhea", "chlamydia", "syphilis")])
def test_a_forecast_never_uses_its_own_year_or_a_later_one(stis):
    s = make_store(4)
    base = il.rolling_origin([s], "R1", "hiv_prevalence", stis)[0].set_index("year")
    assert list(base.index) == list(range(2019, 2025))                          # after 8 usable years, 2011-2018
    methods = ["naive", "lasso"] + (["ols"] if stis else [])
    for t in (2019, 2021, 2024):
        later = {}
        for k, v in s.items():
            w = v.copy()
            w[w.index >= t] = 50 + 9 * np.sin(np.arange((w.index >= t).sum()))         # wreck year t and after
            later[k] = w
        again = il.rolling_origin([later], "R1", "hiv_prevalence", stis)[0].set_index("year")
        assert np.allclose(again.loc[:t, methods], base.loc[:t, methods], atol=1e-10)   # year t's forecast included
        if t < 2024:
            assert not np.allclose(again.loc[t + 1:, methods], base.loc[t + 1:, methods])
    assert np.allclose(base["naive"], [s[("R1", "hiv_prevalence")][t - 1] for t in base.index])


def test_section_2_selects_its_lags_again_at_every_origin():
    """The full-sample lags must not be the ones the rolling forecasts use when the early years say otherwise."""
    changed = 0
    for seed in range(12):
        s = make_store(seed)
        full = il.select_lags([s], "R1", "gonorrhea")
        changed += any(il.select_lags([s], "R1", "gonorrhea", t) != full for t in range(2019, 2025))
    assert changed > 0


# ---- diagnostics -----------------------------------------------------------------------------------------------------
def test_pacf_is_the_last_coefficient_of_the_yule_walker_equations():
    x = walk(np.random.default_rng(5), 24)
    r = il.acf(x, 8)
    d = x - x.mean()
    assert r[1] == pytest.approx(np.sum(d[2:] * d[:-2]) / np.sum(d * d))
    full = np.r_[1.0, r]
    want = [np.linalg.solve(full[np.abs(np.subtract.outer(range(k), range(k)))], r[:k])[-1] for k in range(1, 9)]
    assert np.allclose(il.pacf(r), want)


def test_acf_uses_the_longest_run_of_observed_years():
    s = pd.Series(np.arange(12.0), index=range(2000, 2012))
    s[2004] = np.nan
    assert list(il.longest_run(s).index) == list(range(2005, 2012))


# ---- runs on the data ------------------------------------------------------------------------------------------------
@pytest.fixture(scope="module")
def nh():
    from stif import pipeline
    run = pipeline.run_index(pipeline.default_index_config("NH", wcb_draws=199, mode="exclude"))
    return run, pipeline.run_index_lasso(run, il.LassoConfig(section2=True))


@pytest.fixture(scope="module")
def nh_mi():
    from stif import pipeline
    run = pipeline.run_index(pipeline.default_index_config("NH", wcb_draws=199, mi_imputations=8))
    return run, pipeline.run_index_lasso(run, il.LassoConfig(section2=True))


@needs_data
def test_only_observed_years_of_the_regional_index_are_used(nh):
    run, res = nh
    ri = run["res"]["region_index"]
    assert ri.loc[ri["disease"] == "gonorrhea", "year"].max() == 2024            # the run holds the 2024 forecast
    F = res["section1"]["fits"].set_index(["measure", "region"])
    sti = F.loc[["gonorrhea", "chlamydia", "syphilis"]]
    assert sti["last_year"].max() == 2023 and F.loc["hiv_prevalence", "last_year"].max() == 2024
    assert (sti["first_year"] >= 2003).all()                                     # three lags after 2000
    assert (F["n"] <= F["last_year"] - F["first_year"] + 1).all()                # one observation per year


@needs_data
def test_every_table_has_the_four_regions_and_dashes_where_nothing_was_run(nh):
    from stif import pipeline
    run, _ = nh
    res = pipeline.run_index_lasso(run, il.LassoConfig(("R2", "R4"), ("hiv", "gonorrhea"), True))
    shapes = set()
    for sec, kind, j in il.tables_in(res):
        d = il.table_num(res, sec, kind, j).display()
        assert [str(x)[:2] for x in d["Region"]] == ["R1", "R2", "R3", "R4"]
        for i in (0, 2):
            assert set(d.iloc[i, 1:].astype(str)) == {"–"} or set(d.iloc[i, 1:].astype(str)) == {"—"}, (kind, j)
        if sec == 1 and kind == "coef":
            shapes.add(tuple(d.columns))
    assert len(shapes) == 1                                                      # one layout for every series
    assert set(res["section1"]["fits"]["measure"]) == {"hiv_diagnoses", "hiv_prevalence", "gonorrhea"}
    assert set(res["section2"]["coefs"]["term"]) <= {"hiv_diagnoses", "hiv_prevalence", "gonorrhea"}


@needs_data
def test_the_script_under_a_section_1_table_lists_the_lags_passed_on(nh):
    _, res = nh
    for j in res["cfg"].measures:
        lines = il.script_lines(res, 1, j)
        assert lines[0] == SENTENCE and len(lines) == 5
        for r, line in zip(il.REGIONS, lines[1:]):
            ks = [k for _, k in il.selected(res["section1"], r, j)]
            assert all(il.lag_name(k) in line for k in ks) and line.count("t−") == len(ks)
    C = res["section2"]["coefs"]
    for h in il.HIV_MEASURES:
        for r, g in C[C["measure"] == h].groupby("region"):
            want = [t for j in (h, *il.SERIES[1:]) for t in il.selected(res["section1"], r, j)]
            assert list(g[["term", "lag"]].itertuples(index=False, name=None)) == want


@needs_data
def test_section_2_needs_hiv_and_one_sti(nh):
    from stif import pipeline
    run, _ = nh
    for series in (("hiv",), ("gonorrhea", "chlamydia", "syphilis")):
        res = pipeline.run_index_lasso(run, il.LassoConfig(series=series, section2=True))
        assert res["section2"] is None and not res["cfg"].section2
        with pytest.raises(ValueError, match="HIV"):
            pipeline.run_index_lasso(run, res["cfg"], res)
    with pytest.raises(ValueError):
        pipeline.run_index_lasso(run, il.LassoConfig(regions=()))
    one = pipeline.run_index_lasso(run, il.LassoConfig())
    two = pipeline.run_index_lasso(run, one["cfg"], one)                         # the tab's second button
    assert two["cfg"].section2 and two["section1"] is one["section1"]
    pd.testing.assert_frame_equal(two["section2"]["fits"], nh[1]["section2"]["fits"])


@needs_data
def test_the_regression_benchmark_is_ols_with_every_selected_lag(nh):
    run, res = nh
    store = il.stores_of(run["res"])[0]
    F = res["section2"]["fits"]
    assert len(F)
    for q in F.itertuples():
        C = res["section2"]["coefs"]
        g = C[(C["measure"] == q.measure) & (C["region"] == q.region)]
        f = il.lag_frame(store, q.region, q.measure, list(g[["term", "lag"]].itertuples(index=False, name=None)))
        X = np.column_stack([np.ones(len(f)), f.drop(columns="y").to_numpy(float)])
        b, rss = np.linalg.lstsq(X, f["y"], rcond=None)[:2]
        assert np.allclose(g["est"], b[1:])
        own = X[:, [0] + [1 + i for i, t in enumerate(g["term"]) if t == q.measure]]
        rss0 = np.sum((f["y"] - own @ np.linalg.lstsq(own, f["y"], rcond=None)[0]) ** 2)
        df1, df2 = X.shape[1] - own.shape[1], len(f) - X.shape[1]
        assert q.F_sti == pytest.approx((rss0 - rss[0]) / df1 / (rss[0] / df2)) and q.df1_sti == df1
    text = " ".join(x for k in il.tables_in(res) for x in [il.table_title(res, *k), *il.table_notes(res, *k)])
    assert "regression benchmark" in text and "ophisticated" not in text


# ---- record, restore, report -----------------------------------------------------------------------------------------
@needs_data
def test_the_record_holds_settings_only_and_reads_back(nh):
    from stif import records, reports, restore
    run, res = nh
    plain = records.index_record(run["res"], run["pc"])
    assert "index_lasso" not in plain
    for c in (res["cfg"], il.LassoConfig(("R2",), ("hiv",))):
        rec = records.index_record(run["res"], run["pc"], lasso=c)
        assert rec["config_hash"] != plain["config_hash"]
        s = restore.settings(rec)
        assert restore.lasso_config(s) == c.normalised()
        assert restore.index_check_record(run, s)["config_hash"] == rec["config_hash"] == reports.record_hash(rec)
    assert restore.lasso_config(restore.settings(plain)) is None


def _text(run, lasso, sections=("index_lasso",)) -> str:
    """The report's text: report.qmd, which holds the PDF's content in order (stif/assets.py)."""
    from stif import pipeline
    z, name = pipeline.index_assets(run, appendix=False, archive=False, sections=list(sections), lasso=lasso)
    qmd = zipfile.ZipFile(io.BytesIO(z)).read(f"{name.removesuffix('.zip')}/report.qmd").decode()
    return re.sub(r"\s+", " ", qmd)


@needs_data
def test_the_report_shows_what_was_run_or_says_it_was_not(nh):
    from stif import pipeline, reports
    run, res = nh
    assert "index_lasso" not in reports.index_sections(None) and "index_ols" not in reports.INDEX_SECTION_LABELS
    kw = dict(archive=False, appendix=True, sections=["index_lasso"])
    pdf, rec = pipeline.index_pdf(run, **kw)
    assert pdf[:5] == b"%PDF-"
    assert il.NOT_RUN == "Index LASSO was not run for this report." and il.NOT_RUN in _text(run, None)
    assert il.NOT_RUN not in _text(run, None, ["limits"])
    assert "index_lasso" not in rec
    first = pipeline.run_index_lasso(run, il.LassoConfig())
    text = _text(run, first)
    assert SENTENCE in text and il.NOT_RUN_2 in text and il.NOT_RUN not in text
    pdf, rec = pipeline.index_pdf(run, lasso=res, **kw)
    text = _text(run, res)
    assert "partial autocorrelation" in text and "regression benchmark" in text and "was not run for this report" not in text
    assert rec["index_lasso"]["section2"] == "run"
    assert "Index OLS" not in text


# ---- multiple imputation ---------------------------------------------------------------------------------------------
@needs_data
def test_under_imputation_a_lag_needs_half_of_the_panels(nh_mi):
    _, res = nh_mi
    assert res["imputations"] == 8
    C = res["section1"]["coefs"]
    assert (C["selected"] == (C["kept"] >= 0.5)).all()
    assert set(C.loc[~C["measure"].isin(il.HIV_MEASURES), "kept"]) <= {0.0, 1.0}           # no STI value is imputed
    assert any(k[1] == "kept" for k in il.tables_in(res))


# ---- the generated scripts -------------------------------------------------------------------------------------------
KEYS = {"fits": ["measure", "region"], "coefs": ["measure", "region", "term", "lag"],
        "forecasts": ["measure", "region", "year"], "acf": ["measure", "region", "lag"]}


def _agree(run, res, out, tol):
    for sec in ("section1", "section2"):
        for k, keys in KEYS.items():
            if k not in res[sec]:
                continue
            ref = res[sec][k]
            got = pd.read_csv(out / f"index_lasso_{sec}_{k}.csv")
            d = max_diff(ref, got, keys, [c for c in ref.columns if c not in keys and c != "selected"])
            assert max(d.values()) < tol, (sec, k, d)
        got = pd.read_csv(out / f"index_lasso_{sec}_missing.csv")
        assert len(got) == len(res[sec]["missing"])


def _scripts(run, res, folder):
    from stif import codegen, records
    rec = records.index_record(run["res"], run["pc"], lasso=res["cfg"])
    return write_scripts(codegen.index_config(run, rec, lasso=res["cfg"]), folder, codegen.index_extras(run))


@needs_data
@pytest.mark.parametrize("which", ["nh", "nh_mi"])
def test_the_python_script_reproduces_index_lasso_exactly(which, request, data_dir, tmp_path):       # noqa: F811
    run, res = request.getfixturevalue(which)
    run_python(_scripts(run, res, tmp_path / "code")["python"], data_dir, tmp_path / "out")
    _agree(run, res, tmp_path / "out", 1e-9)


@needs_data
@pytest.mark.skipif(shutil.which("Rscript") is None, reason="Rscript not installed")
def test_the_r_script_agrees_on_index_lasso(nh, data_dir, tmp_path):                                 # noqa: F811
    if not r_has("jsonlite"):
        pytest.skip("R package jsonlite not installed")
    run, res = nh
    run_r(_scripts(run, res, tmp_path / "code")["r"], data_dir, tmp_path / "out")
    _agree(run, res, tmp_path / "out", 1e-7)
