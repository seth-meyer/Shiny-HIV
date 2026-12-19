"""Index OLS (D-50): regional time-series regressions of the HIV index on regional STI indexes.

Checks, each cheap (CLAUDE.md: treat each reused formula and sign convention as wrong until a test passes):
* OLS, its F-test, R², Durbin-Watson and VIF against independent formulas (lstsq, the R² form of F, regressions of
  each regressor on the others);
* alignment: y is the region's own HIV index in year t, the regressors the same year's STI indexes, the AR(1) lag the
  HIV index of t-1 (not t+1), cross-region columns the right regions;
* the prevalence-lag option (D-52): the primary HIV diagnoses model in t gets the prevalence index of t-1 (never t or
  t+1), no other model changes, and the record (and hash) carry it only when it is on;
* centring the interaction leaves the fit, γ and F unchanged and makes ρ the persistence at the mean STI index;
* D1 is the classical F, on the classical df, when nothing is imputed; Rubin pooling of identical imputations is OLS;
* tables print, export to Markdown / LaTeX / PNG, and R prints them as Python does;
* reports: the Index OLS report builds, the section enters the main report only when ticked, and a report without it
  keeps the hash it had before D-50;
* reproduction: the Python script reproduces the app exactly (exclude and multiple imputation), R to rounding.

# R: testthat::expect_equal(coef(lm(y ~ g + c + s)), app$est, tolerance = 1e-12)
"""
from __future__ import annotations

import dataclasses
import io as _io
import os
import shutil
import subprocess
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy import stats

from conftest import needs_data

RSCRIPT = shutil.which("Rscript")


# ---- pure estimation: no data needed ----------------------------------------------------------------------------------
def _toy(n=14, seed=3):
    rng = np.random.default_rng(seed)
    X = np.column_stack([np.ones(n), rng.normal(1, 0.2, (n, 3))])
    y = X @ np.array([0.4, 0.3, -0.2, 0.5]) + rng.normal(0, 0.05, n)
    return y, X


def test_ols_matches_independent_formulas():
    from stif import index_ols as io
    y, X = _toy()
    f = io.ols(y, X, intercept=True)
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    assert np.allclose(f["beta"], beta, atol=1e-12)
    e = y - X @ beta
    n, p = X.shape
    s2 = e @ e / (n - p)
    assert np.allclose(np.sqrt(np.diag(f["V"])), np.sqrt(np.diag(s2 * np.linalg.inv(X.T @ X))), rtol=1e-12)
    r2 = 1 - (e @ e) / np.sum((y - y.mean()) ** 2)
    assert f["r2"] == pytest.approx(r2, rel=1e-12)
    k = p - 1
    assert f["F"] == pytest.approx((r2 / k) / ((1 - r2) / (n - p)), rel=1e-10)     # F from R², with an intercept
    assert f["dw"] == pytest.approx(np.sum(np.diff(e) ** 2) / np.sum(e ** 2), rel=1e-12)
    vifs = []
    for j in range(1, p):                       # VIF_j = 1 / (1 - R²_j), x_j on the other regressors and a constant
        others = np.delete(X, j, axis=1)
        b, *_ = np.linalg.lstsq(others, X[:, j], rcond=None)
        u = X[:, j] - others @ b
        vifs.append(1 / (u @ u / np.sum((X[:, j] - X[:, j].mean()) ** 2)))
    assert f["vif"] == pytest.approx(max(vifs), rel=1e-9)


def test_no_intercept_is_uncentred_and_tests_every_coefficient():
    from stif import index_ols as io
    y, X = _toy()
    f = io.ols(y, X[:, 1:], intercept=False)
    e = y - X[:, 1:] @ f["beta"]
    assert f["r2"] == pytest.approx(1 - e @ e / np.sum(y ** 2), rel=1e-12)
    assert f["k"] == 3 and f["S"] == [0, 1, 2]


def test_too_few_years_and_collinearity_are_reasons_not_crashes():
    from stif import index_ols as io
    y, X = _toy(n=4)
    assert io.ols(y, X, True) == "4 years for 4 parameters"
    y, X = _toy()
    X[:, 3] = 2 * X[:, 2]
    assert io.ols(y, X, True) == "regressors are collinear in this window"


def test_d1_is_the_classical_f_when_nothing_is_imputed():
    from stif import index_ols as io
    y, X = _toy()
    f = io.ols(y, X, True)
    S = f["S"]
    Q = np.tile(f["beta"][S], (5, 1))                        # five identical "imputations"
    U = np.tile(f["V"][np.ix_(S, S)], (5, 1, 1))
    D, nu = io.d1_test(Q, U, f["df"])
    assert D == pytest.approx(f["F"], rel=1e-12) and nu == f["df"]


def test_d1_shrinks_and_loses_df_with_between_imputation_variance():
    from stif import index_ols as io
    y, X = _toy()
    f = io.ols(y, X, True)
    S = f["S"]
    rng = np.random.default_rng(0)
    Q = f["beta"][S] + rng.normal(0, 0.05, (10, len(S)))
    U = np.tile(f["V"][np.ix_(S, S)], (10, 1, 1))
    D, nu = io.d1_test(Q, U, f["df"])
    W = Q.mean(0) @ np.linalg.solve(U[0], Q.mean(0)) / len(S)
    assert D < W and nu <= f["df"]


def test_markdown_and_latex_exports_keep_the_stars():
    from stif import index_ols as io
    from stif.tables import NumTable, fmt_coefse, fmt_ftest
    assert fmt_coefse(0.1234, 0.0456, 0.004) == "0.123*** (0.046)"
    assert fmt_coefse(-0.5, 0.2, 0.07) == "-0.500* (0.200)"
    assert fmt_coefse(0.5, 0.2, 0.2) == "0.500 (0.200)"
    assert fmt_ftest(4.2, 3.0, 13.0) == "4.20 (3, 13)" and fmt_ftest(4.2, 3.0, 11.37) == "4.20 (3, 11.4)"
    nt = NumTable(pd.DataFrame({"region": ["R1"], "e": [0.5], "s": [0.1], "p": [0.001]}),
                  [("Region", "text", "region"), ("Intercept β₀", "coefse", "e", "s", "p", 3)])
    md = io.export_markdown(nt, "T", [io.STARS_NOTE])
    assert r"0.500\*\*\* (0.100)" in md and "| Region | Intercept β₀ |" in md
    tex = io.export_latex(nt, "T", [io.STARS_NOTE])
    assert r"0.500$^{***}$ (0.100)" in tex and r"Intercept $\beta_0$" in tex and r"\toprule" in tex
    assert io.export_png(nt, "T", ["note"])[:8] == b"\x89PNG\r\n\x1a\n"


# ---- on the data -----------------------------------------------------------------------------------------------------
@pytest.fixture(scope="module")
def nh_run():
    from stif import pipeline
    return pipeline.run_index(pipeline.default_index_config("NH", wcb_draws=199, mode="exclude"))


@pytest.fixture(scope="module")
def nh_ols(nh_run):
    from stif import index_ols as io
    o = io.OLSConfig(years=(2009, 2024), cross=("gonorrhea", "syphilis"), dynamic=("ar1", "chlamydia"))
    return io.compute(nh_run["res"], o)


@needs_data
def test_alignment_y_regressors_and_lag(nh_run, nh_ols):
    from stif import index_ols as io
    ri = nh_run["res"]["region_index"]
    w = ri.set_index(["region", "disease", "year"])["w_bar"]
    P = nh_ols["points"]
    own = P[P["family"] == "own"]
    assert len(own)
    for _, q in own.iterrows():                               # y is the region's own HIV index in that year
        assert q["y"] == w.loc[(q["region"], q["hiv"], q["year"])]
    store = io.series_store(ri)
    fr, _ = io.design_frame(store, "dynamic", "hiv_prevalence", "R3", "ar1", ["R1", "R2", "R3", "R4"], (2009, 2024))
    for t, row in fr.iterrows():                              # the lag is t-1, never t+1
        assert row["hiv_lag"] == w.loc[("R3", "hiv_prevalence", t - 1)]
        assert row["gonorrhea"] == w.loc[("R3", "gonorrhea", t)]
    fr, _ = io.design_frame(store, "cross", "hiv_prevalence", "R1", "syphilis", ["R1", "R2", "R3", "R4"],
                            (2009, 2024))
    for r in ("R2", "R4"):                                    # cross columns are each region's own index
        if r in fr:
            assert fr[r].iloc[0] == w.loc[(r, "syphilis", int(fr.index[0]))]
    assert (P["population"] > 0).all()


@needs_data
def test_prev_lag_is_prevalence_of_t_minus_1_in_the_diagnoses_model_only(nh_run, nh_ols):
    """D-52. Diagnoses(t) on own STI(t) and prevalence(t-1): the lag is t-1 (not t, not t+1), a window from 2008 starts
    in 2009, the coefficients are OLS on that frame, and every other design is exactly as without the option."""
    from stif import index_ols as io
    ri = nh_run["res"]["region_index"]
    w = ri.set_index(["region", "disease", "year"])["w_bar"]
    regions = list(nh_run["cfg"].regions)
    o = io.OLSConfig(years=(2008, 2024), cross=("gonorrhea", "syphilis"), dynamic=("ar1", "chlamydia"),
                     diag_prev_lag=True)
    on, off = io.compute(nh_run["res"], o), io.compute(nh_run["res"], dataclasses.replace(o, diag_prev_lag=False))
    store = io.series_store(ri)
    checked = 0
    for r in regions:
        fr, _ = io.design_frame(store, "own", "hiv_diagnoses", r, "", regions, (2008, 2024), prev_lag=True)
        if "prev_lag" not in fr or not len(fr):
            continue
        assert fr.index.min() >= 2009                                   # no 2007 prevalence
        for t, row in fr.iterrows():
            assert row["prev_lag"] == w.loc[(r, "hiv_prevalence", t - 1)]
            assert row["y"] == w.loc[(r, "hiv_diagnoses", t)]
            assert row["gonorrhea"] == w.loc[(r, "gonorrhea", t)]
        C = on["coefs"]
        cs = C[(C["family"] == "own") & (C["hiv"] == "hiv_diagnoses") & (C["region"] == r)].set_index("term")
        if not len(cs):
            continue
        cols = ["gonorrhea", "chlamydia", "syphilis", "prev_lag"]
        X = np.column_stack([np.ones(len(fr)), fr[[c for c in cols if c in fr]].to_numpy(float)])
        b, *_ = np.linalg.lstsq(X, fr["y"].to_numpy(float), rcond=None)
        assert np.allclose(cs["est"].to_numpy(), b, rtol=1e-9, atol=1e-12)
        checked += 1
    assert checked >= 1
    C = on["coefs"]
    with_lag = C[C["term"] == "prev_lag"]
    assert len(with_lag) and set(with_lag["family"]) == {"own"} and set(with_lag["hiv"]) == {"hiv_diagnoses"}
    keys = ["family", "hiv", "region", "option", "term"]
    rest = lambda D: D[~((D["family"] == "own") & (D["hiv"] == "hiv_diagnoses"))].sort_values(keys).reset_index(  # noqa
        drop=True)
    pd.testing.assert_frame_equal(rest(on["coefs"]), rest(off["coefs"]))
    nt_d, nt_p = io.table_num(on, "own", "hiv_diagnoses"), io.table_num(on, "own", "hiv_prevalence")
    assert "HIV prev.(t−1) δ" in nt_d.display().columns and "HIV prev.(t−1) δ" not in nt_p.display().columns
    assert "HIV prev.(t−1) δ" not in io.table_num(off, "own", "hiv_diagnoses").display().columns
    assert any(n.startswith("δ is the coefficient") for n in io.table_notes(on, "own", "hiv_diagnoses"))
    assert r"$\delta$" in io.export_latex(nt_d, "T", io.table_notes(on, "own", "hiv_diagnoses"))


@needs_data
def test_prev_lag_is_recorded_and_hashed_only_when_on(nh_run):
    from stif import index_ols as io
    from stif import records
    o = io.OLSConfig(years=(2009, 2024))
    assert io.OLSConfig.from_record(o.as_record()) == o and o.diag_prev_lag is False
    on = io.OLSConfig(years=(2009, 2024), diag_prev_lag=True)
    assert io.OLSConfig.from_record(on.as_record()) == on
    assert io.OLSConfig.from_record({"years": [2009, 2024]}).diag_prev_lag is False     # records before D-52
    r0 = records.index_record(nh_run["res"], nh_run["pc"], ols=o, report_type="sti_index_ols")
    r1 = records.index_record(nh_run["res"], nh_run["pc"], ols=on, report_type="sti_index_ols")
    assert "primary_diagnoses_prev_lag" not in r0["index_ols"]                       # the D-50 block, unchanged
    assert "PREV(R,t-1)" in r1["index_ols"]["primary_diagnoses_prev_lag"]
    assert r1["config_hash"] != r0["config_hash"]


@needs_data
def test_fitted_plus_residual_is_observed_and_ols_reproduces(nh_ols):
    P = nh_ols["points"]
    C = nh_ols["coefs"]
    F = nh_ols["fits"]
    q = F[(F["family"] == "own") & (F["hiv"] == "hiv_prevalence")].iloc[0]
    pts = P[(P["family"] == "own") & (P["hiv"] == "hiv_prevalence") & (P["region"] == q["region"])]
    cs = C[(C["family"] == "own") & (C["hiv"] == "hiv_prevalence") & (C["region"] == q["region"])]
    e = pts["y"] - pts["yhat"]
    assert q["r2"] == pytest.approx(1 - (e ** 2).sum() / ((pts["y"] - pts["y"].mean()) ** 2).sum(), rel=1e-10)
    t = cs["est"] / cs["se"]
    assert np.allclose(cs["p"], 2 * stats.t.sf(np.abs(t), q["df"]), rtol=1e-10)
    assert q["p_F"] == pytest.approx(stats.f.sf(q["F"], q["k"], q["df"]), rel=1e-10)


@needs_data
def test_centring_changes_rho_only(nh_run):
    """Uncentred and centred interactions span the same columns: same fit, same γ, same F; ρ moves to the
    persistence at the mean STI index (ρ_c = ρ_u + γ mean(z))."""
    from stif import index_ols as io
    store = io.series_store(nh_run["res"]["region_index"])
    regions = list(nh_run["cfg"].regions)
    fr, _ = io.design_frame(store, "dynamic", "hiv_prevalence", "R3", "gonorrhea", regions, (2009, 2024))
    cols = ["gonorrhea", "chlamydia", "syphilis", "hiv_lag", "x_gonorrhea"]
    Xc = np.column_stack([np.ones(len(fr)), fr[cols].to_numpy(float)])
    Xu = Xc.copy()
    Xu[:, -1] = fr["hiv_lag"] * fr["gonorrhea"]
    fc, fu = io.ols(fr["y"].to_numpy(float), Xc, True), io.ols(fr["y"].to_numpy(float), Xu, True)
    assert fc["r2"] == pytest.approx(fu["r2"], rel=1e-10) and fc["F"] == pytest.approx(fu["F"], rel=1e-8)
    assert fc["beta"][-1] == pytest.approx(fu["beta"][-1], rel=1e-8)                       # γ
    assert fc["beta"][4] == pytest.approx(fu["beta"][4] + fu["beta"][-1] * fr["gonorrhea"].mean(), rel=1e-8)


@needs_data
def test_missing_designs_say_why(nh_ols):
    M = nh_ols["missing"]
    assert set(M.columns) == {"family", "hiv", "region", "option", "reason"}
    assert M["reason"].str.len().gt(0).all()
    fits = nh_ols["fits"]
    assert len(fits) + len(M) == 2 * len(nh_ols["regions"]) * (1 + 2 + 2)


@needs_data
def test_tables_have_one_row_per_region_and_r_prints_them_as_python(nh_ols, tmp_path):
    from stif import index_ols as io
    from stif.tables import R_HELPERS
    for k in io.tables_in(nh_ols):
        nt = io.table_num(nh_ols, *k)
        if nt is None:
            continue
        d = nt.display()
        assert len(d) == len(nh_ols["regions"])
        assert d.columns[0] == "Region" and "F (df)" in d.columns
    if RSCRIPT is None:
        pytest.skip("Rscript not installed")
    nt = io.table_num(nh_ols, "own", "hiv_prevalence")
    nt.data.to_csv(tmp_path / "t.csv", index=False)
    (tmp_path / "h.R").write_text(R_HELPERS, encoding="utf-8")
    code = 'source("h.R")\n' + nt.r_code("t.csv") + '\nwrite.csv(out, "out.csv", row.names = FALSE)\n'
    r = subprocess.run([RSCRIPT, "-e", code], cwd=tmp_path, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    got = pd.read_csv(tmp_path / "out.csv", dtype=str, keep_default_na=False)
    assert got.values.tolist() == nt.display().values.tolist()


@needs_data
def test_reports_and_hash(nh_run):
    from stif import index_ols as io
    from stif import pipeline, records, reports
    o = io.OLSConfig(years=(2010, 2024), cross=("chlamydia",), dynamic=("ar1",))
    pdf, rec = pipeline.index_ols_pdf(nh_run, o, archive=False, appendix=True)
    assert pdf[:5] == b"%PDF-" and rec["report_type"] == "sti_index_ols"
    assert rec["index_ols"]["years"] == [2010, 2024] and rec["index_ols"]["cross_stis"] == ["chlamydia"]
    # a report without the section keeps the hash it had before D-50; with it, the block is recorded and hashed
    base = records.index_record(nh_run["res"], nh_run["pc"])
    _, r0 = pipeline.index_pdf(nh_run, archive=False, appendix=False, sections=["limits"], ols=o)
    _, r1 = pipeline.index_pdf(nh_run, archive=False, appendix=False, sections=["limits", "index_ols"], ols=o)
    assert "index_ols" not in r0 and r0["config_hash"] == base["config_hash"]
    assert "index_ols" in r1 and r1["config_hash"] != r0["config_hash"]
    _, r2 = pipeline.index_pdf(nh_run, archive=False, appendix=False, sections=["limits", "index_ols"],
                               ols=io.OLSConfig(years=(2011, 2024)))
    assert r2["config_hash"] != r1["config_hash"]                     # the window is configuration
    assert "index_ols" not in reports.index_sections(None)            # off by default
    cap = {"pdf": False}
    reports.index_report(nh_run["res"], nh_run["pc"], nh_run["bt"], r1, appendix=False, capture=cap,
                         sections=["index_ols"], ols_res=io.compute(nh_run["res"], o))
    heads = [e["text"] for e in cap["log"] if e["kind"] in ("h1", "h2")]
    assert "Index OLS: regional time-series regressions" in heads
    assert any(e["kind"] == "table" and e["num"] is not None for e in cap["log"])
    z, name = pipeline.index_ols_assets(nh_run, o, archive=False)
    names = zipfile.ZipFile(_io.BytesIO(z)).namelist()
    assert name.startswith("report_assets_index_ols_") and any(n.endswith("report.qmd") for n in names)


# ---- reproduction code -----------------------------------------------------------------------------------------------
@pytest.fixture(scope="module")
def data_dir(tmp_path_factory):
    from stif import codegen
    d = tmp_path_factory.mktemp("bundle_ols")
    zipfile.ZipFile(_io.BytesIO(codegen.data_zip(include_restricted=False))).extractall(d)
    return d / "parquet_data"


def _script(run, o, lang, folder):
    from stif import codegen, records
    rec = records.index_record(run["res"], run["pc"], ols=o, report_type="sti_index_ols")
    conf = codegen.index_config(run, rec, o)
    folder.mkdir(parents=True, exist_ok=True)
    for name, text in codegen.index_extras(run).items():
        (folder / name).write_text(text, encoding="utf-8")
    p = folder / codegen.script_name(conf, lang)
    p.write_text(codegen.script(conf, lang), encoding="utf-8")
    return p


def _compare(ols_res, out: Path, tol: float):
    for name, keys, cols in (("fits", ["family", "hiv", "region", "option"],
                              ["n", "r2", "adj_r2", "F", "df2", "p_F", "dw", "vif", "max_lambda"]),
                             ("coefs", ["family", "hiv", "region", "option", "term"], ["est", "se", "df", "p", "lambda"]),
                             ("points", ["family", "hiv", "region", "option", "year"], ["y", "yhat", "population"])):
        a = ols_res[name].copy()
        b = pd.read_csv(out / f"index_ols_{name}.csv", keep_default_na=False, na_values=[""])
        for d in (a, b):
            d["option"] = d["option"].fillna("").astype(str)
        m = a.merge(b, on=keys, suffixes=("_a", "_b"))
        assert len(m) == len(a) == len(b), (name, len(a), len(b), len(m))
        for c in cols:
            u, v = m[f"{c}_a"].astype(float).to_numpy(), m[f"{c}_b"].astype(float).to_numpy()
            assert (np.isnan(u) == np.isnan(v)).all(), (name, c)
            if np.isfinite(u).any():
                err = np.nanmax(np.abs(u - v) / np.maximum(1, np.abs(u)))
                assert err <= tol, (name, c, err)


@needs_data
@pytest.mark.parametrize("mode,prev_lag", [("exclude", False), ("exclude", True), ("impute", True)])
def test_python_script_reproduces_index_ols_exactly(mode, prev_lag, data_dir, tmp_path):
    from stif import index_ols as io
    from stif import pipeline
    kw = dict(wcb_draws=199, mode="exclude") if mode == "exclude" else dict(wcb_draws=199, mi_imputations=6)
    run = pipeline.run_index(pipeline.default_index_config("NH", **kw))
    o = io.OLSConfig(years=(2009, 2024), cross=("gonorrhea",), dynamic=("ar1", "syphilis"), diag_prev_lag=prev_lag)
    res = io.compute(run["res"], o)
    if mode == "impute":
        assert res["imputations"] == 6 and (res["fits"]["df2"] <= res["fits"]["df"]).all()
    assert (res["coefs"]["term"] == "prev_lag").any() == prev_lag
    p = _script(run, o, "python", tmp_path / "s")
    out = tmp_path / "out"
    env = dict(os.environ, STIF_DATA_DIR=str(data_dir), STIF_OUT_DIR=str(out), MPLBACKEND="Agg")
    r = subprocess.run([sys.executable, "-I", p.name], cwd=p.parent, env=env, capture_output=True, text=True,
                       timeout=1800)
    assert r.returncode == 0, r.stderr[-3000:]
    _compare(res, out, 0.0)
    assert (out / "fig_index_ols_own_hiv_prevalence.png").exists()


@needs_data
@pytest.mark.skipif(RSCRIPT is None, reason="Rscript not installed")
def test_r_script_reproduces_index_ols_to_rounding(nh_run, data_dir, tmp_path):
    from stif import index_ols as io
    sys.path.insert(0, str(Path(__file__).parent))
    from test_codegen import CSV_HOOK, r_has
    if not (r_has("arrow") or r_has("nanoparquet")):
        for p in data_dir.rglob("*.parquet"):
            if not p.with_suffix(".csv").exists():
                pd.read_parquet(p).to_csv(p.with_suffix(".csv"), index=False)
    for o in (io.OLSConfig(years=(2009, 2024), cross=("gonorrhea", "syphilis"), dynamic=("ar1", "chlamydia"),
                           diag_prev_lag=True),
              io.OLSConfig(years=(2008, 2016), cross=("chlamydia",), cross_intercept=False, dynamic=("gonorrhea",))):
        res = io.compute(nh_run["res"], o)
        p = _script(nh_run, o, "r", tmp_path / f"r{o.years[1]}")
        out = tmp_path / f"out{o.years[1]}"
        cmd = ([RSCRIPT, p.name] if (r_has("arrow") or r_has("nanoparquet"))
               else [RSCRIPT, "-e", CSV_HOOK + f'source("{p.name}")'])
        r = subprocess.run(cmd, cwd=p.parent, env=dict(os.environ, STIF_DATA_DIR=str(data_dir), STIF_OUT_DIR=str(out)),
                           capture_output=True, text=True, timeout=1800)
        assert r.returncode == 0, r.stderr[-3000:]
        _compare(res, out, 1e-6)
