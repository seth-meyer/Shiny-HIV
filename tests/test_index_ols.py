"""Archived Index OLS (D-50, D-85): regional time-series regressions of the HIV index on regional STI indexes.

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
* the archived report builds and its hash still verifies; the app offers Index OLS nowhere; its note is documented.

Index OLS is retired (D-85): this file keeps stif/archive/index_ols working. The tests of its reproduction scripts are in
stif/archive/index_ols/removed/test_index_ols.py.txt.

# R: testthat::expect_equal(coef(lm(y ~ g + c + s)), app$est, tolerance = 1e-12)
"""
from __future__ import annotations

import dataclasses
import shutil
import subprocess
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
    from stif.archive.index_ols import model as io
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
    from stif.archive.index_ols import model as io
    y, X = _toy()
    f = io.ols(y, X[:, 1:], intercept=False)
    e = y - X[:, 1:] @ f["beta"]
    assert f["r2"] == pytest.approx(1 - e @ e / np.sum(y ** 2), rel=1e-12)
    assert f["k"] == 3 and f["S"] == [0, 1, 2]


def test_too_few_years_and_collinearity_are_reasons_not_crashes():
    from stif.archive.index_ols import model as io
    y, X = _toy(n=4)
    assert io.ols(y, X, True) == "4 years for 4 parameters"
    y, X = _toy()
    X[:, 3] = 2 * X[:, 2]
    assert io.ols(y, X, True) == "regressors are collinear in this window"


def test_d1_is_the_classical_f_when_nothing_is_imputed():
    from stif.archive.index_ols import model as io
    y, X = _toy()
    f = io.ols(y, X, True)
    S = f["S"]
    Q = np.tile(f["beta"][S], (5, 1))                        # five identical "imputations"
    U = np.tile(f["V"][np.ix_(S, S)], (5, 1, 1))
    D, nu = io.d1_test(Q, U, f["df"])
    assert D == pytest.approx(f["F"], rel=1e-12) and nu == f["df"]


def test_d1_shrinks_and_loses_df_with_between_imputation_variance():
    from stif.archive.index_ols import model as io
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
    from stif import ols_tools as io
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
    from stif.archive.index_ols import model as io
    o = io.OLSConfig(years=(2009, 2024), cross=("gonorrhea", "syphilis"), dynamic=("ar1", "chlamydia"))
    return io.compute(nh_run["res"], o)


@needs_data
def test_alignment_y_regressors_and_lag(nh_run, nh_ols):
    from stif.archive.index_ols import model as io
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
    from stif.ols_tools import export_latex
    from stif.archive.index_ols import model as io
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
    assert r"$\delta$" in export_latex(nt_d, "T", io.table_notes(on, "own", "hiv_diagnoses"))


@needs_data
def test_prev_lag_is_recorded_and_hashed_only_when_on(nh_run):
    from stif.archive.index_ols import model as io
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
    from stif.archive.index_ols import model as io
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
    from stif.archive.index_ols import model as io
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
def test_the_archived_report_builds_and_the_app_no_longer_offers_it(nh_run):
    from stif import pipeline, records, reports, restore
    from stif.archive.index_ols import methods, model as io, report
    o = io.OLSConfig(years=(2010, 2024), cross=("chlamydia",), dynamic=("ar1",))
    pdf, rec = report.index_ols_pdf(nh_run, o, appendix=True)
    assert pdf[:5] == b"%PDF-" and rec["report_type"] == "sti_index_ols"
    assert rec["index_ols"]["years"] == [2010, 2024] and rec["index_ols"]["cross_stis"] == ["chlamydia"]
    assert reports.record_hash(rec) == records.index_record(nh_run["res"], nh_run["pc"], ols=o,
                                                            report_type="sti_index_ols")["config_hash"]
    assert "index_ols" in methods.sections()
    assert "index_ols" not in reports.INDEX_SECTION_LABELS and not hasattr(pipeline, "index_ols_pdf")
    assert restore.INDEX_OLS_RETIRED in restore.settings(rec)["notes"]


def test_the_note_on_its_retirement_is_in_the_documentation():
    note = ("The usefulness of Index OLS was not realized, as it needed additional refinement in methodology design to "
            "be useful. It has been replaced by Index LASSO.")
    root = Path(__file__).resolve().parents[1]
    for f in ("stif/archive/index_ols/README.md", "README.md", "docs/METHODS.md", "docs/DECISIONS.md",
              "scripts/manual_pages/p07_index_models.py"):
        text = (root / f).read_text(encoding="utf-8").replace('"', " ").replace(">", " ")
        assert note in " ".join(text.split()), f
