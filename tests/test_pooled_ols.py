"""Pooled OLS by region (D-53): each region's county HIV index on one STI index, county-years pooled over a window,
with the region's intercept and CR2 by county.

Checks, each cheap (CLAUDE.md: treat each reused formula as wrong until a test passes):
* the general CR2 (inference.cr2_design) reproduces the app's clubSandwich-matched cr2_inference on the year-effects
  design exactly, and its variances equal the sandwich M (sum_g X_g' A_g e_g e_g' A_g X_g) M written out by hand;
* the pooled slope over the main sample's years is the robustness table's "No FE" slope (unweighted and weighted);
  coefficients are WLS on the main regression's county-years kept to the window; nothing outside the window enters;
* with nothing imputed in any panel Rubin pooling is the single-panel fit; under imputation the sample is the same in
  every panel and df never exceed the complete-data df;
* tables print one row per region and export; the record carries the block (and the hash moves) only when asked;
* the report section (D-54) is off by default, carries the tables and figures when ticked, and the report's
  reproduction code carries the PDF's hash; the scatter's line is α̂ + β̂x, and under imputation the Rubin means are
  OLS on the imputation-averaged points the scatter plots;
* reproduction: the Python script reproduces the app exactly (exclude and imputation), R to rounding (exclude).

# R: testthat::expect_equal(coef(lm(y ~ x, weights = w, data = d)), app$est, tolerance = 1e-12)
"""
from __future__ import annotations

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

from conftest import needs_data

RSCRIPT = shutil.which("Rscript")


# ---- CR2 for any design: no data needed -----------------------------------------------------------------------------
def _panel(seed=1, G=9, T=12):
    rng = np.random.default_rng(seed)
    rows = []
    for g in range(G):
        for t in range(2008, 2008 + T):
            x = rng.normal(1, 0.3)
            rows.append({"geography": f"c{g}", "year": t, "x": x, "y": 0.5 * x + rng.normal(0, 0.2) + 0.1 * g,
                         "w": rng.uniform(0.5, 2)})
    return pd.DataFrame(rows)


def test_cr2_design_reproduces_cr2_inference_on_the_year_effects_design():
    from stif import inference as inf
    d = _panel()
    a = inf.cr2_inference(d)
    dum = pd.get_dummies(pd.Categorical(d["year"]), drop_first=True).to_numpy(float)
    b = inf.cr2_design(np.column_stack([d["x"], np.ones(len(d)), dum]), d["y"], d["w"], d["geography"])
    assert b["se"][0] == pytest.approx(a["se"], rel=1e-10) and b["df"][0] == pytest.approx(a["df"], rel=1e-10)
    assert b["p"][0] == pytest.approx(a["p"], rel=1e-8)


def test_cr2_design_is_the_cr2_sandwich_and_wls():
    from stif import inference as inf
    d = _panel(seed=4)
    X = np.column_stack([np.ones(len(d)), d["x"]])
    f = inf.cr2_design(X, d["y"], d["w"], d["geography"])
    sw = np.sqrt(d["w"].to_numpy())
    Xs, ys = X * sw[:, None], d["y"].to_numpy() * sw
    beta, *_ = np.linalg.lstsq(Xs, ys, rcond=None)
    assert np.allclose(f["beta"], beta, rtol=1e-12)
    M = np.linalg.inv(Xs.T @ Xs)
    e = ys - Xs @ beta
    meat = np.zeros((2, 2))
    for g in d["geography"].unique():                      # V = M (sum_g X_g' A_g e_g e_g' A_g X_g) M, by hand
        i = np.nonzero(d["geography"].to_numpy() == g)[0]
        H = np.eye(len(i)) - Xs[i] @ M @ Xs[i].T
        vals, vecs = np.linalg.eigh(H)
        A = vecs @ np.diag(1 / np.sqrt(vals)) @ vecs.T
        u = Xs[i].T @ A @ e[i]
        meat += np.outer(u, u)
    V = M @ meat @ M
    assert np.allclose(f["se"], np.sqrt(np.diag(V)), rtol=1e-10)
    n = len(d)
    assert np.allclose(f["se_ols"], np.sqrt(np.diag(e @ e / (n - 2) * M)), rtol=1e-12)
    two = d[d["geography"].isin(["c0", "c1"])]
    g2 = inf.cr2_design(np.column_stack([np.ones(len(two)), two["x"]]), two["y"], two["w"], two["geography"])
    assert np.isnan(g2["se"]).all() and np.isfinite(g2["se_ols"]).all()     # D-31: no cluster-robust SE below 3


def test_every_methods_formula_is_mathtext():
    """The Methods tab renders each inline $...$ with matplotlib mathtext at app start; one unknown symbol (\\lVert in
    a first draft of M10) stops the app. Every inline formula and every equation block must parse."""
    import re

    import matplotlib
    matplotlib.use("Agg")
    from matplotlib.mathtext import MathTextParser
    from stif import methods
    parser = MathTextParser("path")
    for key, sec in methods.sections().items():
        for block in sec["blocks"]:
            if not isinstance(block[1], str):
                continue
            for m in (re.findall(r"\$[^$]+\$", block[1]) if block[0] != "eq" else [block[1]]):
                parser.parse(m)                    # raises ValueError on an unknown symbol


# ---- on the data -----------------------------------------------------------------------------------------------------
@pytest.fixture(scope="module")
def nh_run():
    from stif import pipeline
    return pipeline.run_index(pipeline.default_index_config("NH", wcb_draws=199, mode="exclude"))


@needs_data
def test_pooled_slope_is_the_no_fe_slope_and_wls_on_the_window(nh_run):
    from stif import pooled_ols as po
    res = nh_run["res"]
    lo, hi = po.main_years(res)
    full = po.compute(res, po.PooledConfig((lo, hi)))
    m = full["coefs"][full["coefs"]["term"] == "slope"].merge(res["robustness"], on=["hiv", "sti", "region"])
    assert len(m) == len(full["fits"]) > 0
    assert np.allclose(m["est"], m["slope_no_fe"], rtol=1e-10, atol=1e-12)
    win = po.compute(res, po.PooledConfig((2016, 2021)))
    F, C = win["fits"], win["coefs"]
    assert (F["first_year"] >= 2016).all() and (F["last_year"] <= 2021).all()
    q = F.iloc[0]
    d = po.panel(res, res["wide"], q["hiv"], q["sti"], q["region"], (2016, 2021))
    assert len(d) == q["n"] and d["year"].between(2016, 2021).all()
    b, *_ = np.linalg.lstsq(np.column_stack([np.ones(len(d)), d["x"]]), d["y"], rcond=None)
    cs = C[(C["hiv"] == q["hiv"]) & (C["sti"] == q["sti"]) & (C["region"] == q["region"])].set_index("term")
    assert np.allclose(cs.loc[["const", "slope"], "est"], b, rtol=1e-10, atol=1e-12)
    assert set(win["missing"].columns) == {"hiv", "sti", "region", "reason"} and win["missing"]["reason"].str.len().all()
    assert len(F) + len(win["missing"]) == 2 * 3 * len(win["regions"])


@needs_data
def test_pooled_slope_is_the_within_between_mixture_of_methods_m10(nh_run):
    """Methods M10: beta_pool = (S_within / S_xx) beta_within + (S_between / S_xx) beta_between, exactly."""
    from stif import inference as inf
    from stif import pooled_ols as po
    res = nh_run["res"]
    out = po.compute(res, po.PooledConfig((2009, 2024)))
    checked = 0
    for _, q in out["fits"].iterrows():
        d = po.panel(res, res["wide"], q["hiv"], q["sti"], q["region"], (2009, 2024))
        if d["year"].nunique() < 3 or d["geography"].nunique() < 2:
            continue
        w, x, y, t = d["w"].to_numpy(), d["x"].to_numpy(), d["y"].to_numpy(), d["year"].to_numpy()
        xt, yt = inf.demean(x, t, w), inf.demean(y, t, w)
        b_within = np.sum(w * xt * yt) / np.sum(w * xt ** 2)
        g = pd.DataFrame({"t": t, "w": w, "wx": w * x, "wy": w * y}).groupby("t").sum()
        Pi, xb, yb = g["w"].to_numpy(), (g["wx"] / g["w"]).to_numpy(), (g["wy"] / g["w"]).to_numpy()
        xm, ym = np.average(xb, weights=Pi), np.average(yb, weights=Pi)
        b_between = np.sum(Pi * (xb - xm) * (yb - ym)) / np.sum(Pi * (xb - xm) ** 2)
        Sxx = np.sum(w * (x - np.average(x, weights=w)) ** 2)
        mix = np.sum(w * xt ** 2) / Sxx * b_within + np.sum(Pi * (xb - xm) ** 2) / Sxx * b_between
        C = out["coefs"]
        b = C[(C["hiv"] == q["hiv"]) & (C["sti"] == q["sti"]) & (C["region"] == q["region"]) & (C["term"] == "slope")]
        assert b["est"].iat[0] == pytest.approx(mix, rel=1e-9)
        assert b_within == pytest.approx(inf.ols_summary(d)["slope"], rel=1e-10)     # M6's year-effects slope
        checked += 1
    assert checked >= 1


@needs_data
def test_weighted_pooled_slope_is_the_weighted_no_fe_slope():
    from stif import pipeline
    from stif import pooled_ols as po
    run = pipeline.run_index(pipeline.default_index_config("NH", wcb_draws=199, mode="exclude", weighted=True))
    res = run["res"]
    out = po.compute(res, po.PooledConfig(po.main_years(res)))
    m = out["coefs"][out["coefs"]["term"] == "slope"].merge(res["robustness"], on=["hiv", "sti", "region"])
    assert len(m) and np.allclose(m["est"], m["slope_no_fe"], rtol=1e-10, atol=1e-12)


@needs_data
def test_tables_exports_record_and_hash(nh_run):
    from stif import ols_tools as io
    from stif import pipeline, pooled_ols as po, records
    p = po.PooledConfig((2009, 2024))
    pres = pipeline.run_pooled_ols(nh_run, p)
    assert len(pres["config_hash"]) == 12
    shown = 0
    for k in po.tables_in(pres):
        nt = po.table_num(pres, *k)
        if nt is None:
            continue
        d = nt.display()
        assert len(d) == len(pres["regions"]) and d.columns[0] == "Region"
        if k[0] == "sti":
            assert list(d.columns[1:4]) == ["Intercept α (region FE)", f"{po.STI_SHORT_LABEL[k[2]]} β", "df (β)"]
        notes = po.table_notes(pres, *k)
        assert pres["config_hash"] in notes[-1]
        tex = io.export_latex(nt, po.table_title(pres, *k), notes)
        assert r"$\alpha$" in tex or r"$\beta$" in tex
        shown += 1
    assert shown >= 2
    nt = po.table_num(pres, "summary", "hiv_prevalence")
    assert io.export_png(nt, "T", ["n"])[:8] == b"\x89PNG\r\n\x1a\n" and "| Region |" in io.export_markdown(nt, "T", [])
    base = records.index_record(nh_run["res"], nh_run["pc"])
    r1 = records.index_record(nh_run["res"], nh_run["pc"], pooled=p, report_type="sti_index_pooled_ols")
    r2 = records.index_record(nh_run["res"], nh_run["pc"], pooled=po.PooledConfig((2010, 2024)),
                              report_type="sti_index_pooled_ols")
    assert "pooled_ols" not in base and r1["pooled_ols"]["years"] == [2009, 2024]
    assert len({base["config_hash"], r1["config_hash"], r2["config_hash"]}) == 3
    assert r1["config_hash"] == pres["config_hash"]


@needs_data
def test_rubin_pooling_of_identical_panels_is_the_single_fit(nh_run):
    from stif import pooled_ols as po
    res = nh_run["res"]
    one = po.compute(res, po.PooledConfig((2009, 2024)))
    rows = res["county_index"]
    ch = rows[rows["disease"].isin(["hiv_diagnoses", "hiv_prevalence"]) & rows["w"].notna()][
        ["fips", "disease", "year", "w"]]
    fake = {**res, "mi": {"M": 3, "county_hiv": pd.concat([ch.assign(m=m) for m in range(3)], ignore_index=True)}}
    three = po.compute(fake, po.PooledConfig((2009, 2024)))
    a, b = one["coefs"], three["coefs"]
    assert three["imputations"] == 3 and len(a) == len(b)
    assert np.allclose(a["est"], b["est"], rtol=1e-12)
    ok = np.isfinite(a["se"].to_numpy())
    assert np.allclose(a["se"][ok], b["se"][ok], rtol=1e-12)            # B = 0: T = Ubar, df = nu_com
    assert np.allclose(a["df"][ok], b["df"][ok], rtol=1e-12)


@needs_data
def test_scatter_figures_draw_the_fit_and_export(nh_run):
    from stif import figures, pdf_figures as pf
    from stif import pooled_ols as po
    pres = po.compute(nh_run["res"], po.PooledConfig((2009, 2024)))
    hiv = next(h for h in ("hiv_prevalence", "hiv_diagnoses") if po.figure_regions(pres, h))
    fig = figures.pooled_scatter_fig(pres, hiv)
    lines = [t for t in fig.data if t.mode == "lines"]
    assert len(lines) == len(pres["fits"][pres["fits"]["hiv"] == hiv])          # one fitted line per estimate
    q = pres["fits"][pres["fits"]["hiv"] == hiv].iloc[0]
    ln = po.line(pres, hiv, q["sti"], q["region"])
    d = pres["points"][(pres["points"]["hiv"] == hiv) & (pres["points"]["sti"] == q["sti"])
                       & (pres["points"]["region"] == q["region"])]
    assert len(d) == q["n"]
    xs = np.array([d["x"].min(), d["x"].max()])
    assert any(np.allclose(t.y, ln["alpha"] + ln["beta"] * xs) for t in lines)
    assert pf.pooled_scatter(pres, hiv)[:8] == b"\x89PNG\r\n\x1a\n"
    assert pf.pooled_scatter(pres, hiv, fmt="pdf", caption=True)[:5] == b"%PDF-"
    assert b"<svg" in pf.pooled_scatter(pres, hiv, fmt="svg", caption=True)[:2000]


@needs_data
def test_report_section_is_opt_in_and_the_code_carries_the_pdf_hash(nh_run):
    import json
    from stif import index_lasso as il
    from stif import pipeline, pooled_ols as po, records, reports
    assert "pooled_ols" not in reports.index_sections(None) and "pooled_ols" in reports.INDEX_SECTION_LABELS
    p = po.PooledConfig((2010, 2024))
    base = records.index_record(nh_run["res"], nh_run["pc"])
    _, r0 = pipeline.index_pdf(nh_run, archive=False, appendix=False, sections=["limits"], pooled=p)
    _, r1 = pipeline.index_pdf(nh_run, archive=False, appendix=False, sections=["limits", "pooled_ols"], pooled=p)
    assert "pooled_ols" not in r0 and r0["config_hash"] == base["config_hash"]       # off: hash as before
    assert r1["pooled_ols"]["years"] == [2010, 2024] and r1["config_hash"] != r0["config_hash"]
    cap = {"pdf": False}
    pres = po.compute(nh_run["res"], p)
    pres["config_hash"] = r1["config_hash"]
    reports.index_report(nh_run["res"], nh_run["pc"], nh_run["bt"], r1, appendix=False, capture=cap,
                         sections=["pooled_ols"], pooled_res=pres)
    heads = [e["text"] for e in cap["log"] if e["kind"] in ("h1", "h2")]
    assert "Pooled OLS by region: county-years, one STI index at a time" in heads
    tables = [e for e in cap["log"] if e["kind"] == "table"]
    assert len(tables) >= 2 and all(e["num"] is not None for e in tables)
    assert any(e["kind"] == "figure" for e in cap["log"])
    # the Report tab's code for a report with both opt-in sections carries that report's hash
    lasso = pipeline.run_index_lasso(nh_run, il.LassoConfig())
    _, r2 = pipeline.index_pdf(nh_run, archive=False, appendix=False, sections=["limits", "pooled_ols", "index_lasso"],
                               lasso=lasso, pooled=p)
    z, _ = pipeline.index_code(nh_run, ["python"], archive=False, lasso=lasso["cfg"], pooled=p, report_type="sti_index")
    zf = zipfile.ZipFile(_io.BytesIO(z))
    conf = json.loads(zf.read(next(n for n in zf.namelist() if n.endswith("config.json"))))
    assert r2["config_hash"] in json.dumps(conf)
    z, name = pipeline.index_assets(nh_run, archive=False, appendix=False, sections=["pooled_ols"], pooled=p)
    names = zipfile.ZipFile(_io.BytesIO(z)).namelist()
    assert sum("pooled-ols" in n and n.endswith(".csv") for n in names) >= 2       # numeric CSV per table (D-37)
    assert any("/figures/" in n for n in names) and any(n.endswith("report.qmd") for n in names)


# ---- reproduction code -----------------------------------------------------------------------------------------------
@pytest.fixture(scope="module")
def data_dir(tmp_path_factory):
    from stif import codegen
    d = tmp_path_factory.mktemp("bundle_pooled")
    zipfile.ZipFile(_io.BytesIO(codegen.data_zip(include_restricted=False))).extractall(d)
    return d / "parquet_data"


def _script(run, p, lang, folder):
    from stif import codegen, records
    rec = records.index_record(run["res"], run["pc"], pooled=p, report_type="sti_index_pooled_ols")
    conf = codegen.index_config(run, rec, pooled=p)
    folder.mkdir(parents=True, exist_ok=True)
    for name, text in codegen.index_extras(run).items():
        (folder / name).write_text(text, encoding="utf-8")
    path = folder / codegen.script_name(conf, lang)
    path.write_text(codegen.script(conf, lang), encoding="utf-8")
    return path


def _compare(pres, out: Path, tol: float):
    for name, keys, cols in (("fits", ["hiv", "sti", "region"], ["n", "counties", "r2", "adj_r2", "max_lambda"]),
                             ("coefs", ["hiv", "sti", "region", "term"],
                              ["est", "se", "df", "p", "ci_l", "ci_u", "lambda", "se_ols"]),
                             ("points", ["hiv", "sti", "region", "fips", "year"], ["x", "y", "w"])):
        a = pres[name]
        b = pd.read_csv(out / f"pooled_ols_{name}.csv", keep_default_na=False, na_values=[""], dtype={"fips": str})
        m = a.merge(b, on=keys, suffixes=("_a", "_b"))
        assert len(m) == len(a) == len(b), (name, len(a), len(b), len(m))
        for c in cols:
            u, v = m[f"{c}_a"].astype(float).to_numpy(), m[f"{c}_b"].astype(float).to_numpy()
            assert (np.isnan(u) == np.isnan(v)).all(), (name, c)
            if np.isfinite(u).any():
                err = np.nanmax(np.abs(u - v) / np.maximum(1, np.abs(u)))
                assert err <= tol, (name, c, err)


@needs_data
@pytest.mark.parametrize("mode", ["exclude", "impute"])
def test_python_script_reproduces_pooled_ols_exactly(mode, data_dir, tmp_path):
    from stif import pipeline
    from stif import pooled_ols as po
    kw = dict(wcb_draws=199, mode="exclude") if mode == "exclude" else dict(wcb_draws=199, mi_imputations=6)
    run = pipeline.run_index(pipeline.default_index_config("NH", **kw))
    p = po.PooledConfig((2010, 2024))
    pres = po.compute(run["res"], p)
    if mode == "impute":
        assert pres["imputations"] == 6
        C = pres["coefs"]
        assert (C["df"].dropna() >= 0).all()
    if mode == "impute":                 # the scatter's line: Rubin means = OLS on the imputation-averaged points
        for _, q in pres["fits"].iterrows():
            d = pres["points"][(pres["points"]["hiv"] == q["hiv"]) & (pres["points"]["sti"] == q["sti"])
                               & (pres["points"]["region"] == q["region"])]
            ln = po.line(pres, q["hiv"], q["sti"], q["region"])
            X = np.column_stack([np.ones(len(d)), d["x"]]) * np.sqrt(d["w"].to_numpy())[:, None]
            b, *_ = np.linalg.lstsq(X, d["y"].to_numpy() * np.sqrt(d["w"].to_numpy()), rcond=None)
            assert np.allclose([ln["alpha"], ln["beta"]], b, rtol=1e-9, atol=1e-12)
    path = _script(run, p, "python", tmp_path / "s")
    out = tmp_path / "out"
    env = dict(os.environ, STIF_DATA_DIR=str(data_dir), STIF_OUT_DIR=str(out), MPLBACKEND="Agg")
    r = subprocess.run([sys.executable, "-I", path.name], cwd=path.parent, env=env, capture_output=True, text=True,
                       timeout=1800)
    assert r.returncode == 0, r.stderr[-3000:]
    _compare(pres, out, 0.0)


@needs_data
@pytest.mark.skipif(RSCRIPT is None, reason="Rscript not installed")
def test_r_script_reproduces_pooled_ols_to_rounding(nh_run, data_dir, tmp_path):
    from stif import pooled_ols as po
    sys.path.insert(0, str(Path(__file__).parent))
    from test_codegen import CSV_HOOK, r_has
    if not (r_has("arrow") or r_has("nanoparquet")):
        for f in data_dir.rglob("*.parquet"):
            if not f.with_suffix(".csv").exists():
                pd.read_parquet(f).to_csv(f.with_suffix(".csv"), index=False)
    for p in (po.PooledConfig((2009, 2024)), po.PooledConfig((2015, 2020))):
        pres = po.compute(nh_run["res"], p)
        path = _script(nh_run, p, "r", tmp_path / f"r{p.years[0]}")
        out = tmp_path / f"out{p.years[0]}"
        cmd = ([RSCRIPT, path.name] if (r_has("arrow") or r_has("nanoparquet"))
               else [RSCRIPT, "-e", CSV_HOOK + f'source("{path.name}")'])
        r = subprocess.run(cmd, cwd=path.parent, env=dict(os.environ, STIF_DATA_DIR=str(data_dir),
                                                           STIF_OUT_DIR=str(out)),
                           capture_output=True, text=True, timeout=1800)
        assert r.returncode == 0, r.stderr[-3000:]
        _compare(pres, out, 1e-6)
