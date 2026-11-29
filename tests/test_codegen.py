"""Reproduction code (stif/codegen.py): the generated scripts rebuild the app's numbers outside the app.

* The Python scripts reproduce the app exactly: the STI Index (New Hampshire, wild cluster bootstrap included) and
  the forecasts (Delaware, Ridge and LASSO with interactions and a neighbour lag).
* The R scripts run when Rscript is installed and agree to rounding on every deterministic quantity. They read the
  parquet files through arrow or nanoparquet; when neither is installed the test gives them CSV copies through the
  scripts' `stif_read_parquet` hook. The forecast test also needs glmnet.
* parquet_data.zip carries every data file with a correct md5 manifest, and flags or leaves out the restricted ones.

# R: testthat::expect_equal(read.csv("output_index_NH/results_cr2.csv")$slope, app$slope, tolerance = 1e-10)
"""
from __future__ import annotations

import hashlib
import io
import json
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
from stif.config import NAIVE

pytestmark = needs_data

RSCRIPT = shutil.which("Rscript")
CHAR_COLS = ["state", "fips", "county", "disease", "cases_flag", "rate_flag", "obs_status", "prev_status",
             "source_file", "source", "method", "nbr", "GEOID", "jurisdiction", "cbo_name", "county_name"]
CSV_HOOK = r'''
stif_read_parquet <- function(p) {
  csv <- sub("\\.parquet$", ".csv", p)
  hdr <- names(read.csv(csv, nrows = 1, check.names = FALSE))
  chr <- intersect(hdr, c(%s))
  read.csv(csv, colClasses = setNames(rep("character", length(chr)), chr), na.strings = c("", "NA"),
           check.names = FALSE)
}
''' % ", ".join(f'"{c}"' for c in CHAR_COLS)


# ---- helpers ---------------------------------------------------------------------------------------------------------
@pytest.fixture(scope="module")
def data_dir(tmp_path_factory):
    """parquet_data.zip unpacked once (without the restricted files, which no script reads)."""
    from stif import codegen
    d = tmp_path_factory.mktemp("bundle")
    zipfile.ZipFile(io.BytesIO(codegen.data_zip(include_restricted=False))).extractall(d)
    return d / "parquet_data"


def write_scripts(conf: dict, folder: Path, extras: dict | None = None) -> dict:
    from stif import codegen
    folder.mkdir(parents=True, exist_ok=True)
    for name, text in (extras or {}).items():
        (folder / name).write_text(text, encoding="utf-8")
    out = {}
    for lang in ("python", "r"):
        p = folder / codegen.script_name(conf, lang)
        p.write_text(codegen.script(conf, lang), encoding="utf-8")
        out[lang] = p
    return out


def run_python(script: Path, data: Path, out: Path):
    env = dict(os.environ, STIF_DATA_DIR=str(data), STIF_OUT_DIR=str(out), MPLBACKEND="Agg")
    r = subprocess.run([sys.executable, "-I", script.name], cwd=script.parent, env=env, capture_output=True,
                       text=True, timeout=1800)
    assert r.returncode == 0, r.stderr[-3000:]


def r_has(*pkgs) -> bool:
    expr = " && ".join(f'requireNamespace("{p}", quietly = TRUE)' for p in pkgs)
    r = subprocess.run([RSCRIPT, "-e", f"cat(isTRUE({expr}))"], capture_output=True, text=True, timeout=120)
    return r.stdout.strip().endswith("TRUE")


def run_r(script: Path, data: Path, out: Path):
    env = dict(os.environ, STIF_DATA_DIR=str(data), STIF_OUT_DIR=str(out))
    if r_has("arrow") or r_has("nanoparquet"):
        cmd = [RSCRIPT, script.name]
    else:                                                 # no parquet reader in this R: read CSV copies instead
        for p in data.rglob("*.parquet"):
            pd.read_parquet(p).to_csv(p.with_suffix(".csv"), index=False)
        cmd = [RSCRIPT, "-e", CSV_HOOK + f'source("{script.name}")']
    r = subprocess.run(cmd, cwd=script.parent, env=env, capture_output=True, text=True, timeout=1800)
    assert r.returncode == 0, (r.stdout[-1500:], r.stderr[-3000:])


def max_diff(ref: pd.DataFrame, got: pd.DataFrame, keys: list, cols: list) -> dict:
    m = ref.merge(got, on=keys, suffixes=("_a", "_b"))
    assert len(m) == len(ref) == len(got), (len(ref), len(got), len(m))
    out = {}
    for c in cols:
        u, v = m[f"{c}_a"].astype(float).to_numpy(), m[f"{c}_b"].astype(float).to_numpy()
        assert (np.isnan(u) == np.isnan(v)).all(), f"{c}: missing in one and not the other"
        out[c] = float(np.nanmax(np.abs(u - v) / np.maximum(1, np.abs(u)))) if np.isfinite(u).any() else 0.0
    return out


# ---- runs shared by the tests ----------------------------------------------------------------------------------------
@pytest.fixture(scope="module")
def nh_index(data_dir, tmp_path_factory):
    from stif import codegen, pipeline, records
    run = pipeline.run_index(pipeline.default_index_config("NH", wcb_draws=199, mode="exclude"))
    assert run["cfg"].sti_forecast == "ml"                 # the default since D-45: the bundle carries the forecasts
    rec = records.index_record(run["res"], run["pc"])
    conf = codegen.index_config(run, rec)
    scripts = write_scripts(conf, tmp_path_factory.mktemp("nh_index"), codegen.index_extras(run))
    return run, rec, conf, scripts


@pytest.fixture(scope="module")
def nh_index_ols(data_dir, tmp_path_factory):
    """The paper's pooled-OLS 2024 STI forecast (D-25), which the scripts refit themselves."""
    from stif import codegen, pipeline, records
    run = pipeline.run_index(pipeline.default_index_config("NH", wcb_draws=199, mode="exclude", sti_forecast="ols"))
    rec = records.index_record(run["res"], run["pc"])
    conf = codegen.index_config(run, rec)
    assert "sti_forecasts_2024.csv" not in codegen.index_extras(run)
    scripts = write_scripts(conf, tmp_path_factory.mktemp("nh_index_ols"), codegen.index_extras(run))
    return run, rec, conf, scripts


@pytest.fixture(scope="module")
def nh_index_mi(data_dir, tmp_path_factory):
    """The default suppression mode: suppressed HIV counts multiply imputed (D-44)."""
    from stif import codegen, pipeline, records
    run = pipeline.run_index(pipeline.default_index_config("NH", wcb_draws=199, mi_imputations=8))
    assert run["res"]["mi"]["M"] == 8 and len(run["res"]["mi"]["draws"])
    rec = records.index_record(run["res"], run["pc"])
    conf = codegen.index_config(run, rec)
    scripts = write_scripts(conf, tmp_path_factory.mktemp("nh_index_mi"), codegen.index_extras(run))
    return run, rec, conf, scripts


@pytest.fixture(scope="module")
def de_forecast(data_dir, tmp_path_factory):
    from stif import codegen, pipeline, records
    from stif import forecast as fc
    spec = fc.Spec(interactions=("own_x_cov",), spatial=("own",))
    run = pipeline.run_forecast("DE", spec, ("Ridge", "LASSO"), "state")
    act = run["actual"]
    year_t = int(act.loc[act["rate"].notna(), "year"].max()) - 1
    ctx = pipeline.ml_context(run, year_t, run["pool"][0], run["pool"])
    rec = records.ml_record(ctx, ["summary"], None)
    conf = codegen.forecast_config(ctx, rec)
    scripts = write_scripts(conf, tmp_path_factory.mktemp("de_forecast"))
    return run, ctx, rec, conf, scripts


# ---- script text -------------------------------------------------------------------------------------------------------
def test_scripts_carry_the_report_hash_and_the_llm_note(nh_index, de_forecast):
    for rec, scripts in ((nh_index[1], nh_index[3]), (de_forecast[2], de_forecast[4])):
        for lang, p in scripts.items():
            text = p.read_text(encoding="utf-8")
            head = "\n".join(text.splitlines()[:25])
            assert rec["config_hash"] in head
            assert "paste this script into an LLM" in head.replace("\n# ", " ").replace("\n#", " ")
            assert "#@@" not in text, f"{lang}: an unfilled placeholder"
            assert "import stif" not in text and "from stif" not in text, "scripts must not need the app"


def test_generated_python_is_clean(nh_index, de_forecast):
    pyflakes = pytest.importorskip("pyflakes.api")
    from pyflakes.reporter import Reporter
    for p in (nh_index[3]["python"], de_forecast[4]["python"]):
        err = io.StringIO()
        n = pyflakes.check(p.read_text(encoding="utf-8"), str(p), Reporter(err, err))
        assert n == 0, err.getvalue()


def test_bundle_contents_follow_the_language_choice(nh_index):
    from stif import codegen
    run, rec = nh_index[0], nh_index[1]
    for langs, want in ((["python"], {".py"}), (["r"], {".R"}), (["python", "r"], {".py", ".R"})):
        zbytes, name = codegen.index_bundle(run, rec, langs)
        z = zipfile.ZipFile(io.BytesIO(zbytes))
        top = name.removesuffix(".zip")
        assert all(n.startswith(top + "/") for n in z.namelist()), "one folder per bundle"
        names = {n.removeprefix(top + "/") for n in z.namelist()}
        assert {Path(n).suffix for n in names if n.startswith("reproduce_")} == want
        assert {"config.json", "README.md"} <= names
        assert rec["config_hash"] in name
        assert json.loads(z.read(f"{top}/config.json"))["config_hash"] == rec["config_hash"]


def test_bundle_unzipped_beside_parquet_data_runs(nh_index, data_dir, tmp_path):
    """The recipient's path: both zips unzipped into one folder, the script run with no environment variables."""
    from stif import codegen
    zbytes, name = codegen.index_bundle(nh_index[0], nh_index[1], ["python"])
    zipfile.ZipFile(io.BytesIO(zbytes)).extractall(tmp_path)
    shutil.copytree(data_dir, tmp_path / "parquet_data")
    folder = tmp_path / name.removesuffix(".zip")
    env = {k: v for k, v in os.environ.items() if not k.startswith("STIF_")} | {"MPLBACKEND": "Agg"}
    r = subprocess.run([sys.executable, "-I", "reproduce_index_NH.py"], cwd=folder, env=env, capture_output=True,
                       text=True, timeout=900)
    assert r.returncode == 0, r.stderr[-2000:]
    assert (folder / "output_index_NH_python" / "results_cr2.csv").exists()


def test_data_zip_manifest_and_restricted_files(tmp_path):
    from stif import codegen
    for include in (True, False):
        z = zipfile.ZipFile(io.BytesIO(codegen.data_zip(include_restricted=include)))
        names = set(z.namelist())
        readme = z.read("parquet_data/README.md").decode()
        has_ehe = any(n.startswith("parquet_data/ehe/") for n in names)
        assert has_ehe == include
        assert ("**PS21-2102 extracts:**" in readme) == include     # the note on the ehe/ files (D-62; was D-19)
        for rel in codegen.DATA_FILES:
            if (codegen.DATA / rel).exists() and (include or rel not in codegen.RESTRICTED):
                body = z.read(f"parquet_data/{rel}")
                assert hashlib.md5(body).hexdigest() in readme, rel
        for kind, files in codegen.USES.items():
            assert set(files) <= {n.removeprefix("parquet_data/") for n in names}, kind


# ---- Python: exact ---------------------------------------------------------------------------------------------------
def test_python_index_script_reproduces_multiple_imputation_exactly(nh_index_mi, data_dir, tmp_path):
    run, _, _, scripts = nh_index_mi
    out = tmp_path / "out"
    run_python(scripts["python"], data_dir, out)
    res = run["res"]
    read = lambda f: pd.read_csv(out / f, dtype={"fips": str})        # noqa: E731
    checks = [
        ("county_index.csv", res["county_index"], ["fips", "disease", "year"], ["rate", "w", "w_state", "base"]),
        ("region_index.csv", res["region_index"], ["region", "disease", "year"], ["w_bar", "w_state_bar", "n_obs"]),
        ("results_cr2.csv", res["results_cr2"], ["sample", "hiv", "sti", "region"],
         ["slope", "r2_partial", "se", "df", "p", "ci_l", "ci_u", "mi_lambda"]),
        ("results_twfe.csv", res["results_twfe"], ["sample", "hiv", "sti", "region"],                     # D-60
         ["slope", "r2_partial", "se", "df", "p", "ci_l", "ci_u", "mi_lambda"]),
        ("robustness.csv", res["robustness"], ["hiv", "sti", "region"], ["slope", "slope_county_fe", "loo_min"]),
        ("cross_section.csv", res["cross_section"], ["hiv", "sti", "region", "year"], ["slope", "r"]),
        ("index_performance.csv", run["pc"], ["weighting", "region", "hiv", "sti"], ["rmse_model", "skill"]),
    ]
    for f, ref, keys, cols in checks:
        d = max_diff(ref, read(f), keys, cols)
        assert max(d.values()) < 1e-10, (f, d)


def test_mi_bundle_carries_the_imputations(nh_index_mi):
    from stif import codegen
    zbytes, name = codegen.index_bundle(nh_index_mi[0], nh_index_mi[1], ["python", "r"])
    z = zipfile.ZipFile(io.BytesIO(zbytes))
    imp = pd.read_csv(io.BytesIO(z.read(f"{name.removesuffix('.zip')}/imputations.csv")), dtype={"fips": str})
    draws = nh_index_mi[0]["res"]["mi"]["draws"]
    assert len(imp) == len(draws) and imp.filter(regex=r"^m\d+$").isin([1, 2, 3, 4]).all().all()



def test_python_index_script_reproduces_the_app_exactly(nh_index, data_dir, tmp_path):
    run, _, _, scripts = nh_index
    out = tmp_path / "out"
    run_python(scripts["python"], data_dir, out)
    res = run["res"]
    read = lambda f: pd.read_csv(out / f, dtype={"fips": str})        # noqa: E731
    checks = [
        ("county_index.csv", res["county_index"], ["fips", "disease", "year"], ["rate", "w", "w_state", "base"]),
        ("region_index.csv", res["region_index"], ["region", "disease", "year"], ["w_bar", "w_state_bar", "n_obs"]),
        ("results_cr2.csv", res["results_cr2"], ["sample", "hiv", "sti", "region"],
         ["slope", "r2_partial", "se", "df", "p", "ci_l", "ci_u"]),
        ("results_wcb.csv", res["results_wcb"], ["sample", "hiv", "sti", "region"], ["slope", "p", "ci_l", "ci_u"]),
        ("results_twfe.csv", res["results_twfe"], ["sample", "hiv", "sti", "region"],                     # D-60
         ["slope", "r2_partial", "se_ols", "p", "ci_l", "ci_u"]),
        ("index_performance.csv", run["pc"], ["weighting", "region", "hiv", "sti"], ["rmse_model", "skill"]),
    ]
    for f, ref, keys, cols in checks:
        d = max_diff(ref, read(f), keys, cols)
        assert max(d.values()) < 1e-10, (f, d)


def test_python_index_script_reproduces_the_ols_forecast_path(nh_index_ols, data_dir, tmp_path):
    run, _, _, scripts = nh_index_ols
    out = tmp_path / "out"
    run_python(scripts["python"], data_dir, out)
    res = run["res"]
    read = lambda f: pd.read_csv(out / f, dtype={"fips": str})        # noqa: E731
    for f, ref, keys, cols in [
            ("county_index.csv", res["county_index"], ["fips", "disease", "year"], ["rate", "w", "rate_upr"]),
            ("results_cr2.csv", res["results_cr2"], ["sample", "hiv", "sti", "region"], ["slope", "se", "p"])]:
        d = max_diff(ref, read(f), keys, cols)
        assert max(d.values()) < 1e-10, (f, d)


def test_python_forecast_script_reproduces_the_app_exactly(de_forecast, data_dir, tmp_path):
    run, ctx, _, _, scripts = de_forecast
    out = tmp_path / "out"
    run_python(scripts["python"], data_dir, out)
    bt = run["bt"]
    d = max_diff(bt["preds"], pd.read_csv(out / "predictions.csv", dtype={"fips": str}), ["model", "fips", "year"],
                 ["pred_log", "lo_log", "hi_log"])
    assert max(d.values()) < 1e-10, d
    d = max_diff(bt["fits"], pd.read_csv(out / "fits.csv"), ["model", "year"], ["alpha", "n_nonzero", "cv_rmse"])
    assert max(d.values()) < 1e-10, d
    d = max_diff(bt["coefs"], pd.read_csv(out / "coefficients.csv"), ["model", "year", "feature"], ["coef"])
    assert max(d.values()) < 1e-10, d
    mc = pd.read_csv(out / "model_comparison.csv")
    assert list(mc.loc[mc["preferred"], "model"]) == [ctx["pick"]]


# ---- R: deterministic quantities to rounding -------------------------------------------------------------------------
@pytest.mark.skipif(RSCRIPT is None, reason="Rscript not installed")
def test_r_index_script_agrees(nh_index, data_dir, tmp_path):
    if not r_has("jsonlite"):
        pytest.skip("R package jsonlite not installed")
    run, _, _, scripts = nh_index
    out = tmp_path / "out"
    run_r(scripts["r"], data_dir, out)
    res = run["res"]
    read = lambda f: pd.read_csv(out / f, dtype={"fips": str})        # noqa: E731
    checks = [
        ("county_index.csv", res["county_index"], ["fips", "disease", "year"], ["w", "w_state"]),
        ("region_index.csv", res["region_index"], ["region", "disease", "year"], ["w_bar", "w_state_bar"]),
        ("results_cr2.csv", res["results_cr2"], ["sample", "hiv", "sti", "region"], ["slope", "se", "df", "p"]),
        ("results_twfe.csv", res["results_twfe"], ["sample", "hiv", "sti", "region"],                     # D-60
         ["slope", "r2_partial", "se_ols"] + (["se", "df", "p"] if res["method"] == "CR2" else [])),
        ("index_performance.csv", run["pc"], ["weighting", "region", "hiv", "sti"], ["rmse_model", "skill"]),
    ]
    for f, ref, keys, cols in checks:
        d = max_diff(ref, read(f), keys, cols)
        assert max(d.values()) < 1e-8, (f, d)


@pytest.mark.skipif(RSCRIPT is None, reason="Rscript not installed")
def test_r_forecast_script_agrees(de_forecast, data_dir, tmp_path):
    if not r_has("glmnet"):
        pytest.skip("R package glmnet not installed")
    run, _, _, _, scripts = de_forecast
    out = tmp_path / "out"
    run_r(scripts["r"], data_dir, out)
    ref = run["bt"]["preds"]
    got = pd.read_csv(out / "predictions.csv", dtype={"fips": str})
    m = ref.merge(got, on=["model", "fips", "year"], suffixes=("_a", "_b"))
    assert len(m) == len(ref) == len(got)
    m["err"] = (m["pred_log_a"] - m["pred_log_b"]).abs()
    exact = m["model"].isin(["Ridge", NAIVE])
    assert m.loc[exact, "err"].max() < 1e-8                # closed-form Ridge and the naive forecast: to rounding
    # LASSO: where both languages choose the same penalty, forecasts agree to the solvers' tolerance; a year whose
    # cross-validation ties within that tolerance can choose a neighbouring grid value (codegen.AGREE).
    fits = run["bt"]["fits"].merge(pd.read_csv(out / "fits.csv"), on=["model", "year"], suffixes=("_a", "_b"))
    fl = fits[fits["model"] == "LASSO"]
    same = fl.loc[np.isclose(fl["alpha_a"], fl["alpha_b"], rtol=1e-9), "year"]
    assert len(same) >= 0.8 * len(fl), fl[["year", "alpha_a", "alpha_b"]]
    lasso = m[(m["model"] == "LASSO") & m["year"].isin(same)]
    assert lasso["err"].max() < 1e-3


@pytest.fixture(scope="module")
def nh_index_wcb(data_dir, tmp_path_factory):
    """WCB as the run's method, so the two-way table carries bootstrap intervals (D-60)."""
    from stif import codegen, pipeline, records
    run = pipeline.run_index(pipeline.default_index_config("NH", wcb_draws=199, mode="exclude", inference="WCB",
                                                           sti_forecast="ols"))
    rec = records.index_record(run["res"], run["pc"])
    conf = codegen.index_config(run, rec)
    return run, rec, conf, write_scripts(conf, tmp_path_factory.mktemp("nh_index_wcb"), codegen.index_extras(run))


def test_python_index_script_reproduces_the_twfe_bootstrap_exactly(nh_index_wcb, data_dir, tmp_path):
    run, _, _, scripts = nh_index_wcb
    out = tmp_path / "out"
    run_python(scripts["python"], data_dir, out)
    res = run["res"]
    assert set(res["results_twfe"]["method"]) == {"WCB"}
    d = max_diff(res["results_twfe"], pd.read_csv(out / "results_twfe.csv"), ["sample", "hiv", "sti", "region"],
                 ["slope", "p", "ci_l", "ci_u", "se_cluster"])
    assert max(d.values()) < 1e-10, d
    d = max_diff(res["results_wcb"], pd.read_csv(out / "results_wcb.csv"), ["sample", "hiv", "sti", "region"],
                 ["p", "ci_l", "ci_u"])
    assert max(d.values()) < 1e-10, d                                   # the year-effects stream is untouched
