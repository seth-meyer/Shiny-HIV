"""Smoke tests for the deliverables: both PDF reports build for a small state, every report records the required
configuration, the archive writes PDF + JSON + log line, the Methods equations render, and the app object builds.

# R: testthat::expect_true(file.exists(rmarkdown::render(...))) and friends.
"""
from __future__ import annotations

import importlib.util
import json

import numpy as np
import pytest

from conftest import ROOT, needs_data

REQUIRED = ("state", "counties", "regional_assignments", "index_base_year", "weighting", "model_specifications",
            "evaluation_period", "suppression_mode", "config_hash")


def test_every_methods_equation_renders():
    from stif import methods
    n = 0
    for sec in methods.sections().values():
        for block in sec["blocks"] if isinstance(sec, dict) else sec:
            kind, body = (block[0], block[1]) if isinstance(block, (list, tuple)) else (None, None)
            if kind == "eq":
                assert methods.render_equation(body, "png", 12, 100)[:4] == b"\x89PNG"
                n += 1
    assert n >= 20


def test_inline_math_is_display_size_and_on_the_baseline():
    """Methods tab (D-68): inline $...$ math is drawn at the display equations' point size, shown at its natural size
    (no em clamp), and lowered so its baseline sits on the text baseline."""
    import re

    from stif import methods
    from stif.tabs import methods_tab

    def pt(svg: bytes, attr: str) -> float:
        return float(re.search(rf'{attr}="([\d.]+)pt"', svg.decode()).group(1))

    for tex in (r"$M_C$", r"$(\sum \pi\ddot x\ddot y)^2/(\sum\pi\ddot x^2\sum\pi\ddot y^2)$", r"$\hat\beta^{FE}$"):
        svg, base = methods.render_inline(tex, methods_tab.EQ_PT)
        h = pt(svg, "height")
        assert 0 < base < h                                       # the baseline lies inside the image
        # same type size as the display renderer: equal widths up to the two renderers' different padding
        assert abs((pt(svg, "width") - 2 * 0.02 * 72)
                   - (pt(methods.render_equation(tex, "svg", methods_tab.EQ_PT), "width") - 2 * 0.04 * 72)) < 0.5
    html = str(methods_tab._md(r"so $M_C$ holds"))
    assert 'class="stif-math"' in html and "vertical-align:-" in html and "1.15em" not in html


@needs_data
def test_interactions_add_centred_product_columns():
    from stif import forecast as fc
    base = fc.Spec(target="hiv_diagnoses")
    full = fc.Spec(target="hiv_diagnoses", interactions=("own_x_cov", "cov_x_cov"), spatial=("own",))
    pool = fc.pool_counties("DE", "state", (), base)
    X0 = fc.design_matrix(pool, base)[0]
    X1 = fc.design_matrix(pool, full)[0]
    assert X1.shape[1] > X0.shape[1]
    assert fc.interaction_pairs(full, list(X1.columns))                # 3 own x cov + 3 cov x cov pairs
    assert len(fc.interaction_pairs(full, list(X1.columns))) == 6


@needs_data
def test_index_report_records_everything(tmp_path, monkeypatch):
    from stif import pipeline, reports
    monkeypatch.setattr(reports, "REPORTS_DIR", tmp_path)
    monkeypatch.setattr(reports, "REPORT_LOG", tmp_path / "report_log.jsonl")
    monkeypatch.setattr(reports, "REPORT_ARCHIVE", True)            # this test is about the archive (D-62 switch)
    run = pipeline.run_index(pipeline.default_index_config("DE", weighted=True, wcb_draws=199))
    pdf, rec = pipeline.index_pdf(run, archive=True)
    assert pdf[:5] == b"%PDF-" and rec["config_hash"].encode() in pdf     # hash is in the metadata
    for k in REQUIRED:
        assert k in rec, k
    assert rec["weighting"]["enabled"] is True
    files = sorted(p.suffix for p in tmp_path.iterdir())
    assert files == [".json", ".jsonl", ".pdf"]
    logged = json.loads((tmp_path / "report_log.jsonl").read_text().splitlines()[-1])
    assert logged["config_hash"] == rec["config_hash"]


@needs_data
def test_ml_report_records_everything():
    from stif import forecast as fc
    from stif import pipeline, reports
    spec = fc.Spec(interactions=("own_x_cov",), spatial=("own",))
    run = pipeline.run_forecast("DE", spec, ("Ridge", "LASSO"))
    act = run["actual"]
    yt = int(act.loc[act["rate"].notna(), "year"].max()) - 1
    ctx = pipeline.ml_context(run, yt, run["pool"][0], run["pool"])
    pdf, rec = pipeline.ml_pdf(ctx, list(reports.ML_SECTION_LABELS), archive=False)
    assert pdf[:5] == b"%PDF-"
    for k in REQUIRED:
        assert k in rec, k
    assert rec["model_specifications"]["interactions"]
    assert rec["report_sections"]


@needs_data
def test_config_hash_is_deterministic():
    from stif import pipeline, records
    run = pipeline.run_index(pipeline.default_index_config("DE", wcb_draws=199))
    a = records.index_record(run["res"], run["pc"])
    b = records.index_record(run["res"], run["pc"])
    assert a["config_hash"] == b["config_hash"]


@needs_data
def test_data_limitations_raise_plain_errors():
    from stif import forecast as fc
    from stif import pipeline
    with pytest.raises(pipeline.RunError, match="Alaska"):
        pipeline.run_index(pipeline.default_index_config("AK", wcb_draws=199))
    with pytest.raises(pipeline.RunError, match="fewer than two counties"):
        pipeline.run_forecast("DC", fc.Spec(), ("Ridge",))


@needs_data
def test_app_object_builds():
    spec = importlib.util.spec_from_file_location("shiny_hiv_app", ROOT / "shiny-hiv-app.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    assert mod.app is not None


@needs_data
def test_population_parquet_matches_census_2020():
    from stif import data
    p = data.population()
    a = p[(p["source"] == "atlas_total") & (p["year"] == 2020)].set_index("fips")["population"]
    c = p[(p["source"] == "census2020")].set_index("fips")["population"]
    j = a.to_frame("a").join(c.rename("c"), how="inner").dropna()
    assert len(j) > 2900
    assert np.median(np.abs(j["a"] / j["c"] - 1)) < 0.001       # implied denominators reproduce the Census


# ---- ACS in the population parquet ------------------------------------------------------------------------------
@needs_data
def test_acs_codes_match_the_map():
    """Retired ACS codes are recoded; every ACS code is drawable except Valdez-Cordova (split 2019, kept as is)."""
    from stif import data
    p = data.population()
    a = p[p["source"] == "acs5"]
    assert not a.duplicated(["fips", "year"]).any()
    assert not set(a["fips"]) & {"46113", "02270", "51515"}
    assert set(a["fips"]) - set(data.county_info()["fips"]) <= {"02261"}
    assert set(a["method"]) <= {"published", "recoded", "merged"}
    assert (a["population"] > 0).all()


@needs_data
def test_acs_weights_need_no_fallback_outside_ak_ct():
    """With ACS weights, no assigned county of a state falls back to AtlasPlus totals (AK and CT change codes)."""
    from stif import data
    from stif import sti_index as si
    from stif.config import FIPS_TO_USPS
    p = data.population()
    years = sorted(p.loc[p["source"] == "acs5", "year"].unique())
    for y in (years[0], years[-1]):
        for st in sorted(set(FIPS_TO_USPS.values()) - {"AK", "CT"}):
            _, notes = si.pop_weights(st, "acs5", int(y), tuple(data.county_names(st)))
            assert not [n for n in notes if "missing" in n], (st, y, notes)


def test_read_acs_recodes_and_merges(tmp_path):
    import pandas as pd
    spec = importlib.util.spec_from_file_location("build_population", ROOT / "scripts" / "build_population.py")
    bp = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(bp)
    pd.DataFrame({"GEOID": ["46113", "51515", "51019", "55025"], "year": 2012,
                  "population": [100, 10, 60, 500]}).to_parquet(tmp_path / "acs5_population_2012.parquet")
    out = bp.read_acs([tmp_path]).set_index("fips")
    assert out.loc["46102", "population"] == 100 and out.loc["46102", "method"] == "recoded"
    assert out.loc["51019", "population"] == 70 and out.loc["51019", "method"] == "merged"
    assert out.loc["55025", "method"] == "published" and len(out) == 3
    pd.DataFrame({"GEOID": ["46113", "46102"], "year": 2013,
                  "population": [1, 2]}).to_parquet(tmp_path / "acs5_population_2013.parquet")
    with pytest.raises(SystemExit, match="collide"):
        bp.read_acs([tmp_path])
