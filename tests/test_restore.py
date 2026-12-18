"""Restoring a run from its configuration hash (D-58, stif/restore.py).

The test that matters: a record read back gives the same configuration, so computing it again gives the same hash.
For the index that is checked end to end (run -> record -> settings -> config -> record hash); for forecasts, the
settings give back the same Spec, models, pool, basket, county and year.

# R: testthat::expect_identical(settings_from_record(rec)$base_year, cfg$base_year), and so on for each field.
"""
from __future__ import annotations

import io
import json
import zipfile

import pytest

from conftest import ROOT, needs_data


# ---- the hash in what was pasted ----------------------------------------------------------------------------------------
@pytest.mark.parametrize("text, want", [
    ("3a9da21e9bdf", "3a9da21e9bdf"),
    ("  3A9DA21E9BDF \n", "3a9da21e9bdf"),
    ("configuration 3a9da21e9bdf · page 4", "3a9da21e9bdf"),
    ("20261125-152419_sti_index_CA_3a9da21e9bdf.pdf", "3a9da21e9bdf"),
    ("3a9da21e9bdf and 3a9da21e9bdf", "3a9da21e9bdf"),
    ("3a9da21e9bdf 6b3303d839c8", None),            # two different hashes: ambiguous
    ("3a9da21e9bd", None),                          # 11 characters
    ("3a9da21e9bdf0", None),                        # 13 hex characters: not a hash
    ("", None), (None, None), ("not a hash", None),
])
def test_normalise_hash(text, want):
    from stif import restore
    assert restore.normalise_hash(text) == want


# ---- finding the record -----------------------------------------------------------------------------------------------
def _fake_record(**extra):
    from stif import reports
    rec = {"report_type": "sti_index", "state": "DE", "index_base_year": 2019, "suppression_mode": "exclude",
           "regional_assignments": {"R1": {"name": "North", "counties": [{"fips": "10003", "county": "New Castle"}]}},
           "weighting": {"enabled": False, "source": "atlas_total", "pop_year": 2019},
           "model_specifications": {"inference_setting": "CR2", "wcb_draws": 9999, "sti_2024_forecast": "not used"},
           "evaluation_period": {"predictive_check_years": [2017, 2024]}, **extra}
    return reports.finalize_record(rec)


@pytest.mark.parametrize("form", ["json", "log", "code_zip", "assets_zip"])
def test_find_record_in_each_archive_form(tmp_path, form):
    from stif import restore
    rec = _fake_record()
    h = rec["config_hash"]
    if form == "json":
        (tmp_path / f"20261127-100000_sti_index_DE_{h}.json").write_text(json.dumps({**rec, "pdf": "x.pdf"}))
    elif form == "log":
        (tmp_path / "report_log.jsonl").write_text(json.dumps(_fake_record(state="DE")) + "\n" + json.dumps(rec) + "\n")
    else:
        buf = io.BytesIO()
        with zipfile.ZipFile(buf, "w") as z:
            inner = "config.json" if form == "code_zip" else "record.json"
            z.writestr(f"bundle_{h}/{inner}", json.dumps(rec))
        (tmp_path / f"20261127-100000_sti_index_DE_{h}_{form.split('_')[0]}.zip").write_bytes(buf.getvalue())
    got, where = restore.find_record(f"configuration {h}", tmp_path)
    assert got["config_hash"] == h and where.startswith("reports/")
    assert restore.settings(got)["assignment"] == {"10003": "R1"}


def test_find_record_refuses_missing_edited_and_unreadable(tmp_path):
    from stif import restore
    with pytest.raises(restore.RestoreError, match="Paste a configuration hash"):
        restore.find_record("hello", tmp_path)
    rec = _fake_record()
    h = rec["config_hash"]
    with pytest.raises(restore.RestoreError, match="No archived report"):
        restore.find_record(h, tmp_path)
    edited = {**rec, "index_base_year": 2010}                          # changed after it was hashed
    (tmp_path / f"x_{h}.json").write_text(json.dumps(edited))
    with pytest.raises(restore.RestoreError, match="no longer matches its own hash"):
        restore.find_record(h, tmp_path)
    (tmp_path / f"y_{h}.zip").write_bytes(b"not a zip")                 # skipped, not an error
    (tmp_path / f"z_{h}.json").write_text(json.dumps(rec))
    assert restore.find_record(h, tmp_path)[0]["index_base_year"] == 2019


def test_differences_name_the_hashed_fields():
    from stif import restore
    a = _fake_record()
    b = {**a, "index_base_year": 2010, "weighting": {**a["weighting"], "pop_year": 2010}, "generated": "x",
         "app_version": "9.9.9"}
    assert restore.differences(a, a) == []
    assert restore.differences(a, b) == ["index_base_year", "weighting.pop_year"]   # release and timestamp ignored


# ---- index: record -> settings -> the same configuration and the same hash -------------------------------------------
@pytest.fixture(scope="module")
def nh_custom():
    """New Hampshire with nothing at its default: base 2012, ACS weights, WCB with 999 draws, pooled-OLS 2024 STIs,
    a narrower predictive check, named regions."""
    from stif import pipeline
    cfg = pipeline.default_index_config("NH", base_year=2012, weighted=True, pop_source="acs5", pop_year=2012,
                                        mode="exclude", inference="WCB", wcb_draws=999, eval_years=(2015, 2023),
                                        sti_forecast="ols",
                                        region_names=(("R1", "North"), ("R2", "Lakes"), ("R3", ""), ("R4", "Seacoast")))
    return pipeline.run_index(cfg)


@needs_data
def test_index_settings_give_back_the_configuration_and_its_hash(nh_custom):
    from stif import pooled_ols as po, records, restore
    from stif.archive.index_ols import model as io_
    run, cfg = nh_custom, nh_custom["res"]["cfg"]
    o = io_.OLSConfig(years=(2010, 2024), cross=("syphilis", "gonorrhea"), cross_intercept=False,
                      dynamic=("chlamydia", "ar1"), diag_prev_lag=True)
    p = po.PooledConfig((2012, 2020))
    for kind, ols, pooled in (("sti_index", o, p), ("sti_index_ols", o, None), ("sti_index_pooled_ols", None, p),
                              ("sti_index", None, None)):
        rec = {**records.index_record(run["res"], run["pc"], ols=ols, pooled=pooled, report_type=kind),
               "report_sections": ["summary", "map"], "math_appendix": False}
        s = restore.settings(rec)
        assert s["kind"] == "index" and s["report_type"] == kind 
        assert s["notes"] == ([restore.INDEX_OLS_RETIRED] if ols else [])
        assert restore.index_config(s, placebo_reps=cfg.placebo_reps) == cfg           # every field of the config
        assert restore.ols_config(s) == (ols.normalised() if ols else None)
        assert restore.pooled_config(s) == (pooled.normalised() if pooled else None)
        assert s["sections"] == ["summary", "map"] and s["appendix"] is False
        again = restore.index_check_record(run, s)                                       # what the app compares
        assert again["config_hash"] == rec["config_hash"] and restore.differences(rec, again) == []


@needs_data
def test_index_settings_read_placebo_and_say_what_cannot_be_set(nh_custom):
    from stif import records, restore
    rec = records.index_record(nh_custom["res"], nh_custom["pc"])
    ms = {**rec["model_specifications"], "inference_setting": "placebo", "placebo_reps": 400, "placebo_draws": 399,
          "wcb_draws": 2500}
    s = restore.index_settings({**rec, "model_specifications": ms, "hash_version": "1.2.2",
                                "data_versions": {**rec["data_versions"], "atlas_county_panel.parquet": "2000-01-01"}})
    assert s["inference"] == "placebo" and s["placebo_reps"] == 400 and s["wcb_draws"] == 9999
    text = " ".join(s["notes"])
    for phrase in ("2,500 bootstrap draws", "399 bootstrap draws", "stamp 1.2.2", "atlas_county_panel.parquet"):
        assert phrase in text


# ---- forecasts: record -> settings -> the same specification -----------------------------------------------------------
@needs_data
def test_forecast_settings_give_back_the_specification():
    from stif import data, forecast as fc, pipeline, records, restore
    names = data.county_names("NH")
    basket = sorted(names)[:4]
    spec = fc.Spec(target="gonorrhea", covariates=("chlamydia",), interactions=("own_x_cov",), spatial=("own",),
                   weights="knn", k=7, cross_state=False, mode="exclude")
    run = pipeline.run_forecast("NH", spec, ("Ridge", "LASSO"), "basket", tuple(basket))
    icfg = pipeline.default_index_config("NH", base_year=2015, weighted=True, pop_source="census2020")
    year_t = int(run["bt"]["last_forecast"]) - 2
    ctx = pipeline.ml_context(run, year_t, basket[1], basket)
    rec = {**records.ml_record(ctx, ["summary", "charts"], icfg), "math_appendix": True}
    s = restore.settings(rec)
    assert s["kind"] == "forecast" and restore.forecast_spec(s) == spec
    assert s["models"] == ["Ridge", "LASSO"] and s["pool"] == "basket" and sorted(s["basket"]) == basket
    assert s["county"] == basket[1] and s["year"] == year_t and s["sections"] == ["summary", "charts"]
    assert s["index"]["assignment"] == dict(icfg.assignment) and s["index"]["base_year"] == 2015
    assert s["index"]["weighted"] is True and s["index"]["pop_source"] == "census2020"
    assert s["index"]["pop_year"] == icfg.pop_year_used
    band = restore.forecast_settings({**rec, "model_specifications": {
        **rec["model_specifications"], "spatial_weights": "Inverse distance within a band, band 150 km"}})
    assert band["weights"] == "distance" and band["band_km"] == 150.0


# ---- the archived records ----------------------------------------------------------------------------------------------
def _archived(h):
    from stif import restore
    try:
        return restore.find_record(h)
    except restore.RestoreError:
        pytest.skip(f"{h} is not archived in reports/")


@needs_data
def test_the_cited_configuration_reads_back():
    """STI_Index_v3.1 cites 3a9da21e9bdf: CA paper regions, base 2010, imputation, CR2, ML 2024 STIs, Index OLS and
    pooled OLS 2008-2024."""
    from stif import restore
    rec, _ = _archived("3a9da21e9bdf")
    s = restore.settings(rec)
    assert (s["state"], s["mode"], s["base_year"], s["inference"], s["sti_forecast"]) == ("CA", "impute", 2010, "CR2",
                                                                                           "ml")
    assert (s["weighted"], s["pop_source"], s["pop_year"]) == (False, "atlas_13plus", 2010)
    assert len(s["assignment"]) == 58 and s["names"]["R2"] == "Bay Area"
    assert s["ols"]["years"] == (2008, 2024) and s["pooled_years"] == (2008, 2024)
    assert "index_ols" in s["sections"] and s["appendix"] is False


@needs_data
def test_a_record_from_before_the_hash_stamp_reads_back_with_a_note():
    from stif import restore
    rec, _ = _archived("6b3303d839c8")
    s = restore.settings(rec)
    assert s["sti_forecast"] == "ols" and s["eval_years"] == (2010, 2024)      # pre-D-45: the paper v2 pooled OLS
    assert any("stamp 1.2.2" in n for n in s["notes"])


def test_the_sidebar_holds_the_field_at_the_bottom():
    text = (ROOT / "shiny-hiv-app.py").read_text()
    side = text[text.index("sidebar = ui.sidebar("):text.index("width=290")]
    assert side.rindex('"restore_hash"') > side.rindex('"data_info"')          # last block of the sidebar
    assert ".stif-restore { margin-top: auto" in text


@needs_data
def test_a_pre_d59_record_of_the_same_settings_is_recognised(nh_custom):
    """A record written before D-59/D-60 (mtime data stamps, stamp 1.4.0, no two-way line) and a new run of the same
    settings on the same files: the hash differs, and the check says every setting matches (verdict "settings")."""
    from stif import data, records, reports, restore
    new = records.index_record(nh_custom["res"], nh_custom["pc"])

    def rehashed(r):
        return {**r, "config_hash": reports.record_hash(r)}

    old = rehashed({**new, "hash_version": "1.4.0", "data_versions": data.data_mtimes(),
                    "model_specifications": {k: v for k, v in new["model_specifications"].items()
                                             if k != "regression_twfe"}})
    chk = restore.check(old, new)
    assert chk["verdict"] == "settings" and chk["hash"] == new["config_hash"]
    assert restore.check(new, new)["verdict"] == "same"
    moved = rehashed({**old, "index_base_year": 2013})
    chk = restore.check(moved, new)
    assert chk["verdict"] == "differs" and chk["diff"] == ["index_base_year"]
    stale = rehashed({**old, "data_versions": {**old["data_versions"],
                                               "atlas_county_panel.parquet": "2001-01-01T00:00:00"}})
    assert restore.check(stale, new)["verdict"] == "differs"                  # data changed: not "same settings"
