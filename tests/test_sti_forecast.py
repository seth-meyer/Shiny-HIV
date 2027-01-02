"""2024 STI values forecast region by region (D-45), the bands they carry into the STI Index, the a-la-carte index
report (D-46) and the county-scatter year filter.

Sign and formula checks first (CLAUDE.md: treat a reused formula as wrong until a cheap test passes): the chosen model
must be the back-test winner under forecast.choose_model's own rule, every 2024 value must sit inside its interval,
the regional band must bracket the regional index, and the OLS path must be exactly what it was before.

# R: testthat::test_that(...) blocks over the same fixtures.
"""
from __future__ import annotations

import dataclasses
import io
import json

import numpy as np
import pandas as pd
import pytest

from conftest import needs_data

pytestmark = needs_data


@pytest.fixture(scope="module")
def nh_ml():
    """New Hampshire, the default four clusters, published values, CR2, 2024 STI values forecast by region."""
    from stif import pipeline
    cfg = pipeline.default_index_config("NH", mode="exclude", inference="CR2")
    assert cfg.sti_forecast == "ml"                         # the new default (D-45)
    return pipeline.run_index(cfg)


def test_hiv_is_not_a_covariate_of_the_sti_forecasts():
    """A 2024 STI value built from HIV would carry HIV into the HIV-on-STI regressions (D-45)."""
    from stif import sti_forecast as sf
    from stif.config import HIV_MEASURES, STIS
    for j in STIS:
        sp = sf.spec_for(j)
        assert sp.target == j and not set(sp.covariates) & set(HIV_MEASURES)
        assert set(sp.covariates) == set(STIS) - {j}
        assert sp.mode == "exclude" and not sp.interactions and not sp.spatial


def test_every_region_and_sti_has_a_winner_chosen_by_the_forecast_rule(nh_ml):
    from stif import forecast as fc
    from stif import sti_forecast as sf
    from stif.config import MODELS, STIS, TIE_TOLERANCE
    cfg, info = nh_ml["cfg"], nh_ml["res"]["sti_forecast"]
    w = info["winners"]
    assert info["method"] == "ml"
    assert set(zip(w["region"], w["disease"])) == {(r, j) for r in cfg.regions for j in STIS}
    for _, q in w.iterrows():
        if q["fallback"]:
            assert q["model"] == sf.OLS_LABEL
            continue
        assert q["model"] in MODELS
        scores = pd.Series({m: q[f"rmse {m}"] for m in MODELS})
        assert scores[q["model"]] <= scores.min() * (1 + TIE_TOLERANCE) + 1e-12      # within the tie band of the best
        # the same choice as forecast.choose_model on the same back-test (independent recomputation)
        fips = tuple(cfg.regions[q["region"]])
        sp = sf.spec_for(q["disease"])
        pool = fc.pool_counties(cfg.state, "basket", fips, sp)
        bt = fc.combine_forecasts([fc.rolling_forecast(tuple(pool), sp, m) for m in MODELS])
        err = fc.backtest_errors(bt["preds"][bt["preds"]["year"] <= 2023], fc.actuals(pool, q["disease"], "exclude"))
        pick, _, _ = fc.choose_model(err, err, bt["fits"][bt["fits"]["year"] == 2024], MODELS)
        assert pick == q["model"]


def test_2024_values_are_the_winners_forecasts_inside_their_intervals(nh_ml):
    from stif import forecast as fc
    from stif import sti_forecast as sf
    from stif import sti_index as si
    cfg = nh_ml["cfg"]
    ml = sf.ml_forecasts(cfg.state, sf.region_key(cfg))
    f = ml["forecasts"]
    assert f["is_estimate"].all() and (f["year"] == 2024).all()
    ok = f["rate"].notna()
    assert (f.loc[ok, "rate"] >= 0).all()
    assert (f.loc[ok, "rate_lwr"] <= f.loc[ok, "rate"] + 1e-9).all()
    assert (f.loc[ok, "rate"] <= f.loc[ok, "rate_upr"] + 1e-9).all()
    # the same county-years as the OLS forecast: assigned counties with a 2023 row, a value where 2023 is published
    base = si.state_rates(cfg.state, "exclude", False)
    assigned = {x for x, _ in cfg.assignment}
    last = base[(base["year"] == 2023) & base["disease"].isin(("chlamydia", "gonorrhea", "syphilis"))
                & base["fips"].isin(assigned)]
    assert set(zip(f["fips"], f["disease"])) == set(zip(last["fips"], last["disease"]))
    pub = set(zip(last.loc[last["rate"].notna(), "fips"], last.loc[last["rate"].notna(), "disease"]))
    assert set(zip(f.loc[ok, "fips"], f.loc[ok, "disease"])) == pub
    # one cell checked against the forecaster directly
    w = ml["winners"]
    q = w[w["model"] != sf.OLS_LABEL].iloc[0]
    sp = sf.spec_for(q["disease"])
    pool = fc.pool_counties(cfg.state, "basket", tuple(cfg.regions[q["region"]]), sp)
    p = fc.rolling_forecast(tuple(pool), sp, q["model"])["preds"]
    p = p[(p["model"] == q["model"]) & (p["year"] == 2024)].set_index("fips")
    mine = f[(f["disease"] == q["disease"]) & f["rate"].notna() & f["fips"].isin(cfg.regions[q["region"]])]
    np.testing.assert_allclose(mine["rate"].to_numpy(), p.loc[mine["fips"], "pred"].to_numpy(), rtol=0, atol=1e-10)
    np.testing.assert_allclose(mine["rate_upr"].to_numpy(), p.loc[mine["fips"], "hi"].to_numpy(), rtol=0, atol=1e-10)


def test_index_uses_the_forecasts_and_the_ols_path_is_unchanged(nh_ml):
    from stif import sti_index as si
    cfg = nh_ml["cfg"]
    ci = nh_ml["res"]["county_index"]
    est = ci[ci["is_estimate"]]
    from stif import sti_forecast as sf
    f = sf.ml_forecasts(cfg.state, sf.region_key(cfg))["forecasts"].set_index(["fips", "disease"])["rate"]
    np.testing.assert_allclose(est["rate"].to_numpy(), f.reindex(list(zip(est["fips"], est["disease"]))).to_numpy())
    ols = dataclasses.replace(cfg, sti_forecast="ols")
    pd.testing.assert_frame_equal(si.index_rates(ols), si.state_rates(cfg.state, cfg.mode, True))
    off = dataclasses.replace(cfg, forecast_2024=False)
    pd.testing.assert_frame_equal(si.index_rates(off), si.state_rates(cfg.state, cfg.mode, False))


def test_regional_band_brackets_the_regional_index(nh_ml):
    from stif import sti_forecast as sf
    res = nh_ml["res"]
    bd = sf.bands(res)
    assert len(bd) and set(bd["disease"]) <= {"chlamydia", "gonorrhea", "syphilis"}
    ri = res["region_index"].set_index(["region", "disease", "year"])["w_bar"]
    for _, b in bd.iterrows():
        assert ri[(b["region"], b["disease"], 2024)] == pytest.approx(b["w_bar"], rel=1e-12)
        assert b["lo"] <= b["w_bar"] + 1e-12 <= b["hi"] + 2e-12
        assert b["lo_state"] <= b["w_state_bar"] + 1e-12 <= b["hi_state"] + 2e-12


def test_weighted_band_uses_the_weights():
    """In a weighted run the band is the weighted mean of the county bounds, like the index itself."""
    from stif import pipeline, sti_forecast as sf
    res = pipeline.run_index(pipeline.default_index_config("NH", mode="exclude", inference="CR2",
                                                           weighted=True))["res"]
    ci = res["county_index"]
    bd = sf.bands(res).iloc[0]
    g = ci[ci["is_estimate"] & (ci["region"] == bd["region"]) & (ci["disease"] == bd["disease"]) & ci["w"].notna()]
    assert bd["hi"] == pytest.approx(np.average(g["rate_upr"] / g["base"], weights=g["pw"]), rel=1e-12)


def test_single_county_region_falls_back_to_ols():
    from stif import pipeline, sti_forecast as sf, sti_index as si
    cfg = pipeline.default_index_config("NH", mode="exclude", inference="CR2")
    a = dict(cfg.assignment)
    lone = sorted(a)[0]
    a = {f: ("R4" if f == lone else ("R1" if r == "R4" else r)) for f, r in a.items()}
    cfg = dataclasses.replace(cfg, assignment=tuple(sorted(a.items())))
    ml = sf.ml_forecasts(cfg.state, sf.region_key(cfg))
    w = ml["winners"]
    r4 = w[w["region"] == "R4"]
    assert (r4["model"] == sf.OLS_LABEL).all() and r4["fallback"].str.contains("fewer than two").all()
    ols = si.forecast_sti_2024(si.state_rates(cfg.state, "exclude", False))
    mine = ml["forecasts"][ml["forecasts"]["fips"] == lone].set_index("disease")["rate"]
    theirs = ols[ols["fips"] == lone].set_index("disease")["rate"]
    pd.testing.assert_series_equal(mine.sort_index(), theirs.sort_index())


def test_record_names_the_method_and_the_winners_and_round_trips(nh_ml):
    from stif import pipeline, records
    rec = records.index_record(nh_ml["res"], nh_ml["pc"])
    ms = rec["model_specifications"]
    assert ms["sti_2024_forecast_method"] == "ml"
    w = nh_ml["res"]["sti_forecast"]["winners"]
    chosen = ms["sti_2024_forecast_models"]["chosen"]
    assert all(chosen[r][j] == m for r, j, m in zip(w["region"], w["disease"], w["model"]))
    back = pipeline.index_config_from_record(json.loads(json.dumps(rec, default=str)))
    assert back.sti_forecast == "ml" and back.forecast_2024
    old = {**rec, "model_specifications": {k: v for k, v in ms.items() if not k.startswith("sti_2024_forecast_")}}
    assert pipeline.index_config_from_record(old).sti_forecast == "ols"         # pre-D-45 records used the OLS


def test_python_script_reads_the_forecasts_from_the_bundle(nh_ml):
    from stif import codegen, records
    rec = records.index_record(nh_ml["res"], nh_ml["pc"])
    extras = codegen.index_extras(nh_ml)
    assert "sti_forecasts_2024.csv" in extras
    f = pd.read_csv(io.StringIO(extras["sti_forecasts_2024.csv"]), dtype={"fips": str})
    assert {"rate", "rate_lwr", "rate_upr", "region", "model"} <= set(f.columns)
    assert codegen.index_config(nh_ml, rec)["sti_forecast"] == "ml"


# ---------------------------------------------------------------------------------------------------------------------
# A-la-carte index report (D-46)
# ---------------------------------------------------------------------------------------------------------------------
def test_a_la_carte_sections_build_only_what_is_asked_and_keep_the_hash(nh_ml):
    from stif import pipeline, reports
    full, rf = pipeline.index_pdf(nh_ml, archive=False, appendix=False)
    assert rf["report_sections"] == list(reports.INDEX_DEFAULT_SECTIONS)     # every section but the opt-in ones
    cap = {"pdf": False}
    rec = {**rf, "report_sections": ["forecast"]}
    reports.index_report(nh_ml["res"], nh_ml["pc"], nh_ml["bt"], rec, appendix=False, capture=cap,
                         sections=["forecast"])
    heads = [e["text"] for e in cap["log"] if e["kind"] == "h1"]
    assert heads[0] == "2024 STI forecasts by region"
    assert "Regressions" not in heads and "Summary" not in heads and "Trends in the regional index" not in heads
    one, r1 = pipeline.index_pdf(nh_ml, archive=False, appendix=False, sections=["forecast"])
    none, r0 = pipeline.index_pdf(nh_ml, archive=False, appendix=False, sections=[])
    assert rf["config_hash"] == r1["config_hash"] == r0["config_hash"]         # sections are presentation (D-46)
    assert len(none) < len(one) < len(full) and none[:5] == b"%PDF-"
    assert reports.index_sections(["map", "summary", "nonsense"]) == ["summary", "map"]


def test_scatter_year_filter_hides_points_but_keeps_the_slope(nh_ml):
    from stif import figures, sti_index as si
    res = nh_ml["res"]
    hiv = "hiv_prevalence"
    regs = si.scatter_regions(res, hiv)
    reg = max(regs, key=lambda r: len(res["cfg"].regions[r]))               # a region with between-county spread
    allf = figures.scatter_fig(res, hiv)
    sub = figures.scatter_fig(res, hiv, (2020, 2024))

    def points(fig):
        return sum(len(t.x) for t in fig.data if t.mode == "markers")

    assert 0 < points(sub) < points(allf)
    d = si.scatter_points(res, hiv, "chlamydia", reg)
    kept = d[d["year"].between(2020, 2024)]
    assert set(kept["year"]) <= set(range(2020, 2025))
    slope_lines = [t for t in sub.data if t.mode == "lines"]
    s = si.main_slope(res, hiv, "chlamydia", reg)
    line = slope_lines[regs.index(reg)]                                     # chlamydia row: one line per region
    slope_drawn = (line.y[1] - line.y[0]) / (line.x[1] - line.x[0])
    assert slope_drawn == pytest.approx(s, rel=1e-9)                           # still the full-sample slope


def test_trends_build_without_2024_forecasts():
    """With the 2024 STI forecasts off there are no bands: the empty table must still hold numbers, or np.isfinite
    stops the trends figure of the PDF and Report Assets with a TypeError (2027-01-02)."""
    from stif import pipeline, sti_forecast as sf
    run = pipeline.run_index(pipeline.default_index_config("NH", mode="exclude", inference="CR2",
                                                           forecast_2024=False))
    bd = sf.bands(run["res"])
    assert bd.empty and not (np.isfinite(bd["lo"]) & np.isfinite(bd["hi"])).any()
    pdf, _ = pipeline.index_pdf(run, archive=False, appendix=False, sections=["trends"])
    assert pdf[:5] == b"%PDF-"
    zbytes, _ = pipeline.index_assets(run, archive=False, appendix=False, sections=["trends"])
    assert zbytes[:2] == b"PK"
