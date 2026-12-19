"""Suggested regions (stif/region_suggest.py; D-86; Methods M12): the algorithm, the states it cannot serve, the record
and its hash, restoring, the warnings, the reproduction scripts, and the Regions tab in a browser.

# R: testthat::expect_equal(suggest_regions()$suggested, app$suggested)
"""
from __future__ import annotations

import re
import shutil
import time
from dataclasses import replace

import numpy as np
import pandas as pd
import pytest

from conftest import needs_data
from stif import region_suggest as rs
from test_app_state import _idle, page_factory                             # noqa: F401  (fixture)
from test_codegen import data_dir, run_python, run_r, write_scripts        # noqa: F401  (fixture)

CHL = rs.RegionSource("chlamydia", (2008, 2023))
HIV = rs.RegionSource("hiv_prevalence", (2008, 2024))


# ---- the algorithm -----------------------------------------------------------------------------------------------------
def _sse(v):
    return ((v - v.mean()) ** 2).sum()


def test_ward_cost_is_the_increase_in_the_within_group_sum_of_squares():
    rng = np.random.default_rng(0)
    for na, nb in ((1, 1), (3, 7), (12, 2)):
        a, b = rng.normal(0, 1, na), rng.normal(1, 2, nb)
        assert rs.ward_cost(na, a.sum(), nb, b.sum()) == pytest.approx(_sse(np.r_[a, b]) - _sse(a) - _sse(b))


def test_merge_on_a_line_finds_the_steps_and_respects_the_minimum_size():
    L = np.array([0, .1, 0, .1, 5, 5.1, 5, 9, 9.1, 9.0])
    nbr = [{j for j in (i - 1, i + 1) if 0 <= j < len(L)} for i in range(len(L))]
    assert [len(x) for x in _groups(rs.partition(L, nbr, 3, 3))] == [4, 3, 3]
    assert min(len(x) for x in _groups(rs.partition(L, nbr, 4, 5))) >= 5
    far = [set(x) for x in nbr]                                            # equal levels, not neighbours: never joined alone
    lab = rs.partition(np.array([0., 9, 0, 9, 0, 9]), far[:5] + [{4}], 6, 1)
    assert len(set(lab)) == 6


def _groups(lab):
    return [np.flatnonzero(lab == c) for c in np.unique(lab)]


def test_level_removes_the_state_year_mean_and_keeps_missing_rates_missing():
    Y = pd.DataFrame([[10., 20, 40], [20, 40, np.nan], [np.nan, np.nan, 5]], index=list("abc"), columns=[2020, 2021, 2022])
    L = rs.levels(Y)
    z = np.log1p(Y)
    assert L["a"] == pytest.approx((z - z.mean()).loc["a"].mean()) and np.isnan(L["c"])     # c: one year of three
    assert L["b"] > L["a"]
    trend = pd.DataFrame(np.outer([1, 1], [1, 10, 100]), index=list("ab"), columns=[1, 2, 3]).astype(float)
    trend.loc["b", 3] = np.nan                                             # a missing high year does not make b look low
    assert rs.levels(trend)["b"] == pytest.approx(0)


def test_selecting_on_the_outcome_shrinks_the_slope_by_the_formula_in_m12():
    """beta_within = beta (1 - s) / (1 - s R2) when regions are cut on y; beta when they are cut on x. Both signs."""
    rng = np.random.default_rng(1)
    for beta in (0.5, -0.8):
        x = rng.standard_normal(400_000)
        y = beta * x + rng.standard_normal(len(x))
        R2 = beta ** 2 / (beta ** 2 + 1)
        for v, drawn_on_y in ((y, True), (x, False)):
            g = np.digitize(v, np.quantile(v, [.3, .5, .8]))
            xd, yd = (a - (np.bincount(g, a) / np.bincount(g))[g] for a in (x, y))
            s = 1 - (yd ** 2).mean() / y.var()
            want = beta * (1 - s) / (1 - s * R2) if drawn_on_y else beta
            got = (xd * yd).sum() / (xd * xd).sum()
            assert got == pytest.approx(want, abs=0.01)
            assert not drawn_on_y or abs(got) < 0.5 * abs(beta)


# ---- every state ---------------------------------------------------------------------------------------------------------
@needs_data
@pytest.mark.parametrize("metric", ["chlamydia", "hiv_prevalence"])
def test_every_suggestion_is_contiguous_large_enough_and_numbered_by_level(metric):
    from stif import data
    made = 0
    for st in data.states_with_data():
        yrs = [y for y in rs.published_years(st, metric) if y >= 2008]
        if not yrs:
            continue
        try:
            r = rs.suggest(st, rs.RegionSource(metric, (yrs[0], yrs[-1])))
        except rs.SuggestError as exc:
            assert len(str(exc)) > 40
            continue
        made += 1
        a = r["assignment"]
        fips = sorted(a)
        nbr, _ = rs.county_graph(fips)
        sizes = pd.Series(a).value_counts()
        assert 2 <= len(sizes) <= 4 and sizes.min() >= r["src"].m, (st, sizes.to_dict())
        assert r["src"].m == (3 if r["src"].lowered else 5) and r["src"].smallest == (sizes.min() if r["src"].lowered else None)
        for reg in sizes.index:
            keep = {i for i, f in enumerate(fips) if a[f] == reg}
            assert max(rs.components(nbr, keep)) == 0, (st, reg)
        means = r["levels"].groupby(pd.Series(a)).mean()
        assert list(means.index) == sorted(means.index) and means.is_monotonic_decreasing, st
    assert made >= 44


@needs_data
@pytest.mark.parametrize("st", ["DC", "DE", "HI", "RI", "CT"])
def test_states_too_small_for_two_regions_say_so(st):
    with pytest.raises(rs.SuggestError, match="too few for two regions"):
        rs.suggest(st, replace(CHL, years=(2022, 2023)))


@needs_data
def test_connecticut_uses_its_planning_regions_and_works_with_a_smaller_minimum():
    assert all(f.startswith("091") for f in rs.suggest_counties("CT")) and len(rs.suggest_counties("CT")) == 9
    assert min(rs.published_years("CT", "chlamydia")) >= 2022
    r = rs.suggest("CT", rs.RegionSource("gonorrhea", (2023, 2023), 4, 3))
    assert sorted(r["table"]["Counties"]) == [3, 6]


@needs_data
def test_islands_are_linked_and_the_link_is_named():
    f = rs.suggest_counties("HI")
    nbr, bridges = rs.county_graph(f)
    assert bridges and max(rs.components(nbr)) == 0
    r = rs.suggest("AK", CHL)
    assert any("no shared border" in n or "left unassigned" in n for n in r["notes"])


@needs_data
def test_a_suppressed_hiv_count_is_never_zero_and_sti_regions_hold_no_filled_values():
    f = rs.suggest_counties("WI")
    R, pub = (rs.window_rates("WI", "hiv_diagnoses", (2008, 2024), f, rule) for rule in ("mid", "exclude"))
    filled = R.notna() & pub.isna()
    assert filled.to_numpy().sum() > 100 and (R.to_numpy()[filled.to_numpy()] > 0).all()
    s, p = (rs.window_rates("WI", "chlamydia", (2008, 2023), f, rule) for rule in ("mid", "exclude"))
    pd.testing.assert_frame_equal(s, p)
    assert any("suppressed" in n for n in rs.suggest("WI", HIV)["notes"])
    assert not any("suppressed" in n for n in rs.suggest("WI", CHL)["notes"])


@needs_data
def test_neighbours_across_water_are_ordinary_neighbours():
    """Talbot (24041) and Anne Arundel (24003) meet only in Chesapeake Bay; WATER and M12 tell the user."""
    from stif import methods
    f = sorted(rs.suggest_counties("MD"))
    nbr, bridges = rs.county_graph(f)
    assert f.index("24041") in nbr[f.index("24003")] and not bridges
    assert "Chesapeake Bay" in str(methods.sections()["region_suggest"]["blocks"])


# ---- the fallback to a minimum of 3 (Seth, 2026-12-19) --------------------------------------------------------------------
PROVISO = ("No split with at least 5 counties per region was found for Maryland, so the minimum was lowered to 3. Intervals for a "
           "region this small rest on very few counties and can change a lot if one is added or removed.")


def _cfg(state, src):
    from stif.sti_index import IndexConfig
    return IndexConfig(state, (), region_source=src)


@needs_data
def test_the_default_minimum_falls_back_to_three_when_five_leaves_one_region():
    r = rs.suggest("MD", CHL)
    s = r["src"]
    assert (s.m, s.lowered, s.asked_m, s.smallest) == (3, True, 5, 4) and r["table"]["Counties"].min() == 4
    assert rs.lowered_note(_cfg("MD", s)) == PROVISO and rs.exploratory_note(_cfg("MD", s)).endswith(PROVISO)
    by_hand = rs.suggest("MD", replace(CHL, m=3))                          # the same regions, but the user's own choice
    assert by_hand["assignment"] == r["assignment"] and by_hand["src"] == replace(CHL, m=3)
    assert rs.lowered_note(_cfg("MD", by_hand["src"])) == ""
    again = rs.suggest("MD", s)                                            # from a record: the same rule, the same source
    assert again["src"] == s and again["assignment"] == r["assignment"]
    wi = rs.suggest("WI", CHL)["src"]
    assert wi == CHL and "min_counties_lowered_from" not in wi.record()


@needs_data
def test_a_minimum_the_user_chose_is_respected():
    for m in (4, 6):
        try:
            assert rs.suggest("MA", replace(CHL, m=m))["src"] == replace(CHL, m=m)
        except rs.SuggestError as exc:
            assert f"at least {m} leaves a single region" in str(exc) and "Lower the minimum size" in str(exc)
    with pytest.raises(rs.SuggestError, match="at least 6 leaves a single region"):
        rs.suggest("MA", replace(CHL, m=6))


@needs_data
def test_new_hampshire_chlamydia_gets_no_suggestion_and_is_told_what_to_do():
    with pytest.raises(rs.SuggestError) as e:
        rs.suggest("NH", CHL)
    for part in ("at least 5 counties per region", "lower minimum of 3", "does not go below 3", "Paint the regions by hand",
                 "one region"):
        assert part in str(e.value)


@needs_data
def test_the_proviso_is_true_when_merging_at_three_ends_with_larger_regions():
    """Nevada gonorrhea: 5 and 12 counties, so "no split with at least 5 was found" would be false."""
    r = rs.suggest("NV", replace(CHL, metric="gonorrhea"))
    note = rs.lowered_note(_cfg("NV", r["src"]))
    assert r["src"].lowered and r["table"]["Counties"].min() == 5
    assert "No split" not in note and "lowered to 3" in note and "still has at least 5 counties" in note


# ---- the record, its hash and restoring ----------------------------------------------------------------------------------
@needs_data
def test_a_run_without_a_suggestion_keeps_its_record_and_the_source_changes_only_one_block():
    from stif import pipeline, records
    base = pipeline.default_index_config("NH", mode="exclude")
    assert base.region_source is None and "region_source" not in base.as_record()
    run = pipeline.run_index(base)
    rec = records.index_record(run["res"], run["pc"])
    assert "region_selection" not in rec
    res = {**run["res"], "cfg": replace(base, region_source=CHL)}
    rec2 = records.index_record(res, run["pc"])
    assert set(rec2) - set(rec) == {"region_selection"} and rec2["config_hash"] != rec["config_hash"]
    same = {k: v for k, v in rec2.items() if k != "region_selection"}
    from stif.reports import record_hash
    assert record_hash(same) == rec["config_hash"]                         # nothing else in the record moved
    b = rec2["region_selection"]
    assert (b["metric"], b["window"], b["max_regions"], b["min_counties"], b["modified"]) == \
        ("chlamydia", [2008, 2023], 4, 5, False) and "Ward" in b["method"] and b["source"] == "Suggested from STI rates"


def test_the_source_survives_a_json_round_trip():
    import json
    for s in (CHL, HIV, replace(HIV, modified=True, k=3, m=7, years=(2012, 2019))):
        assert rs.RegionSource.from_record(json.loads(json.dumps(s.record()))) == s
    assert rs.RegionSource.from_record(None) is None


def test_mark_says_whether_the_regions_are_still_the_suggested_ones():
    sug = {"1": "R1", "2": "R2"}
    assert rs.mark(None, None, sug) is None
    assert not rs.mark(CHL, sug, {"2": "R2", "1": "R1"}).modified
    assert rs.mark(CHL, sug, {"1": "R1"}).modified and rs.mark(CHL, None, sug).modified


@pytest.fixture(scope="module")
def md_low():
    from stif import pipeline, pooled_ols as po
    cfg = pipeline.suggested_index_config("MD", CHL, mode="exclude", wcb_draws=999, pop_year=2019, forecast_2024=False)
    return pipeline.run_index(cfg), po.PooledConfig((2008, 2023))


@needs_data
def test_the_lowered_minimum_is_recorded_and_restored(md_low):
    from stif import records, restore
    run, _ = md_low
    rec = records.index_record(run["res"], run["pc"])
    b = rec["region_selection"]
    assert (b["min_counties"], b["min_counties_lowered_from"], b["smallest_suggested_region"]) == (3, 5, 4)
    s = restore.index_settings(rec)
    assert s["region_source"] == run["cfg"].region_source and restore.index_config(s) == run["cfg"]
    assert PROVISO in rs.exploratory_note(restore.index_config(s))
    assert restore.check(rec, restore.index_check_record(run, s))["verdict"] == "same"


@needs_data
def test_the_proviso_is_in_the_pdf_the_assets_and_the_table_exports(md_low, monkeypatch):
    import io
    import zipfile
    from stif import pipeline, pooled_ols as po
    run, pooled = md_low
    log = _story(run, pooled, run["cfg"].region_source, monkeypatch)
    assert any(k == "p" and PROVISO in t for k, t in log)
    assert all(PROVISO in t for k, t in log if k in ("figure", "table") and "Pooled OLS by region" in t)
    monkeypatch.undo()
    z, _ = pipeline.index_assets(run, sections=["summary", "definitions"], appendix=False)
    with zipfile.ZipFile(io.BytesIO(z)) as f:
        qmd = " ".join(next(f.read(n).decode() for n in f.namelist() if n.endswith(".qmd")).split())
        text = " ".join(f.read(n).decode() for n in f.namelist() if n.endswith(".md"))
    assert "so the minimum was lowered to 3" in qmd and "lowered automatically from 5" in text + qmd
    pres = pipeline.run_pooled_ols(run, pooled)
    for k in po.tables_in(pres):
        assert PROVISO in " ".join(po.table_notes(pres, *k))


@pytest.fixture(scope="module")
def wi_hiv():
    from stif import pipeline, pooled_ols as po
    cfg = pipeline.suggested_index_config("WI", HIV, mode="exclude", wcb_draws=999, pop_year=2019,
                                          forecast_2024=False)
    run = pipeline.run_index(cfg)
    return run, po.PooledConfig((2008, 2023))


@needs_data
def test_restoring_brings_the_source_back_with_the_same_hash(wi_hiv):
    from stif import pipeline, records, restore
    run, _ = wi_hiv
    rec = records.index_record(run["res"], run["pc"])
    s = restore.index_settings(rec)
    assert s["region_source"] == HIV
    assert restore.index_config(s) == run["cfg"]
    back = pipeline.index_config_from_record(rec)
    assert (back.region_source, back.assignment) == (HIV, run["cfg"].assignment)
    assert restore.check(rec, restore.index_check_record(run, s))["verdict"] == "same"


# ---- the warnings ----------------------------------------------------------------------------------------------------------
def test_the_wording_is_the_one_seth_set():
    from stif.sti_index import IndexConfig
    cfg = IndexConfig("WI", (), region_source=HIV)
    assert rs.exploratory_note(cfg) == (
        "Exploratory. These regions were suggested by an algorithm from HIV prevalence, 2008-2024. They describe where rates "
        "are similar and are not evidence that the regions differ. For inference, use regions defined by your research "
        "question, such as service planning areas, and chosen before viewing results.")
    assert rs.hiv_note(cfg) == (
        "These regions were drawn using HIV rates, the outcome in the regressions. Slopes from the year-effects model are "
        "likely biased toward zero and their intervals and p-values are unreliable. Prefer the two-way fixed effects results.")
    sti = replace(cfg, region_source=CHL)
    assert "from chlamydia, 2008-2023." in rs.exploratory_note(sti) and rs.hiv_note(sti) == rs.hiv_short(sti) == ""
    mod = replace(cfg, region_source=replace(HIV, modified=True))
    assert rs.hiv_note(mod) == rs.hiv_note(cfg) and "changed by hand" in rs.exploratory_note(mod)
    assert rs.exploratory_note(replace(cfg, region_source=None)) == ""


def _story(run, pooled, cfg_source, monkeypatch):
    """Every item the report adds through the Builder, as (kind, text with captions and notes)."""
    from stif import pipeline, reports
    log = []
    for kind in ("h1", "h2", "p", "bullets", "figure", "table"):
        f = getattr(reports.Builder, kind)

        def spy(self, *a, _f=f, _k=kind, **kw):
            log.append((_k, " ".join(str(x) for x in (*a, *(kw.get("notes") or ())) if not isinstance(x, (bytes, pd.DataFrame)))))
            return _f(self, *a, **kw)
        monkeypatch.setattr(reports.Builder, kind, spy)
    src_run = {**run, "cfg": replace(run["cfg"], region_source=cfg_source)}
    src_run["res"] = {**run["res"], "cfg": src_run["cfg"]}
    pipeline.index_pdf(src_run, archive=False, appendix=False, pooled=pooled, sections=[
        "summary", "definitions", "regressions", "scatter", "pooled_ols", "cross_section", "appendix_tables"])
    return log


@needs_data
def test_the_report_warns_beside_every_year_effects_result_and_shows_the_two_way_table_first(wi_hiv, monkeypatch):
    run, pooled = wi_hiv
    log = _story(run, pooled, HIV, monkeypatch)
    warned = [t for k, t in log if k in ("figure", "table") and rs.HIV_WARNING in t]
    expected = ("HIV index on STI index, by region. 95%", "HIV index on STI index, by region: slope", "Degrees of freedom",
                "County-years behind each slope, HIV prevalence", "County-years behind each slope, HIV diagnoses",
                "Robustness: slope", "Pooled OLS by region")
    for what in expected:
        hits = [t for k, t in log if k in ("figure", "table") and what in t]
        assert hits and all(rs.HIV_WARNING in t for t in hits), what
    assert not any("county and year fixed effects, by region" in t for t in warned)          # the two-way table is not one
    heads = [t for k, t in log if k == "h2"]
    assert heads.index("Two-way fixed effects: county and year") < heads.index("Year fixed effects only")
    assert any(k == "p" and "Exploratory." in t for k, t in log)


@needs_data
def test_sti_based_and_hand_drawn_reports_carry_no_hiv_warning(wi_hiv, monkeypatch):
    run, pooled = wi_hiv
    log = _story(run, pooled, CHL, monkeypatch)
    assert any("Exploratory." in t for _, t in log) and not any(rs.HIV_WARNING in t for _, t in log)
    heads = [t for k, t in log if k == "h2"]
    assert heads.index("Results") < heads.index("Two-way fixed effects: county and year")
    monkeypatch.undo()
    log = _story(run, pooled, None, monkeypatch)
    assert not any("Exploratory." in t or rs.HIV_WARNING in t for _, t in log)
    assert any("split by hand into" in t for _, t in log)


@needs_data
def test_figures_and_pooled_exports_carry_the_warning_themselves(wi_hiv, monkeypatch):
    from stif import figures, pdf_figures, pipeline, pooled_ols as po
    run, pooled = wi_hiv
    pres = pipeline.run_pooled_ols(run, pooled)
    for fig in (figures.coef_fig(run["res"]), figures.scatter_fig(run["res"], "hiv_prevalence"),
                figures.pooled_scatter_fig(pres, "hiv_prevalence")):
        assert fig.layout.title.text == rs.HIV_SHORT
    for k in po.tables_in(pres):
        assert rs.HIV_WARNING in " ".join(po.table_notes(pres, *k)) and rs.HIV_POOLED in " ".join(po.table_notes(pres, *k))
    svg = pdf_figures.pooled_scatter(pres, "hiv_prevalence", fmt="svg", caption=True)
    drawn = []
    monkeypatch.setattr(pdf_figures, "_hiv_regions_line", lambda fig, cfg: drawn.append(rs.hiv_short(cfg)))
    pdf_figures.coefficients(run["res"]), pdf_figures.scatter(run["res"], "hiv_prevalence")
    assert len(svg) > 1000 and drawn == [rs.HIV_SHORT] * 2


# ---- reproduction scripts (project rule 8) -------------------------------------------------------------------------------
@needs_data
def test_both_scripts_draw_the_app_suggestion_again(wi_hiv, md_low, data_dir, tmp_path):           # noqa: F811
    """Wisconsin and Maryland (minimum lowered to 3): the whole scripts. Alaska (islands; its index cannot run, every HIV value is suppressed): the
    suggestion step alone."""
    from stif import codegen, pipeline, records
    run = wi_hiv[0]
    wi = codegen.index_config(run, records.index_record(run["res"], run["pc"]), pooled=wi_hiv[1])
    assert {"geo/adjacency.parquet", "geo/county_info.parquet"} <= set(wi["data_md5"])
    ak_cfg = pipeline.suggested_index_config("AK", rs.RegionSource("gonorrhea", (2008, 2023)))
    ak = {**wi, "state": "AK", "state_name": "Alaska", "assignment": {r: list(v) for r, v in ak_cfg.regions.items()},
          "region_suggestion": codegen.region_suggestion(ak_cfg)}
    assert rs.suggest("AK", ak_cfg.region_source)["bridges"]
    md = codegen.index_config(md_low[0], records.index_record(md_low[0]["res"], md_low[0]["pc"]))
    assert (md["region_suggestion"]["min_counties_first"], md["region_suggestion"]["min_counties"]) == (5, 3)
    for cfg, conf, of in ((run["cfg"], wi, run), (ak_cfg, ak, run), (md_low[0]["cfg"], md, md_low[0])):
        scripts = write_scripts(conf, tmp_path / cfg.state, codegen.index_extras(of))
        if cfg.state == "AK":
            py, r = scripts["python"], scripts["r"]
            py.write_text(py.read_text().replace("    main()\n", "    OUT_DIR.mkdir(parents=True)\n    write_region_suggestion()\n"))
            r.write_text(re.sub(r"\nmain\(\)\s*$", "\ndir.create(OUT_DIR, recursive = TRUE); write_region_suggestion()\n",
                                r.read_text()))
        app = rs.suggest(cfg.state, cfg.region_source)
        for lang, go in (("python", run_python), ("r", run_r)):
            if lang == "r" and shutil.which("Rscript") is None:
                continue
            out = tmp_path / f"{cfg.state}_{lang}"
            go(scripts[lang], data_dir, out)
            t = pd.read_csv(out / "region_suggestion.csv", dtype={"fips": str}, keep_default_na=False,
                            na_values={"level": [""]})
            assert {f: r for f, r in zip(t["fips"], t["suggested"]) if r} == app["assignment"], (cfg.state, lang)
            np.testing.assert_allclose(t["level"], app["levels"][t["fips"]], atol=1e-12)
            text = (out / "WARNINGS.txt").read_text(encoding="utf-8")
            assert (PROVISO in text) == (cfg.state == "MD")
            assert rs.exploratory_note(cfg) in text and (rs.HIV_WARNING in text) == rs.drawn_on_hiv(cfg)


@needs_data
def test_a_script_without_a_suggestion_says_nothing_about_one():
    from stif import codegen, pipeline, records
    run = pipeline.run_index(pipeline.default_index_config("NH", mode="exclude"))
    conf = codegen.index_config(run, records.index_record(run["res"], run["pc"]))
    assert conf["region_suggestion"] is None and "geo/adjacency.parquet" not in conf["data_md5"]


def _wait(check, seconds=60):
    """Poll instead of sleeping a fixed time: the page is slower when other work is running."""
    end = time.time() + seconds
    while not check() and time.time() < end:
        time.sleep(0.5)
    assert check()


# ---- the Regions tab --------------------------------------------------------------------------------------------------------
@needs_data
def test_nothing_changes_before_the_button_and_the_warnings_follow_the_regions(page_factory):            # noqa: F811
    pg = page_factory()
    pg.locator("#state").select_option("WI")
    time.sleep(4)
    pg.get_by_role("tab", name="STI Index").click()
    time.sleep(4)
    info, sug = pg.locator("#ix-region_info"), pg.locator("#ix-suggest_info")
    before = info.inner_text()
    assert pg.locator("input[name='ix-sug_source']:checked").input_value() == "sti"
    assert pg.locator("#ix-sug_metric_sti").input_value() == "chlamydia"
    assert "not in use yet" in sug.inner_text() and "Exploratory." in sug.inner_text() and "Exploratory." not in before

    pg.locator("input[name='ix-sug_source'][value='hiv']").check()                      # only the preview moves
    time.sleep(4)
    assert "drawn using HIV rates" in sug.inner_text() and info.inner_text() == before
    sizes = [int(x) for x in re.findall(r"R\d\t(\d+)\t", sug.inner_text())]

    pg.locator("#ix-sug_use").click()
    _wait(lambda: "drawn using HIV rates" in info.inner_text() and "these regions are in use" in sug.inner_text())
    after = info.inner_text()
    assert "Starting assignment" in before and "Starting assignment" not in after
    assert [int(x) for x in re.findall(r"R\d\t(\d+)\t", after)][:len(sizes)] == sizes
    assert "drawn using HIV rates" in after and "modified by hand" not in after

    pg.get_by_role("button", name="Compute index").click()
    _idle(pg, "#ix-run")
    tabs = pg.locator("#ix-ix_tabs")
    tabs.get_by_role("tab", name="Regressions", exact=True).click()
    time.sleep(4)
    for out in ("hiv_warn_figure", "hiv_warn_table", "table2_df", "robust"):
        assert "drawn using HIV rates" in pg.locator(f"#ix-{out}").inner_text(), out
    assert "Two-way fixed effects" in pg.locator("#ix-twfe_first").inner_text()
    assert pg.locator("#ix-table_twfe").inner_text().strip() == ""

    tabs.get_by_role("tab", name="Regions", exact=True).click()
    time.sleep(2)
    pg.evaluate("() => Shiny.setInputValue('ix-map_click', {location: '55079'}, {priority: 'event'})")   # repaint Milwaukee
    pg.locator("input[name='ix-paint'][value='none']").check()
    time.sleep(1)
    pg.evaluate("() => Shiny.setInputValue('ix-map_click', {location: '55079'}, {priority: 'event'})")
    _wait(lambda: "modified by hand" in info.inner_text() and "not in use yet" in sug.inner_text())
    assert "drawn using HIV rates" in info.inner_text()
    pg.get_by_role("button", name="4 clusters").click()                                  # a different starting set
    _wait(lambda: "Exploratory." not in info.inner_text())
    assert "drawn using HIV rates" not in info.inner_text() and "Starting assignment" in info.inner_text()


@needs_data
def test_the_proviso_and_the_precision_line_in_the_app(page_factory):                                   # noqa: F811
    pg = page_factory()
    pg.locator("#state").select_option("MD")
    time.sleep(4)
    pg.get_by_role("tab", name="STI Index").click()
    info, sug = pg.locator("#ix-region_info"), pg.locator("#ix-suggest_info")
    _wait(lambda: sug.count() and PROVISO in sug.inner_text())
    assert rs.STI_PRECISION in sug.inner_text() and rs.WATER in sug.inner_text() and PROVISO not in info.inner_text()
    pg.locator("#ix-sug_use").click()
    _wait(lambda: PROVISO in info.inner_text() and "these regions are in use" in sug.inner_text())
    pg.locator("#ix-sug_m").fill("6")                                  # the user's own minimum: no fallback, current message
    pg.locator("#ix-sug_m").press("Tab")
    _wait(lambda: PROVISO not in sug.inner_text())
    assert PROVISO in info.inner_text()                                # the regions in use keep theirs
    pg.get_by_role("button", name="Clear", exact=True).click()
    _wait(lambda: PROVISO not in info.inner_text())
    pg.locator("#state").select_option("NH")
    pg.locator("#ix-sug_m").fill("5")
    pg.locator("#ix-sug_m").press("Tab")
    _wait(lambda: "does not go below 3" in pg.locator("#ix-suggest_note").inner_text())


@needs_data
def test_a_small_state_gets_a_message_and_no_button(page_factory):                                       # noqa: F811
    pg = page_factory()
    pg.locator("#state").select_option("DE")
    time.sleep(4)
    pg.get_by_role("tab", name="STI Index").click()
    time.sleep(4)
    assert "too few for two regions" in pg.locator("#ix-suggest_note").inner_text()
    assert pg.locator("#ix-sug_use").count() == 0
