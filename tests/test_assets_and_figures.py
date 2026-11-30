"""Report Assets, the optional mathematical appendix, and the figure rules (D-32 to D-35, D-42).

# R: testthat::expect_true(all(file.exists(file.path("figures", basename(figs)))))
"""
from __future__ import annotations

import io
import re
import zipfile

import numpy as np
import pytest

from conftest import needs_data

pytestmark = needs_data


@pytest.fixture(scope="module")
def vt():
    """Vermont in exclude mode: the HIV-diagnoses index is undefined in every region (zero 2019 base), so designs go
    missing. Under the default (imputation, D-44) the suppressed base-year cells make those bases positive; that case
    is tested in tests/test_imputation.py."""
    from stif import pipeline
    return pipeline.run_index(pipeline.default_index_config("VT", inference="CR2", mode="exclude"))


# ---- figure rules ----------------------------------------------------------------------------------------------------
def test_gap_bridges_never_drop():
    from stif.sti_index import gap_bridges
    years = np.arange(2010, 2017)
    y, bx, by, gaps = gap_bridges(years, [1.0, np.nan, 0.0, 2.0, 3.0, np.nan, 0.5])
    assert np.isnan(y[[1, 2, 5]]).all() and (y[~np.isnan(y)] > 0).all()
    assert bx == [2010, 2013, None, 2014, 2016, None] and by == [1.0, 2.0, None, 3.0, 0.5, None]
    assert gaps == [2011, 2012, 2015]


def test_gap_bridges_on_a_linear_axis_keep_published_zeros():
    """D-42: on a linear axis a published 0 is a reported year (drawn), only missing years are bridged."""
    from stif.sti_index import gap_bridges
    y, bx, by, gaps = gap_bridges(np.arange(2010, 2015), [3.0, np.nan, 0.0, np.nan, 2.0], positive=False)
    assert y[2] == 0 and np.isnan(y[[1, 3]]).all()
    assert bx == [2010, 2012, None, 2012, 2014, None] and by == [3.0, 0.0, None, 0.0, 2.0, None]
    assert gaps == [2011, 2013]


def _dashed(fig, dash):
    """Traces drawn with a line style (legend-only keys, whose x is [None], are left out)."""
    return [t for t in fig.data
            if t.line and t.line.dash == dash and t.x is not None and len(t.x) and t.x[0] is not None]


def test_forecast_grid_joins_published_years_and_bridges_suppressed_ones():
    """D-42: the actual line is solid through published years, dashed dot to dot across a suppressed run, never at
    the bound; the naive forecast is dash-dot so it cannot pass for a bridge."""
    import pandas as pd
    from stif import figures
    from stif.config import NAIVE
    yrs = np.arange(2012, 2020)
    rate = [5.0, 6.0, np.nan, np.nan, 4.0, 0.0, np.nan, 3.0]       # 2014-15 suppressed, 2017 a published 0
    actual = pd.DataFrame({"fips": "01001", "year": yrs, "rate": rate, "is_bound": np.isnan(rate),
                           "rate_used": np.where(np.isnan(rate), 1.5, rate)})
    preds = pd.concat([pd.DataFrame({"fips": "01001", "model": m, "year": yrs[3:], "pred": 4.0, "lo": 2.0,
                                     "hi": 6.0}) for m in ("Ridge", NAIVE)])
    fig = figures.forecast_grid(preds, actual, ["01001"], {}, "Ridge", 2018)
    solid = next(t for t in fig.data if t.name == "Actual (published)")
    assert solid.line.dash is None and not solid.connectgaps
    v = np.array([np.nan if y is None else y for y in solid.y], dtype=float)
    assert np.array_equal(np.isnan(v), np.isnan(rate)) and v[5] == 0       # published 0 drawn, gaps empty
    (bridge,) = _dashed(fig, "dash")
    assert list(bridge.x) == [2013, 2016, None, 2017, 2019, None]
    assert list(bridge.y) == [6.0, 4.0, None, 0.0, 3.0, None]              # dot to dot, not via the 1.5 bound
    assert bridge.line.color == solid.line.color
    assert next(t for t in fig.data if t.name == NAIVE).line.dash == "dashdot"
    assert any(t.name == "Not published (bridged)" for t in fig.data)
    crosses = next(t for t in fig.data if t.name == "Suppressed (bound used)")
    assert list(crosses.x) == [2014, 2015, 2018]                           # bounds stay off the line


def test_trend_bridges_are_dashed_and_forecasts_dotted():
    """D-42: reported years solid with dots; gaps bridged dashed in the region's colour; the 2024 STI forecast is a
    hollow circle reached by a dotted segment from the last reported year."""
    import types

    import pandas as pd
    from stif import figures
    from stif.config import REGION_COLORS
    yrs = np.arange(2008, 2025)
    w = np.linspace(0.5, 1.5, len(yrs))
    w[[3, 4]] = np.nan                                                    # 2011-12: no index
    w[7] = 0.0                                                            # 2015: index 0 (log axis cannot show)
    ri = pd.DataFrame({"region": "R1", "disease": "chlamydia", "year": yrs, "w_bar": w, "n_obs": 5,
                       "n_counties": 9, "is_estimate": yrs == 2024})
    cfg = types.SimpleNamespace(regions={"R1": []}, region_label=lambda r: r)
    fig = figures.trends_fig(ri, cfg)
    solid = next(t for t in fig.data if t.name == "R1")
    v = np.array([np.nan if y is None else y for y in solid.y], dtype=float)
    assert np.isnan(v[[3, 4, 7, 16]]).all() and np.isfinite(np.delete(v, [3, 4, 7, 16])).all()
    (bridge,) = _dashed(fig, "dash")
    assert list(bridge.x) == [2010, 2013, None, 2014, 2016, None] and bridge.line.color == REGION_COLORS["R1"]
    (to_forecast,) = _dashed(fig, "dot")
    assert list(to_forecast.x) == [2023, 2024]
    assert any(t.marker and t.marker.symbol == "circle-open" and list(t.x) == [2024] for t in fig.data)
    assert {"Missing years (bridged)", "2024 STI forecast"} <= {t.name for t in fig.data}


def test_trend_traces_hold_no_zero_or_negative_values(vt):
    from stif import figures
    fig = figures.trends_fig(vt["res"]["region_index"], vt["res"]["cfg"])
    for tr in fig.data:
        v = np.array([np.nan if x is None else x for x in tr.y], dtype=float)
        assert not (v[np.isfinite(v)] <= 0).any(), tr.name
    notes = [a.text for a in fig.layout.annotations if str(a.text).startswith("No index")]
    assert notes, "panels with nothing to draw name the regions"


def test_coefficients_show_every_region_and_grey_circles(vt):
    from stif import figures
    from stif import sti_index as si
    res = vt["res"]
    miss = res["missing"]
    assert (miss["hiv"] == "hiv_diagnoses").sum() == 3 * len(res["cfg"].regions)        # every diagnoses design
    assert miss["reason"].str.contains("base-year mean is 0").all()
    fig = figures.coef_fig(res)
    labels = [res["cfg"].region_label(r) for r in res["cfg"].regions]
    assert list(fig.layout.yaxis.categoryarray) == labels
    grey = [t for t in fig.data if t.marker and t.marker.symbol == "circle-open"]
    assert len(grey) == len(miss) and all(t.x[0] == 0 for t in grey)
    t2 = si.table2(res)
    assert (t2["HIV measure"] == "HIV diagnoses").sum() == len(res["cfg"].regions)        # rows kept, R1 to R4
    assert "No estimate for HIV diagnoses" in si.missing_note(res)


def test_index_performance_reads_by_region_with_region_coloured_bars(vt):
    """D-40: rows R1 to R4, each diagnoses then prevalence on chlamydia, gonorrhea, syphilis; bars in region colours."""
    from stif import figures
    from stif import sti_index as si
    from stif.config import REGION_COLORS
    cfg = vt["res"]["cfg"]
    p = si.performance_rows(vt["pc"], cfg)
    want = [(r, h, s) for r in cfg.regions for h in ("hiv_diagnoses", "hiv_prevalence")
            for s in ("chlamydia", "gonorrhea", "syphilis")]
    assert list(zip(p["region"], p["hiv"], p["sti"])) == want
    fig = figures.predictive_fig(vt["pc"], cfg)
    assert list(fig.layout.yaxis.categoryarray)[0].startswith(cfg.region_label(list(cfg.regions)[0]))
    bars = [t for t in fig.data if t.mode == "lines"]
    assert bars, "unweighted and weighted dots are joined"
    for t in bars:
        assert any(t.line.color == figures._rgba(REGION_COLORS[r], 0.55) for r in cfg.regions)


@pytest.mark.parametrize("weighted", [False, True])
def test_scatter_points_reproduce_the_regression_slope(vt, weighted):
    """D-41: the scatter shows what the regression sees (main sample, year FE partialled out with the run's weights),
    so sum(w x y) / sum(w x^2) over the plotted points is the reported slope."""
    import dataclasses
    from stif import sti_index as si
    res = si.compute(dataclasses.replace(vt["res"]["cfg"], weighted=weighted))
    checked = 0
    for hiv in si.HIV_MEASURES:
        for sti in si.STIS:
            for r in res["cfg"].regions:
                d, s = si.scatter_points(res, hiv, sti, r), si.main_slope(res, hiv, sti, r)
                if d.empty or not np.isfinite(s):
                    continue
                assert np.isclose((d.w * d.x * d.y).sum() / (d.w * d.x ** 2).sum(), s, rtol=0, atol=1e-10)
                assert np.allclose(d.groupby("year").apply(lambda g: (g.w * g.x).sum(), include_groups=False), 0,
                                   atol=1e-10)
                assert weighted or (d.w == 1).all()
                checked += 1
    assert checked == res["results"].query("sample == @res['main_sample']")["slope"].notna().sum() > 0


def test_scatter_figure_and_regressions_toggle(vt):
    from htmltools import TagList
    from stif import figures
    from stif import sti_index as si
    from stif.tabs import index_tab
    res = vt["res"]
    regs = si.scatter_regions(res, "hiv_prevalence")
    fig = figures.scatter_fig(res, "hiv_prevalence")
    titles = [a.text for a in fig.layout.annotations if a.text in {res["cfg"].region_label(r) for r in regs}]
    assert titles == [res["cfg"].region_label(r) for r in regs]          # columns read R1 to R4
    n_slopes = sum(np.isfinite(si.main_slope(res, "hiv_prevalence", s, r)) for s in si.STIS for r in regs)
    assert sum(1 for t in fig.data if t.mode == "lines") == n_slopes > 0  # one line per panel with a slope
    assert si.scatter_regions(res, "hiv_diagnoses") == []                # VT: diagnoses undefined everywhere
    html = str(TagList(index_tab.panel_ui("x")).tagify())
    assert all(k in html for k in ('name="x-reg_view"', 'value="slopes"', 'value="scatter"', 'name="x-scatter_hiv"'))


def test_maps_cap_zoom_and_year_sliders_play():
    from stif import plotly_output
    js = plotly_output.PLOTLY_BINDING_JS
    assert all(k in js for k in ("setMaxZoom", "Math.log2(3)", "setMinZoom", "setMaxBounds", "stif_map"))
    from stif import figures
    fig = figures.county_map("RI", ["44001", "44003"], None)
    w, e, s, n = fig.layout.meta["stif_map"]["fit"]                    # the state's box drives the limits (D-39)
    assert -72.0 < w < e < -71.0 and 41.0 < s < n < 42.1
    from stif.tabs import data_tab, forecast_tab, index_tab, population_tab
    for mod in (data_tab, forecast_tab, index_tab, population_tab):
        from htmltools import TagList
        html = str(TagList(mod.panel_ui("x")).tagify())
        assert 'class="slider-animate-button' in html and 'data-interval="5000"' in html, mod.__name__


# ---- appendix toggle -------------------------------------------------------------------------------------------------
def test_appendix_is_optional_and_outside_the_hash(vt):
    from stif import pipeline
    with_app, r1 = pipeline.index_pdf(vt, author="t", archive=False, appendix=True)
    without, r2 = pipeline.index_pdf(vt, author="t", archive=False, appendix=False)
    assert r1["config_hash"] == r2["config_hash"]
    assert r1["math_appendix"] is True and r2["math_appendix"] is False
    assert len(without) < len(with_app)


def test_reports_have_no_author_unless_one_is_given(vt):
    """The author defaults to blank (no name under the title, none in the PDF metadata or the assets' report.qmd)."""
    import inspect
    from stif import pipeline, reports
    for f in (pipeline.index_pdf, pipeline.index_assets, pipeline.index_ols_pdf, pipeline.index_ols_assets,
              pipeline.ml_pdf, pipeline.ml_assets, reports.index_report, reports.index_ols_report, reports.ml_report):
        assert inspect.signature(f).parameters["author"].default == "", f.__name__
    pdf, _ = pipeline.index_pdf(vt, archive=False, appendix=False)
    named, _ = pipeline.index_pdf(vt, author="A. Writer", archive=False, appendix=False)
    assert b"A. Writer" in named and b"A. Writer" not in pdf
    zbytes, name = pipeline.index_assets(vt, appendix=False, archive=False)
    qmd = zipfile.ZipFile(io.BytesIO(zbytes)).read(f"{name.removesuffix('.zip')}/report.qmd").decode()
    assert not re.search(r"^author:", qmd, re.M)
    zbytes, name = pipeline.index_assets(vt, author="A. Writer", appendix=False, archive=False)
    qmd = zipfile.ZipFile(io.BytesIO(zbytes)).read(f"{name.removesuffix('.zip')}/report.qmd").decode()
    assert re.search(r'^author: "?A\. Writer"?$', qmd, re.M)

def test_report_maps_are_the_base_year_hiv_then_the_stis(vt, monkeypatch):
    """D-57: the map section draws two figures, both in the base year: HIV prevalence and diagnoses, then gonorrhea,
    chlamydia and syphilis. They are the report's last figures (the appendix holds tables only), so no later figure
    is renumbered.

    # R: expect_identical(purrr::map(calls, ~ .x$disease), list(c("hiv_prevalence", "hiv_diagnoses"), ...))
    """
    from stif import pdf_figures as pf, pipeline, reports
    by = vt["res"]["cfg"].base_year
    calls, real = [], pf.index_map
    monkeypatch.setattr(pf, "index_map", lambda res, panels: calls.append(panels) or real(res, panels))
    _, rec = pipeline.index_pdf(vt, author="t", archive=False, appendix=False)
    del calls[:]
    cap = {"pdf": False}
    reports.index_report(vt["res"], vt["pc"], vt["bt"], rec, appendix=False, capture=cap)
    assert [[(j, y) for j, y, _ in panels] for panels in calls] == [
        [("hiv_prevalence", by), ("hiv_diagnoses", by)],
        [("gonorrhea", by), ("chlamydia", by), ("syphilis", by)]]
    assert all(t.endswith(f", {by} (base year)") for panels in calls for _, _, t in panels)
    figs = [e for e in cap["log"] if e["kind"] == "figure"]
    hiv, sti = figs[-2:]
    assert sti["n"] == hiv["n"] + 1 == len(figs)
    assert hiv["caption"].startswith(f"HIV index by county in the base year ({by}): prevalence and diagnoses.")
    assert sti["caption"].startswith(f"STI index by county in the base year ({by}): gonorrhea, chlamydia and P&S")
    assert hiv["png"][:8] == sti["png"][:8] == b"\x89PNG\r\n\x1a\n"


# ---- Report Assets ---------------------------------------------------------------------------------------------------
def test_report_assets_carry_every_figure_and_table(vt):
    from stif import pipeline
    zbytes, name = pipeline.index_assets(vt, author="t", appendix=False, archive=False)
    _, rec = pipeline.index_pdf(vt, author="t", archive=False, appendix=False)
    assert rec["config_hash"] in name
    z = zipfile.ZipFile(io.BytesIO(zbytes))
    top = name.removesuffix(".zip")
    names = {n.removeprefix(top + "/") for n in z.namelist()}
    qmd = z.read(f"{top}/report.qmd").decode()
    assert re.search(r"^  typst:", qmd, re.M) and "library(tinytable)" in qmd and "tables/_stif_tables.R" in names
    figs = sorted(n for n in names if n.startswith("figures/"))
    assert figs and all(f in qmd for f in figs)
    csvs = sorted(n for n in names if n.startswith("tables/") and n.endswith(".csv"))
    assert csvs and all(f'stif_read("{c}"' in qmd for c in csvs)               # one tinytable chunk per table
    for c in csvs:
        assert c[:-4] + ".md" in names                                         # Markdown fallback beside it
    assert not any(n.endswith(".tex") for n in names)
    assert "Mathematical appendix" not in qmd
    assert re.search(r"^title: ", qmd, re.M) and rec["config_hash"] in qmd
    assert "Figure 1:" not in qmd                         # Quarto numbers figures itself
    assert z.read(f"{top}/{figs[0]}")[:8] == b"\x89PNG\r\n\x1a\n"


def test_table_csvs_hold_numbers_not_formatted_text(vt):
    """Table 2's slope and interval are separate numeric columns (15 significant digits, D-51), not
    '1.81 [-0.31, 3.58]'."""
    import pandas as pd
    from stif import sti_index as si
    t = si.table2_num(vt["res"])
    d = pd.read_csv(io.StringIO(t.data.to_csv(index=False)))
    num = [c for c in d.columns if c not in ("HIV measure", "Region (counties)")]
    assert all(pd.api.types.is_numeric_dtype(d[c]) for c in num)
    m = vt["res"]["results"]
    m = m[(m["sample"] == vt["res"]["main_sample"]) & (m["hiv"] == "hiv_prevalence")].iloc[0]
    from stif.config import LABEL
    row = d[(d["HIV measure"] == "HIV prevalence") & d["Region (counties)"].str.startswith(m.region)].iloc[0]
    # 15 significant digits (D-51; was the full double, D-37): what R reads exactly on every platform
    assert row[f"{LABEL[m.sti]} slope"] == float(f"{m.slope:.15g}")
    assert abs(row[f"{LABEL[m.sti]} slope"] - m.slope) <= 1e-15 * abs(m.slope)


def test_r_prints_every_table_exactly_as_the_pdf(vt, tmp_path):
    """The R display rules (tables/_stif_tables.R) give the PDF's cells, character for character."""
    import shutil
    import subprocess
    import pandas as pd
    from stif import records, reports, tables
    if shutil.which("Rscript") is None:
        pytest.skip("Rscript not installed")
    cap = {"pdf": False}
    rec = records.index_record(vt["res"], vt["pc"])
    reports.index_report(vt["res"], vt["pc"], vt["bt"], rec, appendix=False, capture=cap)
    (tmp_path / "tables").mkdir()
    (tmp_path / "tables" / "_stif_tables.R").write_text(tables.R_HELPERS, encoding="utf-8")
    script, expect = ['source("tables/_stif_tables.R")'], {}
    for k, el in enumerate([e for e in cap["log"] if e["kind"] == "table"]):
        csv = f"tables/t{k:02d}.csv"
        el["num"].data.to_csv(tmp_path / csv, index=False)
        pdf_cells = el["df"].reset_index(drop=True).map(reports._fmt_cell)
        assert el["num"].display().values.tolist() == pdf_cells.values.tolist(), el["caption"]
        expect[k] = pdf_cells
        script += [el["num"].r_code(csv), f'write.csv(out, "tables/r{k:02d}.csv", row.names = FALSE)']
    (tmp_path / "run.R").write_text("\n".join(script), encoding="utf-8")
    r = subprocess.run(["Rscript", "run.R"], cwd=tmp_path, capture_output=True, text=True, timeout=300)
    assert r.returncode == 0, r.stderr[-2000:]
    for k, want in expect.items():
        got = pd.read_csv(tmp_path / "tables" / f"r{k:02d}.csv", dtype=str, keep_default_na=False)
        assert got.values.tolist() == want.values.tolist(), k


def test_forecast_comparison_table_is_numbers_too():
    from stif import pipeline
    from stif import forecast as fc
    run = pipeline.run_forecast("DE", fc.Spec(), ("Ridge", "LASSO"), "state")
    ctx = pipeline.ml_context(run, 2022, run["pool"][0], run["pool"])
    long = ctx["table"].attrs["long"]
    assert long.display().equals(ctx["table"])
    assert {"value", "lo", "hi", "fmt", "text"} <= set(long.data.columns)
    coef = ctx["table"][ctx["table"]["Section"] == "Coefficients (standardized)"]
    fixed = coef[coef["Naive (last value)"] == "1 (fixed)"]["Statistic"].tolist()
    assert fixed == ["HIV t-1"]                       # the naive forecast weights only the own last value


def test_table_numbers_parse_exactly_on_every_platform(vt):
    """D-51: every number a table writes to CSV has at most 15 significant digits, so R reads the same double on every
    platform (R_strtod accumulates the digits in long double, which is double on Apple Silicon; 17 digits exceed 2^53
    and were read one ulp off there: R printed 123.0 where the PDF printed 122.9). The tie itself prints by the
    15-digit value: Vermont R4's 2019 HIV prevalence base, the mean of four rates published to one decimal, is 122.95."""
    import io
    import re
    from stif import records, reports
    cap = {"pdf": False}
    rec = records.index_record(vt["res"], vt["pc"])
    reports.index_report(vt["res"], vt["pc"], vt["bt"], rec, appendix=False, capture=cap)
    num = re.compile(r"^-?(\d+)(?:\.(\d+))?(?:e[-+]?\d+)?$", re.I)
    for el in (e for e in cap["log"] if e["kind"] == "table"):
        buf = io.StringIO()
        el["num"].data.to_csv(buf, index=False)
        for cell in buf.getvalue().replace("\n", ",").split(","):
            m = num.match(cell.strip())
            if m:
                digits = (m.group(1) + (m.group(2) or "")).lstrip("0")
                assert len(digits) <= 15, (el["caption"], cell)
    t1 = next(e for e in cap["log"] if e["kind"] == "table" and "base rates" in e["caption"].lower())
    row = t1["num"].display().set_index("Region").loc["R4 (4)"]
    assert row["HIV prevalence"] == "123.0"
