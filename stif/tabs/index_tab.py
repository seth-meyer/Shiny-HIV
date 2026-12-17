"""STI Index tab: four hand-drawn regions for any state, base year, population weighting, regressions, index
performance and the full PDF workup.

Regions are painted on the map: pick R1-R4 (or "Unassign") and click counties. A state opens with a starting
assignment (California: the preset regions; elsewhere four geographic clusters of county centroids) that
can be edited county by county or replaced. Assignments are kept per state for the session.

# R: a Shiny module; the computation is sti_index.compute() run in an ExtendedTask.
"""
from __future__ import annotations

import asyncio

import numpy as np
import pandas as pd
from htmltools import TagList
from shiny import module, reactive, render, req, ui

from .. import codegen, data, figures, pipeline, reports, watchdog
from .. import index_ols as io
from .. import pooled_ols as po
from .. import sti_forecast as sf
from .. import sti_index as si
from ..config import (DEFAULT_BASE_YEAR, DEFAULT_INFERENCE, DEFAULT_STI_FORECAST, LABEL, PRESET_BASE,
                      PRESET_REGION_CHANGES, POP_SOURCES, REGION_COLORS, REGION_RAMPS, REGIONS, STATE_NAMES, STI_FORECAST_METHODS, UNASSIGNED_COLOR)
from ..plotly_output import CHART_CONFIG, MAP_CONFIG, output_plotly, render_plotly
from ..ui_helpers import alert, caption, html_table, md_caption, metric, YEAR_PLAY

PAINT = {**{r: r for r in REGIONS}, "none": "Unassign"}
INFERENCE = {"WCB": "Wild cluster bootstrap (WCB)", "CR2": "CR2, Satterthwaite df",
             "placebo": "Choose by placebo test (slower)"}
MAP_MEASURES = {"hiv_prevalence": "HIV prevalence", "hiv_diagnoses": "HIV diagnoses", "chlamydia": "Chlamydia",
                "gonorrhea": "Gonorrhea", "syphilis": "Syphilis (P&S)"}
# Shown under the Inference buttons while the bootstrap (or the placebo test, which runs it) is selected (D-55).
WCB_NOTE = ("The wild cluster bootstrap and the placebo test apply only when suppressed HIV county-years are "
            "excluded or entered at a bound (left sidebar). Under multiple imputation the run uses CR2 with Rubin's "
            "rules.")
OLS_STI_CHOICES = {"gonorrhea": "G: gonorrhea", "chlamydia": "C: chlamydia", "syphilis": "S: P&S syphilis"}

# Copy-to-clipboard for the Index OLS table export (D-50). The text sits in an off-screen textarea rendered with the
# table, so the copy runs inside the click itself (Safari refuses clipboard writes that arrive later over the socket).
COPY_JS = """
function stifCopy(id, btn) {
  var t = document.getElementById(id); if (!t) return;
  var done = function () { var o = btn.innerText; btn.innerText = 'Copied'; setTimeout(function () { btn.innerText = o; }, 1500); };
  var fallback = function () { t.select(); document.execCommand('copy'); done(); };
  if (navigator.clipboard && window.isSecureContext) { navigator.clipboard.writeText(t.value).then(done, fallback); }
  else { fallback(); }
}
"""


def pooled_ols_block():
    """Pooled OLS by region under the county scatter (D-53): computed on demand for the slider's years."""
    return ui.div(
        ui.hr(),
        ui.h6("Pooled OLS by region"),
        md_caption("Each region's county HIV index on **one** STI index, its **county-years pooled** over the years "
                   "the slider keeps: the region's intercept (its fixed effect), no year effects, CR2 standard errors "
                   "clustered by county. One regression per region, HIV measure and STI; the summary lays the slopes "
                   "out in the Index OLS column order (G, C, S). Move the slider, then press **Run Pooled OLS**."),
        ui.div(ui.input_action_button("pooled_run", "Run Pooled OLS", class_="btn-primary btn-sm"),
               ui.input_checkbox("pooled_fig_show", "Show the pooled OLS scatter plots", value=False),
               class_="d-flex align-items-center gap-3 flex-wrap mb-2"),
        ui.output_ui("pooled_status"),
        ui.panel_conditional("input.pooled_fig_show",
                             output_plotly("pooled_fig"), ui.output_ui("pooled_fig_note"),
                             ui.div(ui.download_button("pooled_fig_png", "Figure (.png)", class_="btn-sm"),
                                    ui.download_button("pooled_fig_svg", "Figure (.svg)", class_="btn-sm"),
                                    ui.download_button("pooled_fig_pdf", "Figure (.pdf)", class_="btn-sm"),
                                    class_="d-flex gap-2 flex-wrap mb-3")),
        ui.output_ui("pooled_tables"),
        ui.h6("Export a table", class_="mt-3"),
        ui.layout_columns(ui.input_select("pooled_table", None, {}), ui.output_ui("pooled_export"),
                          col_widths=(5, 7)))


def index_ols_panel():
    """The Index OLS sub-tab (D-50): regional time-series regressions, computed on demand after an index run."""
    return ui.nav_panel(
        "Index OLS", ui.tags.script(COPY_JS), ui.output_ui("status_ols"),
        md_caption("Each region's HIV index regressed on regional STI indexes, **one observation per year** (the "
                   "regional index series of this run), by OLS. The primary model uses the region's own gonorrhea, "
                   "chlamydia and syphilis indexes with the region's intercept (its fixed effect), and the HIV "
                   "diagnoses model can also take the region's HIV prevalence index a year earlier; the ad hoc tests "
                   "put every region's index of one STI on the right; the supplemental equations add the HIV index's "
                   "AR(1) term, alone or with one cross interaction. Computed on demand: press **Run Index OLS**."),
        ui.layout_columns(
            ui.div(ui.input_slider("ols_years", "Years", min=2008, max=2024, value=io.DEFAULT_YEARS, step=1, sep=""),
                   ui.div("2024 STI values are the run's forecasts. A model needs more years than coefficients.",
                          class_="stif-help"),
                   ui.input_switch("ols_prev_lag", "Primary, HIV diagnoses: + HIV prevalence index in t−1",
                                   value=False),
                   ui.div("Off: both HIV measures on the region's own STI indexes. On: the diagnoses model in t also "
                          "takes the region's prevalence index in t−1 (a window from 2008 then starts in 2009).",
                          class_="stif-help")),
            ui.div(ui.input_checkbox_group("ols_cross", "Ad hoc: HIV(R) on every region's", OLS_STI_CHOICES),
                   ui.input_switch("ols_cross_int", "Intercept in the ad hoc tests", value=True)),
            ui.div(ui.input_checkbox_group("ols_dyn", "Supplemental equations", io.DYNAMIC_OPTIONS)),
            col_widths=(4, 4, 4)),
        ui.div(ui.input_action_button("ols_run", "Run Index OLS", class_="btn-primary btn-sm me-3"),
               ui.input_radio_buttons("ols_hiv", None, {"hiv_prevalence": "HIV prevalence",
                                                        "hiv_diagnoses": "HIV diagnoses"}, inline=True),
               class_="d-flex align-items-center gap-2 flex-wrap"),
        ui.output_ui("ols_note"),
        ui.navset_pill(
            ui.nav_panel("Primary: own indexes", output_plotly("ols_own_fig"), ui.output_ui("ols_own_table")),
            ui.nav_panel("Ad hoc: cross-region",
                         *[ui.div(ui.output_ui(f"ols_cross_head_{s}"), output_plotly(f"ols_cross_fig_{s}"),
                                  ui.output_ui(f"ols_cross_table_{s}")) for s in io.STI_ORDER]),
            ui.nav_panel("Supplemental: AR(1)", ui.output_ui("ols_dyn_tables")),
            id="ols_view"),
        ui.hr(),
        ui.h6("Export a table"),
        ui.layout_columns(ui.input_select("ols_table", None, {}), ui.output_ui("ols_export"), col_widths=(5, 7)),
        ui.hr(),
        ui.h6("Index OLS report"),
        md_caption("A PDF of its own (configuration summary, region map, the models below, configuration record, "
                   "Methods M9), built from the last **Run Index OLS**. The same section can go into the main STI "
                   "Index report: tick *Index OLS* among its sections on the Report tab; it uses these choices."),
        ui.layout_columns(
            ui.div(ui.input_checkbox("ols_rep_cross", "Include ad hoc tests", value=True),
                   ui.panel_conditional("input.ols_rep_cross",
                                        ui.input_checkbox_group("ols_rep_cross_which", None, OLS_STI_CHOICES))),
            ui.div(ui.input_checkbox("ols_rep_dyn", "Include supplemental equations", value=True),
                   ui.panel_conditional("input.ols_rep_dyn",
                                        ui.input_checkbox_group("ols_rep_dyn_which", None, io.DYNAMIC_OPTIONS))),
            ui.div(ui.input_checkbox("ols_rep_appendix", "Include the mathematical appendix", value=True)),
            col_widths=(4, 5, 3)),
        ui.div(ui.download_button("ols_report", "Build Index OLS PDF", class_="btn-primary"),
               ui.download_button("ols_assets", "Report Assets (.zip)"),
               ui.download_button("ols_code", "Reproduction code (.zip)"),
               class_="d-flex gap-2 flex-wrap"),
        ui.output_ui("ols_report_note"),
        value="index_ols")


@module.ui
def panel_ui():
    controls = ui.sidebar(
        ui.h6("Regions"),
        ui.input_radio_buttons("paint", "Click on the map assigns counties to", PAINT, selected="R1", inline=True),
        ui.layout_columns(*[ui.input_text(f"name_{r}", r, "") for r in REGIONS], col_widths=(6, 6, 6, 6)),
        ui.div(ui.input_action_button("auto_k", "4 clusters", class_="btn-sm btn-outline-secondary me-1 mb-1"),
               ui.input_action_button("auto_q", "Quadrants", class_="btn-sm btn-outline-secondary me-1 mb-1"),
               ui.input_action_button("fill", "Fill unassigned", class_="btn-sm btn-outline-secondary me-1 mb-1"),
               ui.input_action_button("clear", "Clear", class_="btn-sm btn-outline-secondary me-1 mb-1"),
               ui.output_ui("default_btn")),
        ui.hr(),
        ui.input_numeric("base_year", "Index base year", DEFAULT_BASE_YEAR, min=2008, max=2023, step=1),
        ui.input_switch("weighted", "Population-weight the regions", value=False),
        ui.input_select("pop_source", "Population source", POP_SOURCES, selected="atlas_total"),
        ui.input_select("pop_year", "Population base year", {}),
        ui.input_switch("forecast_2024", "Include forecast 2024 STI values", value=True),
        ui.panel_conditional("input.forecast_2024",
                             ui.input_radio_buttons("sti_method", "2024 STI forecast", STI_FORECAST_METHODS,
                                                    selected=DEFAULT_STI_FORECAST),
                             ui.div("Ridge, LASSO and elastic net are fitted on each region's counties first (own lags "
                                    "and the other two STIs, no HIV); the model with the lowest back-test error gives "
                                    "the region's 2024 values and their 95% bands.", class_="stif-help")),
        ui.input_radio_buttons("inference", "Inference", INFERENCE, selected=DEFAULT_INFERENCE),
        ui.panel_conditional("input.inference !== 'CR2'", ui.div(WCB_NOTE, class_="stif-bubble")),
        ui.input_select("draws", "Bootstrap draws", {"999": "999", "1999": "1,999", "4999": "4,999",
                                                     "9999": "9,999 (default)"}, selected="9999"),
        ui.input_numeric("placebo_reps", "Placebo shuffles per design", 200, min=50, max=1000, step=50),
        ui.input_slider("eval_years", "Index-performance forecast years", min=2010, max=2024, value=(2017, 2024),
                        sep=""),
        ui.input_task_button("run", "Compute index", label_busy="Computing...", class_="btn-primary"),
        ui.output_ui("stale"),
        width=340, open="always",
    )
    main = ui.div(
        ui.output_ui("header"),
        ui.output_ui("winners"),
        ui.navset_card_underline(
            ui.nav_panel("Regions", output_plotly("region_map", click_input="map_click"), ui.output_ui("region_info")),
            ui.nav_panel("Trends", ui.output_ui("status1"), output_plotly("trends"), ui.output_ui("trends_note"),
                         ui.output_ui("forecast_table"), ui.output_ui("table1")),
            ui.nav_panel(
                "Regressions", ui.output_ui("status2"),
                ui.div(ui.input_radio_buttons("reg_view", None, {"slopes": "Slopes and intervals",
                                                                 "scatter": "County scatter"}, inline=True),
                       ui.panel_conditional("input.reg_view === 'scatter'",
                                            ui.input_radio_buttons("scatter_hiv", None,
                                                                   {"hiv_prevalence": "HIV prevalence",
                                                                    "hiv_diagnoses": "HIV diagnoses"}, inline=True),
                                            class_="border-start ps-4"),
                       ui.panel_conditional("input.reg_view === 'scatter'",
                                            ui.input_slider("scatter_years", "Years shown", min=2008, max=2024,
                                                            value=(2008, 2024), step=1, sep="", width="22rem"),
                                            class_="border-start ps-4"),
                       class_="d-flex gap-4 flex-wrap mt-2"),
                ui.panel_conditional("input.reg_view === 'slopes'", output_plotly("coefs")),
                ui.panel_conditional("input.reg_view === 'scatter'", output_plotly("scatter"),
                                     ui.output_ui("scatter_note"), pooled_ols_block()),
                ui.output_data_frame("table2"), ui.output_ui("table2_df"), ui.output_ui("method_note"), ui.output_ui("table_twfe"),
                ui.output_ui("robust")),
            index_ols_panel(),
            ui.nav_panel("Levels & map", ui.output_ui("status3"), ui.output_ui("table3"),
                         ui.layout_columns(ui.input_select("map_measure", "Measure", MAP_MEASURES),
                                           ui.input_slider("map_year", "Year", min=2008, max=2024, value=2023, sep="",
                                                           animate=YEAR_PLAY),
                                           ui.input_radio_buttons("map_base", "Index", {"w": "Own region's base",
                                                                                        "w_state": "Statewide base"},
                                                                  inline=True), col_widths=(3, 5, 4)),
                         output_plotly("index_map")),
            ui.nav_panel("Index performance", ui.output_ui("status4"), ui.output_ui("pc_summary"),
                         output_plotly("pc_fig"), ui.output_ui("pc_table")),
            ui.nav_panel("Report",
                         md_caption("The PDF reproduces the STI Index workup for this state and region assignment: "
                                    "summary, definitions, base rates, trends, regressions (CR2 / WCB), county "
                                    "scatter, statewide levels, the 2024 cross-section, index performance (weighted "
                                    "vs unweighted), suppression, limits, map, appendix tables and the complete "
                                    "configuration record; the mathematical appendix is optional. **Report Assets** "
                                    "is the same report as Quarto source (report.qmd, rendered with Typst) with every "
                                    "figure (PNG) and the numbers behind every table (CSV), drawn by tinytable in R, "
                                    "to rebuild it by hand from the results."),
                         ui.h6("Sections (a la carte)", class_="mt-2"),
                         md_caption("Build only what you need: a section left out is neither computed nor drawn, so "
                                    "a one-section report builds in seconds. The configuration summary and the full "
                                    "configuration record are always included; the hash does not depend on the "
                                    "sections."),
                         ui.input_checkbox_group("sections", None, reports.INDEX_SECTION_LABELS,
                                                 selected=list(reports.INDEX_DEFAULT_SECTIONS)),
                         ui.div(ui.input_action_button("sec_all", "All sections",
                                                       class_="btn-sm btn-outline-secondary me-1"),
                                ui.input_action_button("sec_none", "None", class_="btn-sm btn-outline-secondary"),
                                class_="mb-2"),
                         ui.input_checkbox("appendix", "Include the mathematical appendix", value=True),
                         ui.div(ui.download_button("report", "Build PDF report", class_="btn-primary"),
                                ui.download_button("assets", "Report Assets (.zip)"),
                                class_="d-flex gap-2 flex-wrap"),
                         ui.output_ui("report_note"),
                         ui.hr(),
                         ui.h6("Reproduction code"),
                         md_caption("Standalone scripts that rebuild this report's tables, figures and results from "
                                    "the parquet files, outside the app, natively in Python and in R. Each script "
                                    "carries the report's configuration hash. Send them with parquet_data.zip, the "
                                    "data bundle the scripts read; it also holds the PS21-2102 extracts "
                                    "(public data; no script reads them)."),
                         ui.input_checkbox_group("code_langs", None, {"python": "Python", "r": "R"},
                                                 selected=["python", "r"], inline=True),
                         ui.div(ui.download_button("code", "Download reproduction code (.zip)"),
                                ui.download_button("data_zip", "Download parquet_data.zip"),
                                class_="d-flex gap-2 flex-wrap"),
                         ),
            id="ix_tabs"),
    )
    return ui.layout_sidebar(controls, main, fillable=False)


@module.server
def panel_server(input, output, session, ctx):
    assignments = reactive.value({})          # state -> {fips: region}
    region_names = reactive.value({})         # state -> {region: name}
    pending_pop = reactive.value(None)        # (state, population source, year) while a restore waits (D-58)

    @reactive.calc
    def state() -> str:
        return ctx.state()

    @reactive.calc
    def names() -> dict:
        return data.county_names(state())

    @reactive.calc
    def counties() -> list[str]:
        d = data.state_frame(state(), "exclude")
        have = set(d.loc[d["rate"].notna(), "fips"])
        return [f for f in data.map_fips(state(), "hiv_prevalence", 2023) if f in have] or sorted(have)

    @reactive.calc
    def assign() -> dict:
        a = assignments().get(state())
        if a is None:
            a, nm = starting_assignment(state())
            return a
        return a

    @reactive.effect
    def _init_state():
        # Depends on the state only. Reading assignments() reactively here made the effect re-run after its own
        # assignments.set(), by which time _names_changed had stored the empty initial inputs, so the second run
        # pushed blank names back to the browser.
        st = state()
        with reactive.isolate():
            known = st in assignments()
        if not known:
            a, nm = starting_assignment(st)
            d = dict(assignments())
            d[st] = a
            assignments.set(d)
            n = dict(region_names())
            n[st] = nm
            region_names.set(n)
        with reactive.isolate():
            nm = region_names().get(st, {})
        for r in REGIONS:
            ui.update_text(f"name_{r}", value=nm.get(r, ""))

    def set_assign(a: dict):
        d = dict(assignments())
        d[state()] = dict(a)
        assignments.set(d)

    @reactive.effect
    @reactive.event(input.name_R1, input.name_R2, input.name_R3, input.name_R4, ignore_init=True)
    def _names_changed():
        # ignore_init: the first values are the empty placeholders, not the user's names.
        nm = {r: (input[f"name_{r}"]() or "").strip() for r in REGIONS}
        with reactive.isolate():
            d = dict(region_names())
            if d.get(state()) != nm:
                d[state()] = nm
                region_names.set(d)

    @reactive.effect
    @reactive.event(input.map_click)
    def _click():
        loc = (input.map_click() or {}).get("location")
        if not loc or loc not in names():
            return
        a = dict(assign())
        if input.paint() == "none":
            a.pop(loc, None)
        else:
            a[loc] = input.paint()
        set_assign(a)

    @reactive.effect
    @reactive.event(input.auto_k)
    def _k():
        set_assign(auto_regions(state(), counties(), "kmeans"))

    @reactive.effect
    @reactive.event(input.auto_q)
    def _q():
        set_assign(auto_regions(state(), counties(), "quadrants"))

    @reactive.effect
    @reactive.event(input.fill)
    def _fill():
        a = dict(assign())
        target = input.paint() if input.paint() != "none" else "R1"
        for f in counties():
            a.setdefault(f, target)
        set_assign(a)

    @reactive.effect
    @reactive.event(input.clear)
    def _clear():
        set_assign({})

    @render.ui
    def default_btn():
        if state() in data.default_regions():
            pb = PRESET_BASE.get(state())
            tip = "Load the four preset regions" + (f"; index base year {pb['base_year']}; "
                                           f"{POP_SOURCES[pb['pop_source']].split(' (')[0]} for {pb['pop_year']}"
                                           if pb else "")
            return ui.input_action_button("load_default", "Preset regions", title=tip,
                                          class_="btn-sm btn-outline-primary me-1 mb-1")
        return None

    @reactive.effect
    @reactive.event(input.load_default)
    def _default():
        st = state()
        a, nm = starting_assignment(st)
        set_assign(a)
        for r in REGIONS:
            ui.update_text(f"name_{r}", value=nm.get(r, ""))
        pb = PRESET_BASE.get(st)             # and the preset's base years (D-71)
        if pb:
            ui.update_numeric("base_year", value=pb["base_year"])
            with reactive.isolate():
                cur_src = input.pop_source()
            ui.update_select("pop_source", selected=pb["pop_source"])
            yrs = pop_years(st, pb["pop_source"])
            if pb["pop_year"] in yrs:
                ui.update_select("pop_year", choices={str(y): str(y) for y in yrs}, selected=str(pb["pop_year"]))
                # as a restore does (D-58): when the source changes, _pop_years re-runs and must keep this year
                pending_pop.set((st, pb["pop_source"], pb["pop_year"]) if pb["pop_source"] != cur_src else None)

    def pop_years(st: str, src: str) -> list[int]:
        p = data.population()
        return sorted(int(y) for y in p.loc[(p["state"] == st) & (p["source"] == src), "year"].unique())

    @reactive.effect
    def _pop_years():
        src = input.pop_source()
        yrs = pop_years(state(), src)
        with reactive.isolate():
            by = input.base_year()
            pend = pending_pop()
        default = min(yrs, key=lambda y: abs(y - (by or DEFAULT_BASE_YEAR))) if yrs else None
        # A restore (D-58) that switched the state or the source names the year to keep, once that pair has arrived.
        if pend is not None and pend[:2] == (state(), src) and pend[2] in yrs:
            default = pend[2]
            pending_pop.set(None)
        ui.update_select("pop_year", choices={str(y): str(y) for y in yrs}, selected=str(default) if default else None)

    # ---- restore a run from its configuration hash (D-58; the field is at the bottom of the app's sidebar) ----------
    # The sidebar finds the record and puts its settings in ctx.restore_request; this tab fills in its own controls.
    # Regions and names are stored for the record's state before the state input changes, so _init_state finds them
    # and does not lay the starting assignment over them. Controls that the state or source re-derive (the population
    # year) get the restored value through pending_pop, used once.

    @reactive.effect
    @reactive.event(ctx.restore_request, ignore_init=True)
    def _restore():
        rq = ctx.restore_request()
        if not rq:
            return
        s = rq["settings"]
        part = s if s["kind"] == "index" else s["index"]
        st = s["state"]
        with reactive.isolate():
            cur_state, cur_src = state(), input.pop_source()
            d = dict(assignments())
            n = dict(region_names())
        d[st] = dict(part["assignment"])
        assignments.set(d)
        n[st] = {r: part["names"].get(r, "") for r in REGIONS}
        region_names.set(n)
        if st == cur_state:                   # otherwise _init_state pushes them when the state arrives
            for r in REGIONS:
                ui.update_text(f"name_{r}", value=n[st][r])
        if part.get("base_year"):
            ui.update_numeric("base_year", value=part["base_year"])
        if "weighted" in part:
            ui.update_switch("weighted", value=part["weighted"])
            ui.update_select("pop_source", selected=part["pop_source"])
            yrs = pop_years(st, part["pop_source"])
            py = part["pop_year"] if part["pop_year"] in yrs else None
            if py is not None:
                ui.update_select("pop_year", choices={str(y): str(y) for y in yrs}, selected=str(py))
                changes = st != cur_state or part["pop_source"] != cur_src
                pending_pop.set((st, part["pop_source"], py) if changes else None)
        if s["kind"] != "index":
            return
        ui.update_switch("forecast_2024", value=s["forecast_2024"])
        if s["sti_forecast"]:
            ui.update_radio_buttons("sti_method", selected=s["sti_forecast"])
        ui.update_radio_buttons("inference", selected=s["inference"])
        ui.update_select("draws", selected=str(s["wcb_draws"]))
        if s["placebo_reps"]:
            ui.update_numeric("placebo_reps", value=s["placebo_reps"])
        ui.update_slider("eval_years", value=tuple(s["eval_years"]))
        ui.update_checkbox_group("sections", selected=list(s["sections"]))
        if s["appendix"] is not None:
            ui.update_checkbox("ols_rep_appendix" if s["report_type"] == "sti_index_ols" else "appendix",
                               value=bool(s["appendix"]))
        o = s["ols"]
        if o:                                  # the report's boxes follow the tab's (_ols_report_follows_tab)
            ui.update_slider("ols_years", value=tuple(o["years"]))
            ui.update_checkbox_group("ols_cross", selected=list(o["cross"]))
            ui.update_switch("ols_cross_int", value=o["cross_intercept"])
            ui.update_checkbox_group("ols_dyn", selected=list(o["dynamic"]))
            ui.update_switch("ols_prev_lag", value=o["diag_prev_lag"])
            ui.update_checkbox("ols_rep_cross", value=True)
            ui.update_checkbox("ols_rep_dyn", value=True)
        if s["pooled_years"]:                  # pooled OLS runs over the county scatter's slider (D-53, D-54)
            ui.update_slider("scatter_years", value=tuple(s["pooled_years"]))

    # ---- configuration -------------------------------------------------------------------------------------------
    @reactive.calc
    def cfg() -> si.IndexConfig | None:
        a = assign()
        if not a:
            return None
        nm = region_names().get(state(), {})
        py = input.pop_year()
        return si.IndexConfig(
            state=state(), assignment=tuple(sorted(a.items())),
            region_names=tuple((r, nm.get(r, "")) for r in REGIONS),
            base_year=int(input.base_year() or DEFAULT_BASE_YEAR), weighted=bool(input.weighted()),
            pop_source=input.pop_source(), pop_year=int(py) if py else None, mode=ctx.mode(),
            forecast_2024=bool(input.forecast_2024()), sti_forecast=input.sti_method() or DEFAULT_STI_FORECAST,
            inference=input.inference(),
            eval_years=tuple(int(x) for x in input.eval_years()), wcb_draws=int(input.draws()),
            placebo_reps=int(input.placebo_reps() or 200))

    # A run belongs to the state it was launched in. Switching state clears it (D-38): nothing from another state is
    # shown, reported or exported, and a run still computing when the state changes is discarded when it finishes.
    run_epoch = reactive.value(0)

    @reactive.effect
    @reactive.event(state, ignore_init=True)
    def _clear_on_state_change():
        run_epoch.set(run_epoch() + 1)

    @ui.bind_task_button(button_id="run")
    @reactive.extended_task
    async def task(c: si.IndexConfig, epoch: int):
        def work():
            # A watched job (stif/watchdog.py): every stage beats, so a stall of HANG_SECONDS is reported on screen
            # and in the terminal; an unexpected error prints its traceback in the terminal.
            with watchdog.job(f"STI Index run ({c.state})", ctx.session_id):
                try:
                    return {**pipeline.run_index(c), "epoch": epoch}
                except pipeline.RunError as exc:  # a data limitation, explained in plain words
                    return {"cfg": c, "error": str(exc), "epoch": epoch}
                except Exception:                 # surfaced in the status line; the traceback is in the terminal
                    return {"cfg": c, "error": watchdog.log_exception("The STI Index run"), "epoch": epoch}
        return await asyncio.to_thread(work)

    @reactive.effect
    def _keep_last_run():
        # The Population Dashboard can import the last finished run, even after a state switch has cleared it here.
        if task.status() == "success":
            r = task.result()
            if "error" not in r:
                with reactive.isolate():
                    ctx.last_index.set(r)

    def finished() -> dict | None:
        """The last finished run, or None when there is none for the current state."""
        if task.status() != "success":
            return None
        r = task.result()
        return r if r.get("epoch") == run_epoch() and r["cfg"].state == state() else None

    @reactive.effect
    @reactive.event(input.run)
    def _run():
        c = cfg()
        if c is None:
            ui.notification_show("Assign counties to at least one region first.", type="warning")
            return
        if len(c.regions) < 1:
            return
        task(c, run_epoch())

    @reactive.calc
    def result():
        r = finished()
        req(r is not None and "error" not in r)
        return r

    @render.ui
    def stale():
        if task.status() == "running":
            reactive.invalidate_later(1)
            step = watchdog.current_step(ctx.session_id, "STI Index run")
            first = cfg() is not None and sf.uses_ml(cfg())
            return caption(("First the 2024 STI forecasts by region (Ridge, LASSO, elastic net), then the indexes, "
                            "regressions and inference… " if first else
                            "Computing the indexes, regressions and bootstrap… ")
                           + (f"Now: {step}." if step else ""))
        r = finished()
        if r is not None:
            if "error" in r:
                return alert(r["error"], "danger")
            if r["cfg"] != cfg():
                return alert("Settings or regions changed since the last run: press **Compute index**.", "warning")
        return None

    def need_result():
        if finished() is None:
            return alert("Paint the regions, set the options at left and press **Compute index**.", "info")
        return None

    @render.ui
    def status1():
        return need_result()

    @render.ui
    def status2():
        return need_result()

    @render.ui
    def status3():
        return need_result()

    @render.ui
    def status4():
        return need_result()

    # ---- header and regions --------------------------------------------------------------------------------------
    @render.ui
    def header():
        c = cfg()
        n = len(assign())
        return TagList(ui.h4(f"{STATE_NAMES[state()]}: STI and HIV indexes by region", class_="mt-2"),
                       md_caption(f"{n} of {len(counties())} counties assigned. Base year "
                                  f"{input.base_year()}; {'population-weighted' if input.weighted() else 'unweighted'}"
                                  f"; suppression: {ctx.mode_label()}." if c else "No counties assigned yet."))

    @render_plotly
    def region_map():
        st = state()
        a = assign()
        nm = region_names().get(st, {})
        fips = data.map_fips(st, "hiv_prevalence", 2023)
        cats = pd.Series({f: a.get(f, "none") for f in fips})
        colors = {**REGION_COLORS, "none": UNASSIGNED_COLOR}
        labels = {r: f"{r} {nm.get(r, '')}".strip() for r in REGIONS} | {"none": "not assigned"}
        hover = pd.Series({f: f"<b>{names().get(f, f)}</b> ({f})<br>{labels[cats[f]]}" for f in fips})
        fig = figures.county_map(st, fips, categories=cats, colors=colors, labels=labels, hover=hover,
                                 uirevision=f"ix-{st}")
        return fig, MAP_CONFIG

    @render.ui
    def region_info():
        a = assign()
        st = state()
        nm = region_names().get(st, {})
        p = data.population()
        p = p[(p["state"] == st) & (p["source"] == "atlas_total")]
        p = p[p["year"] == p["year"].max()].set_index("fips")["population"]
        rows = []
        for r in REGIONS:
            fl = [f for f, rr in a.items() if rr == r]
            rows.append({"Region": f"{r} {nm.get(r, '')}".strip(), "Counties": len(fl),
                         "Population (latest)": f"{p.reindex(fl).sum():,.0f}",
                         "EHE counties": sum(f in set(data.ehe_fips(st)) for f in fl)})
        warn = []
        small = [r["Region"] for r in rows if 0 < r["Counties"] < 2]
        if small:
            warn.append(alert(f"{', '.join(small)} has a single county: no between-county variation, no year fixed "
                              "effects and no clustered interval for it.", "warning"))
        empty = [r["Region"] for r in rows if r["Counties"] == 0]
        if empty and len(empty) < 4:
            warn.append(caption(f"Empty: {', '.join(empty)} (it is left out)."))
        un = len([f for f in counties() if f not in a])
        return TagList(html_table(pd.DataFrame(rows)), *warn,
                       caption(f"{un} counties not assigned (excluded from every regional statistic)."
                               " Starting assignment: " + ("the preset regions." if st in
                                                           data.default_regions() else
                                                           "four clusters of county centroids, north to south.")))

    # ---- 2024 STI forecasts: the models that won, and their bands (D-45) ------------------------------------------
    @render.ui
    def winners():
        r = finished()
        if r is None or "error" in r:
            return None
        res = r["res"]
        info = res.get("sti_forecast") or {}
        if not info:
            return None
        g = sf.winners_grid(res)
        if info.get("method") == "ml":
            w = info["winners"]
            fb = w[w["fallback"].astype(bool)]
            note = ("Chosen per region and STI by the lowest rolling back-test RMSE (log scale) among Ridge, LASSO "
                    "and elastic net, trained on the region's counties; the winner's 95% intervals are the bands "
                    "on the 2024 points in Trends." + (" Fallback to the pooled OLS: " + "; ".join(
                        f"{r_} {LABEL[j]} ({why})" for r_, j, why in zip(fb["region"], fb["disease"], fb["fallback"]))
                        + "." if len(fb) else ""))
            title = "2024 STI forecast models that won, by region"
        else:
            note = "Pooled OLS of each STI on its prior-year rate (all of the state's counties)."
            title = "2024 STI forecasts: pooled OLS"
        return ui.div(ui.h6(title, class_="mb-1"), html_table(g), caption(note),
                      class_="border rounded p-2 mb-2")

    @render.ui
    def forecast_table():
        r = result()
        tn = sf.table_num(r["res"])
        if tn is None:
            bd = sf.bands(r["res"])
            if bd.empty:
                return None
            t = bd.assign(Region=bd["region"].map(r["cfg"].region_label), STI=bd["disease"].map(LABEL))
            t["2024 index [95% band]"] = [f"{a:.2f} [{b:.2f}, {c:.2f}]" for a, b, c in zip(t["w_bar"], t["lo"],
                                                                                         t["hi"])]
            return TagList(ui.h6("2024 STI forecasts (pooled OLS): regional index and 95% band", class_="mt-3"),
                           html_table(t[["Region", "STI", "2024 index [95% band]"]]))
        return TagList(ui.h6("2024 STI forecasts by region: back-test RMSE of each model, the winner's coverage and "
                             "the 2024 regional index with its band", class_="mt-3"),
                       ui.div(html_table(tn.display()), class_="stif-scroll"),
                       caption("RMSE on log(1 + rate); naive = last published value. Coverage: share of back-test "
                               "county-years inside the winner's 95% interval. Band: the county bounds averaged over "
                               "the region with the index's own weights (conservative: every county at its bound at "
                               "once). The regressions' standard errors do not include this forecast error."))

    # ---- results --------------------------------------------------------------------------------------------------
    @render_plotly
    def trends():
        r = result()
        return figures.trends_fig(r["res"]["region_index"], r["cfg"], sf.bands(r["res"])), CHART_CONFIG

    @render.ui
    def trends_note():
        r = result()
        res, c = r["res"], r["cfg"]
        none = [f"{LABEL[j]} in {', '.join(c.region_label(x) for x in si.no_index_regions(res['region_index'], c, j))}"
                for j in ("chlamydia", "gonorrhea", "syphilis", "hiv_diagnoses", "hiv_prevalence")
                if si.no_index_regions(res["region_index"], c, j)]
        return caption("Log scale. Solid lines join reported years (dots); dashed segments in the same colour bridge "
                       "years with no regional index, or an index of 0, which a log axis cannot show; dotted segments "
                       "lead to hollow circles, the 2024 STI forecasts, with the forecast model's 95% band (the "
                       "regions' 2024 points are nudged apart so the bands do not overlap)."
                       + (f" No index at all for {'; '.join(none)}." if none else ""))

    @render.ui
    def table1():
        r = result()
        c = r["cfg"]
        zb = r["res"].get("zero_base_note")
        return TagList(ui.h6(f"Table 1: {c.base_year} base rates per 100,000 "
                             f"({'population-weighted' if c.weighted else 'unweighted county'} mean)", class_="mt-3"),
                       alert(zb, "warning") if zb else None,
                       html_table(si.table1(r["res"])),
                       caption("Parentheses: counties with an observed rate where some are suppressed. "
                               + " ".join(r["res"]["weight_notes"]) if c.weighted else
                               "Parentheses: counties with an observed rate where some are suppressed."))

    @render_plotly
    def coefs():
        r = result()
        return figures.coef_fig(r["res"]), CHART_CONFIG

    @reactive.effect
    def _scatter_year_bounds():
        # The slider spans the main sample's years of the finished run (e.g. 2008-2024) and keeps a range the user set.
        r = finished()
        if r is None or "error" in r:
            return
        res = r["res"]
        yrs = res["wide"]["year"]
        lo, hi = int(max(2008, yrs.min())), int(min(int(str(res["main_sample"])[-4:]), yrs.max()))
        with reactive.isolate():
            cur = input.scatter_years()
        a, b = (int(cur[0]), int(cur[1])) if cur else (lo, hi)
        a, b = max(lo, a), min(hi, b)
        if a > b:
            a, b = lo, hi
        ui.update_slider("scatter_years", min=lo, max=hi, value=(a, b))

    def scatter_span(res) -> tuple[int, int] | None:
        """The years the slider keeps, or None when it covers the run's whole main sample (nothing hidden)."""
        yrs = input.scatter_years()
        if not yrs:
            return None
        w = res["wide"]["year"]
        lo, hi = int(max(2008, w.min())), int(min(int(str(res["main_sample"])[-4:]), w.max()))
        a, b = int(yrs[0]), int(yrs[1])
        return None if a <= lo and b >= hi else (a, b)

    @render_plotly
    def scatter():
        r = result()
        return figures.scatter_fig(r["res"], input.scatter_hiv(), scatter_span(r["res"])), CHART_CONFIG

    @render.ui
    def scatter_note():
        res = result()["res"]
        hiv = input.scatter_hiv()
        gone = [x for x in res["cfg"].regions if x not in si.scatter_regions(res, hiv)]
        wtd = res["cfg"].weighted
        return caption("Each point is a county in one year, both indexes as differences from the region's "
                       + ("population-weighted " if wtd else "") + "mean that year (the year fixed effects taken "
                       "out), so the black line through the origin is the regression slope. "
                       + ("Point size is the county's population weight, which is why large counties pull the line. "
                          if wtd else "") + "Hollow points: 2024 (STI value forecast). Hover for the county."
                       + (f" Showing {scatter_span(res)[0]}-{scatter_span(res)[1]} only: each point is demeaned "
                          "within its own region-year, so hiding years does not move the others, and the line is "
                          "still the slope estimated on all years of the main sample."
                          if scatter_span(res) else "")
                       + (" " + si.unavailable_note(res, hiv, gone) + " Those columns are left out." if gone else ""))

    # ---- Pooled OLS by region under the county scatter (D-53): on demand, for the slider's years -------------------
    pooled_state = reactive.value(None)       # {"run": the index run, "cfg": PooledConfig, "res": pooled_ols.compute}

    def pooled_cfg_now(res) -> po.PooledConfig:
        lo, hi = po.main_years(res)
        yrs = input.scatter_years()
        a, b = (int(yrs[0]), int(yrs[1])) if yrs else (lo, hi)
        a, b = max(a, lo), min(b, hi)
        return po.PooledConfig((a, b) if a <= b else (lo, hi)).normalised()

    @reactive.effect
    @reactive.event(input.pooled_run)
    def _pooled_run():
        r = finished()
        if r is None or "error" in r:
            ui.notification_show("Compute the index first: the pooled regressions use the run's county indexes.",
                                 type="warning")
            return
        p = pooled_cfg_now(r["res"])
        try:
            out = pipeline.run_pooled_ols(r, p)
        except Exception:
            ui.notification_show(watchdog.log_exception("Pooled OLS"), type="error", duration=None)
            return
        pooled_state.set({"run": r, "cfg": p, "res": out})

    def pooled_result() -> dict:
        st = pooled_state()
        r = finished()
        req(st is not None and r is not None and st["run"] is r)
        return st["res"]

    @render.ui
    def pooled_status():
        r = finished()
        if r is None or "error" in r:
            return None
        st = pooled_state()
        now = pooled_cfg_now(r["res"])
        if st is None or st["run"] is not r:
            return alert(f"Press **Run Pooled OLS** for county-years {now.years[0]}-{now.years[1]} (the slider's "
                         "years).", "info")
        if st["cfg"] != now:
            a, b = st["cfg"].years
            return alert(f"The slider moved since the last run ({a}-{b}): press **Run Pooled OLS** for "
                         f"{now.years[0]}-{now.years[1]}.", "warning")
        return None

    @render.ui
    def pooled_tables():
        pres = pooled_result()
        hiv = input.scatter_hiv()
        a, b = pres["cfg"].years
        M = pres.get("imputations") or 0
        out = [caption(f"County-years {a}-{b}: {len(pres['fits'])} regressions, {len(pres['missing'])} without an "
                       "estimate. " + (f"Each pooled over {M} imputed panels (Rubin's rules). " if M else "")
                       + "Stars: * p < 0.10, ** p < 0.05, *** p < 0.01 (CR2, Satterthwaite df).")]
        for kind, h, s in po.tables_in(pres):
            if h != hiv:
                continue
            nt = po.table_num(pres, kind, h, s)
            title = po.table_title(pres, kind, h, s)
            if nt is None:
                out.append(alert(f"{title}: no region has enough county-years.", "warning"))
                continue
            out += [ui.h6(title, class_="mt-2"), ui.div(html_table(nt.display()), class_="stif-scroll"),
                    caption(" ".join(po.table_notes(pres, kind, h, s)))]
        return TagList(*out)

    @render_plotly
    def pooled_fig():
        pres = pooled_result()
        return figures.pooled_scatter_fig(pres, input.scatter_hiv()), CHART_CONFIG

    @render.ui
    def pooled_fig_note():
        pres = pooled_result()
        return caption(po.figure_caption(pres, input.scatter_hiv()) + " The downloads draw the HIV measure shown, "
                       "with this caption, as PNG (200 dpi), SVG or PDF (vector).")

    def _pooled_fig_stem() -> str:
        a, b = pooled_result()["cfg"].years
        return f"stif_pooled_ols_scatter_{state()}_{input.scatter_hiv()}_{a}-{b}"

    def _pooled_fig_bytes(fmt: str) -> bytes:
        pres = pooled_result()
        from .. import pdf_figures as pf
        with pipeline.BUILD_LOCK:                       # matplotlib is shared with report builds
            return pf.pooled_scatter(pres, input.scatter_hiv(), fmt=fmt, caption=True)

    @render.download(filename=lambda: _pooled_fig_stem() + ".png", media_type="image/png")
    def pooled_fig_png():
        yield _pooled_fig_bytes("png")

    @render.download(filename=lambda: _pooled_fig_stem() + ".svg", media_type="image/svg+xml")
    def pooled_fig_svg():
        yield _pooled_fig_bytes("svg")

    @render.download(filename=lambda: _pooled_fig_stem() + ".pdf", media_type="application/pdf")
    def pooled_fig_pdf():
        yield _pooled_fig_bytes("pdf")

    @reactive.effect
    def _pooled_table_choices():
        st = pooled_state()
        if st is None:
            ui.update_select("pooled_table", choices={})
            return
        pres = st["res"]
        ch = {"|".join(k): po.table_title(pres, *k) for k in po.tables_in(pres) if po.table_num(pres, *k) is not None}
        with reactive.isolate():
            cur = input.pooled_table()
        ui.update_select("pooled_table", choices=ch, selected=cur if cur in ch else next(iter(ch), None))

    def pooled_export_parts():
        pres = pooled_result()
        k = input.pooled_table()
        req(k)
        kind, hiv, sti = (k.split("|") + ["", ""])[:3]
        nt = po.table_num(pres, kind, hiv, sti)
        req(nt is not None)
        return nt, po.table_title(pres, kind, hiv, sti), po.table_notes(pres, kind, hiv, sti), (kind, hiv, sti)

    def _pooled_stem() -> str:
        kind, hiv, sti = (input.pooled_table() or "||").split("|")[:3]
        a, b = pooled_result()["cfg"].years
        return f"stif_pooled_ols_{state()}_{hiv}_{sti or 'slopes'}_{a}-{b}"

    @render.download(filename=lambda: _pooled_stem() + ".md")
    def pooled_dl_md():
        nt, title, notes, _k = pooled_export_parts()
        yield io.export_markdown(nt, title, notes)

    @render.download(filename=lambda: _pooled_stem() + ".tex")
    def pooled_dl_tex():
        nt, title, notes, k = pooled_export_parts()
        yield io.export_latex(nt, title, notes, label="tab:pooled-ols-" + "-".join(x for x in k if x))

    @render.download(filename=lambda: _pooled_stem() + ".png", media_type="image/png")
    def pooled_dl_png():
        nt, title, notes, _k = pooled_export_parts()
        with pipeline.BUILD_LOCK:                       # matplotlib is shared with report builds
            png = io.export_png(nt, title, notes)
        yield png

    @render.download_button(filename=lambda: f"stif_code_pooled_ols_{state()}_{pooled_result()['cfg'].years[0]}-"
                                             f"{pooled_result()['cfg'].years[1]}.zip", media_type="application/zip")
    async def pooled_code():
        r, p, langs = result(), pooled_result()["cfg"], list(input.code_langs() or ("python", "r"))
        zbytes, _ = await _build("Pooled OLS reproduction code", pipeline.index_code, r, langs, pooled=p)
        yield zbytes

    @render.ui
    def pooled_export():
        nt, title, notes, k = pooled_export_parts()
        md_id, tex_id = session.ns("pooled_md_text"), session.ns("pooled_tex_text")
        hidden = "position:absolute;left:-9999px;top:0;width:1px;height:1px;"
        tex = io.export_latex(nt, title, notes, label="tab:pooled-ols-" + "-".join(x for x in k if x))
        return ui.div(
            ui.download_button("pooled_dl_md", "Markdown (.md)", class_="btn-sm"),
            ui.download_button("pooled_dl_tex", "LaTeX (.tex)", class_="btn-sm"),
            ui.download_button("pooled_dl_png", "Image (.png)", class_="btn-sm"),
            ui.tags.button("Copy Markdown", type="button", class_="btn btn-sm btn-outline-secondary",
                           onclick=f"stifCopy('{md_id}', this)"),
            ui.tags.button("Copy LaTeX", type="button", class_="btn btn-sm btn-outline-secondary",
                           onclick=f"stifCopy('{tex_id}', this)"),
            ui.download_button("pooled_code", "Reproduction code (.zip)", class_="btn-sm"),
            ui.tags.textarea(io.export_markdown(nt, title, notes), id=md_id, readonly=True, style=hidden),
            ui.tags.textarea(tex, id=tex_id, readonly=True, style=hidden),
            class_="d-flex gap-2 flex-wrap position-relative")

    @render.data_frame
    def table2():
        r = result()
        t = si.table2(r["res"])
        return render.DataGrid(t, width="100%")

    @render.ui
    def table2_df():
        # audit A20 (D-80, D-83): degrees of freedom and between-imputation variance share beside every interval
        res = result()["res"]
        nt = si.table2_df_num(res)
        if nt is None:
            return None
        return TagList(ui.h6("Degrees of freedom and between-imputation variance share (λ)", class_="mt-3"),
                       ui.div(html_table(nt.display()), class_="stif-scroll"),
                       caption("CR2 Satterthwaite degrees of freedom of each interval above; below about 4 the "
                               "interval rests on little information, often one dominant county. λ = (1 + 1/M)B / T: the between-imputation share of the slope's total variance (multiple "
                               "imputation only). It is not the share of county-years imputed: many imputed county-years "
                               "give a small λ when the imputations agree on the slope."))

    @render.ui
    def method_note():
        r = result()
        res = r["res"]
        txt = (f"OLS{' (WLS, population weights)' if r['cfg'].weighted else ''} with year fixed effects, "
               f"{res['main_sample']}; 95% intervals by {res['method']}, clustered by county; R² is partial.")
        if res.get("choice"):
            ch = res["choice"]
            txt += (f" Placebo test chose {res['method']}: mean false-positive rate WCB "
                    f"{100 * ch['rej_wcb_mean']:.1f}%, CR2 {100 * ch['rej_cr2_mean']:.1f}% (target 5%).")
        mi = res.get("mi") or {}
        if mi.get("M"):
            txt += (f" Suppressed HIV counts multiply imputed ({int(mi['diagnostics']['n_suppressed'].sum())} "
                    f"county-years, {mi['M']} imputations; negative binomial with county, year and STI terms); "
                    "slopes, CR2 standard errors and intervals pooled by Rubin's rules. The wild bootstrap and the "
                    "placebo test apply in exclude mode only.")
        elif mi.get("note"):
            txt += " " + mi["note"]
        miss = si.missing_note(res)
        mw = si.mi_warnings(res)                                  # audit A04, D-81
        ma = si.mi_adjustments(res)                               # D-82
        if ma:
            txt += " Imputation model adjustments (D-82): " + " ".join(ma)
        return TagList(alert("Imputation model warning: " + " ".join(mw), "warning") if mw else None,
                       alert("Empty grey circles at 0 mark designs with no estimate. " + miss, "warning") if miss
                       else None, caption(txt))

    @render.ui
    def table_twfe():
        # D-60: the two-way model (county and year fixed effects), shown with every run
        res = result()["res"]
        t = si.table2(res, "results_twfe")
        if t.empty:
            return None
        fe = res["results_twfe"]
        ff = si.twfe_facts(res)
        note = (f"OLS{' (WLS, population weights)' if res['cfg'].weighted else ''} with county and year fixed "
                f"effects, {res['main_sample']}; 95% intervals by {fe['method'].iat[0]}"
                + (" pooled by Rubin's rules" if (res.get("mi") or {}).get("M") else "")
                + ", clustered by county; R² is within county and year.")
        if ff:
            note += (f" Against year effects only: {ff['same_sign']} of {ff['n']} slopes keep their sign, median "
                     f"ratio {ff['median_ratio']:.2f}; intervals exclude zero in {ff['n_sig']} (year effects: "
                     f"{ff['n_sig_year']}).")
        return TagList(ui.h6("Two-way fixed effects: county and year", class_="mt-3"),
                       ui.div(html_table(t), class_="stif-scroll"), caption(note))

    @render.ui
    def robust():
        r = result()
        rb = r["res"]["robustness"].copy()
        if rb.empty:
            return None
        rb["hiv"], rb["sti"] = rb["hiv"].map(LABEL), rb["sti"].map(LABEL)
        rb = rb.rename(columns={"hiv": "HIV", "sti": "STI", "region": "Region", "slope": "Slope",
                                "slope_no_fe": "No FE", "slope_county_fe": "County FE", "loo_min": "LOO min",
                                "loo_max": "LOO max", "loo_county": "Most influential"})
        return TagList(ui.h6("Robustness: other specifications and leave-one-county-out", class_="mt-3"),
                       ui.div(html_table(rb), class_="stif-scroll"))

    @render.ui
    def table3():
        r = result()
        t = si.table3(r["res"])
        for c in t.columns[2:]:
            t[c] = t[c].map(lambda v: "—" if pd.isna(v) else f"{v:.2f}")
        return TagList(ui.h6(f"Statewide-base index ({r['cfg'].base_year} mean across the state's counties = 1)",
                             class_="mt-2"), html_table(t))

    @render_plotly
    def index_map():
        r = result()
        res = r["res"]
        ci = res["county_index"]
        j, yr, col = input.map_measure(), int(input.map_year()), input.map_base()
        st = r["cfg"].state
        fips = data.map_fips(st, j, yr)
        d = ci[(ci["disease"] == j) & (ci["year"] >= 2008)]
        import plotly.graph_objects as go
        fig = go.Figure()
        gj = data.counties_geojson((st,))
        nm = names()
        shown = set()
        lo_all, hi_all = d[col].min(), d[col].quantile(0.95)
        for i, (reg, g) in enumerate(d.groupby("region")):
            gy = g[(g["year"] == yr) & g[col].notna()]
            if gy.empty:
                continue
            lo, hi = (lo_all, hi_all) if col == "w_state" else (g[col].min(), g[col].quantile(0.95))
            shown |= set(gy["fips"])
            fig.add_trace(go.Choroplethmap(
                geojson=gj, locations=gy["fips"], z=gy[col], zmin=lo, zmax=hi,
                colorscale=[[k / 4, c] for k, c in enumerate(REGION_RAMPS[reg])],
                marker=dict(line=dict(color="white", width=0.5)),
                text=[f"<b>{nm.get(f, f)}</b><br>{reg}<br>rate {rt:,.1f}"
                      + (f" (forecast; 95% {lo_:,.1f}-{hi_:,.1f})" if e and np.isfinite(lo_) else
                         " (forecast)" if e else "")
                      + f"<br>index (own base) {w:.2f}<br>index (statewide base) {ws:.2f}"
                      for f, rt, e, w, ws, lo_, hi_ in
                      zip(gy["fips"], gy["rate"], gy["is_estimate"], gy["w"], gy["w_state"],
                          gy["rate_lwr"].astype(float), gy["rate_upr"].astype(float))],
                hoverinfo="text", colorbar=dict(title=dict(text=reg), x=1.0 + 0.0, y=0.88 - i * 0.25, len=0.2,
                                                thickness=10, tickformat=".2f")))
        rest = [f for f in fips if f not in shown]
        if rest:
            fig.add_trace(go.Choroplethmap(geojson=gj, locations=rest, z=[0] * len(rest),
                                           colorscale=[[0, "#b9b8b1"], [1, "#b9b8b1"]], showscale=False,
                                           marker=dict(line=dict(color="#333", width=0.8)),
                                           text=[f"{nm.get(f, f)}: no value / not assigned" for f in rest],
                                           hoverinfo="text"))
        figures._map_layout(fig, st, 560, f"ixmap-{st}", legend=False)
        return fig, MAP_CONFIG

    @render.ui
    def pc_summary():
        r = result()
        pc = r["pc"]
        if pc.empty:
            return alert("No design had enough county-years for the predictive check.", "warning")
        sk = pc.groupby("weighting")["skill"].median()
        piv = pc.pivot_table(index=["hiv", "sti", "region"], columns="weighting", values="skill").dropna()
        better = int((piv.get("population-weighted", 0) > piv.get("unweighted", 0)).sum()) if len(piv) else 0
        return TagList(
            ui.div(metric("Median skill, unweighted", f"{sk.get('unweighted', np.nan):+.3f}"),
                   metric("Median skill, weighted", f"{sk.get('population-weighted', np.nan):+.3f}"),
                   metric("Designs improved by weighting", f"{better} of {len(piv)}")),
            caption(f"Each county's HIV rate in {r['cfg'].eval_years[0]}-{r['cfg'].eval_years[1]} is predicted from its "
                    "lagged HIV and STI indexes (coefficients from earlier years only) and compared with persistence; "
                    "skill = 1 - RMSE/RMSE(persistence) on the rate scale. Both weighting configurations are always "
                    "computed, whichever the toggle shows elsewhere."))

    @render_plotly
    def pc_fig():
        r = result()
        req(len(r["pc"]))
        return figures.predictive_fig(r["pc"], r["cfg"]), CHART_CONFIG

    @render.ui
    def pc_table():
        r = result()
        pc = r["pc"]
        req(len(pc))
        t = pc.assign(hiv=pc["hiv"].map(LABEL), sti=pc["sti"].map(LABEL)).rename(
            columns={"weighting": "Weighting", "region": "Region", "hiv": "HIV", "sti": "STI", "n": "County-years",
                     "rmse_model": "RMSE model", "rmse_naive": "RMSE naive", "skill": "Skill"})
        return ui.div(html_table(t, digits=3), class_="stif-scroll")

    # ---- Index OLS (D-50): on demand, after a run -------------------------------------------------------------------
    ols_state = reactive.value(None)          # {"run": the index run, "cfg": OLSConfig, "res": index_ols.compute(...)}

    def ols_cfg_now() -> io.OLSConfig:
        yrs = input.ols_years() or io.DEFAULT_YEARS
        return io.OLSConfig(years=(int(yrs[0]), int(yrs[1])), cross=tuple(input.ols_cross() or ()),
                            cross_intercept=bool(input.ols_cross_int()),
                            dynamic=tuple(input.ols_dyn() or ()),
                            diag_prev_lag=bool(input.ols_prev_lag())).normalised()

    def report_ocfg() -> io.OLSConfig:
        """What the reports use: the tab's years, intercept and prevalence-lag switch, and the ad hoc / supplemental
        models ticked under 'Index OLS report' (tick boxes on demand)."""
        o = ols_cfg_now()
        cross = tuple(input.ols_rep_cross_which() or ()) if input.ols_rep_cross() else ()
        dyn = tuple(input.ols_rep_dyn_which() or ()) if input.ols_rep_dyn() else ()
        return io.OLSConfig(years=o.years, cross=cross, cross_intercept=o.cross_intercept, dynamic=dyn,
                            diag_prev_lag=o.diag_prev_lag).normalised()

    @reactive.effect
    def _ols_report_follows_tab():
        # The report's tick boxes start from what the tab computes, and can then be narrowed or widened.
        ui.update_checkbox_group("ols_rep_cross_which", selected=list(input.ols_cross() or ()))
        ui.update_checkbox_group("ols_rep_dyn_which", selected=list(input.ols_dyn() or ()))

    @reactive.effect
    @reactive.event(input.ols_run)
    def _ols_run():
        r = finished()
        if r is None or "error" in r:
            ui.notification_show("Compute the index first: Index OLS uses the run's regional indexes.", type="warning")
            return
        o = ols_cfg_now()
        try:
            out = pipeline.run_index_ols(r, o)
        except Exception:
            ui.notification_show(watchdog.log_exception("Index OLS"), type="error", duration=None)
            return
        ols_state.set({"run": r, "cfg": o, "res": out})

    def ols_result() -> dict:
        st = ols_state()
        r = finished()
        req(st is not None and r is not None and st["run"] is r)
        return st["res"]

    @render.ui
    def status_ols():
        if finished() is None:
            return alert("Paint the regions, set the options at left and press **Compute index**; then **Run Index "
                         "OLS** here.", "info")
        st = ols_state()
        if st is None or st["run"] is not finished():
            return alert("Choose the years and models, then press **Run Index OLS**.", "info")
        if st["cfg"] != ols_cfg_now():
            return alert("The Index OLS choices changed since the last run: press **Run Index OLS**.", "warning")
        return None

    @render.ui
    def ols_note():
        res = ols_result()
        o = res["cfg"]
        M = res.get("imputations") or 0
        F = res["fits"]
        own = F[F["family"] == "own"] if len(F) else F
        rng = (f"{int(own['first_year'].min())}-{int(own['last_year'].max())}" if len(own) else "none")
        dl = own[own["hiv"] == "hiv_diagnoses"] if o.diag_prev_lag and len(own) else own.iloc[0:0]
        if len(dl):                                     # the prevalence lag costs the diagnoses model 2008 (D-52)
            rng += f"; diagnoses with the prevalence lag {int(dl['first_year'].min())}-{int(dl['last_year'].max())}"
        return caption(f"Window {o.years[0]}-{o.years[1]} (years used by the primary models: {rng}); "
                       + ("HIV diagnoses model with the region's HIV prevalence index in t−1 (δ); "
                          if o.diag_prev_lag else "")
                       + f"{len(F)} models estimated, {len(res['missing'])} without an estimate. "
                       + (f"Each model pooled over {M} imputed panels (Rubin's rules; F by D1). " if M else
                          "Classical OLS. ")
                       + "Stars: * p < 0.10, ** p < 0.05, *** p < 0.01.")

    def _ols_table_ui(res, family, hiv, option=""):
        nt = io.table_num(res, family, hiv, option)
        if nt is None:
            return alert(f"{io.table_title(res, family, hiv, option)}: no region has enough years.", "warning")
        return TagList(ui.h6(io.table_title(res, family, hiv, option), class_="mt-2"),
                       ui.div(html_table(nt.display()), class_="stif-scroll"),
                       caption(" ".join(io.table_notes(res, family, hiv, option))))

    @render_plotly
    def ols_own_fig():
        res = ols_result()
        return figures.index_ols_fig(res, "own", input.ols_hiv()), CHART_CONFIG

    @render.ui
    def ols_own_table():
        res = ols_result()
        return TagList(caption("Grey line: y = x (observed = fitted), so a point's vertical distance from it is that "
                               "year's residual. Point diameter: the region's population that year (one scale for all "
                               "panels); labels: years."),
                       _ols_table_ui(res, "own", input.ols_hiv()))

    def _cross_outputs(sti):
        @output(id=f"ols_cross_head_{sti}")
        @render.ui
        def _head():
            res = ols_result()
            if sti not in res["cfg"].cross:
                return (caption(f"{OLS_STI_CHOICES[sti]}: not run (tick it under 'Ad hoc' and press Run Index OLS).")
                        if not res["cfg"].cross and sti == io.STI_ORDER[0] else None)
            return ui.h6(f"Every region's {LABEL[sti].lower()} index", class_="mt-3")

        @output(id=f"ols_cross_fig_{sti}")
        @render_plotly
        def _fig():
            res = ols_result()
            req(sti in res["cfg"].cross)
            return figures.index_ols_fig(res, "cross", input.ols_hiv(), sti), CHART_CONFIG

        @output(id=f"ols_cross_table_{sti}")
        @render.ui
        def _table():
            res = ols_result()
            req(sti in res["cfg"].cross)
            return _ols_table_ui(res, "cross", input.ols_hiv(), sti)

    for _sti in io.STI_ORDER:
        _cross_outputs(_sti)

    @render.ui
    def ols_dyn_tables():
        res = ols_result()
        if not res["cfg"].dynamic:
            return caption("No supplemental equation was run: tick one or more and press Run Index OLS.")
        return TagList(*[_ols_table_ui(res, "dynamic", input.ols_hiv(), d) for d in res["cfg"].dynamic])

    # Table export: Markdown, LaTeX, PNG downloads and copy to the clipboard
    @reactive.effect
    def _ols_table_choices():
        st = ols_state()
        if st is None:
            ui.update_select("ols_table", choices={})
            return
        res = st["res"]
        ch = {"|".join(k): io.table_title(res, *k) for k in io.tables_in(res)
              if io.table_num(res, *k) is not None}
        with reactive.isolate():
            cur = input.ols_table()
        ui.update_select("ols_table", choices=ch, selected=cur if cur in ch else next(iter(ch), None))

    def ols_export_key() -> tuple[str, str, str]:
        k = input.ols_table()
        req(k)
        fam, hiv, opt = (k.split("|") + ["", ""])[:3]
        return fam, hiv, opt

    def ols_export_parts():
        res = ols_result()
        fam, hiv, opt = ols_export_key()
        nt = io.table_num(res, fam, hiv, opt)
        req(nt is not None)
        return res, nt, io.table_title(res, fam, hiv, opt), io.table_notes(res, fam, hiv, opt), (fam, hiv, opt)

    def _ols_stem() -> str:
        fam, hiv, opt = ols_export_key()
        return f"stif_index_ols_{state()}_{fam}_{hiv}" + (f"_{opt}" if opt else "")

    @render.download(filename=lambda: _ols_stem() + ".md")
    def ols_dl_md():
        _, nt, title, notes, _k = ols_export_parts()
        yield io.export_markdown(nt, title, notes)

    @render.download(filename=lambda: _ols_stem() + ".tex")
    def ols_dl_tex():
        _, nt, title, notes, k = ols_export_parts()
        yield io.export_latex(nt, title, notes, label="tab:index-ols-" + "-".join(x for x in k if x))

    @render.download(filename=lambda: _ols_stem() + ".png", media_type="image/png")
    def ols_dl_png():
        _, nt, title, notes, _k = ols_export_parts()
        with pipeline.BUILD_LOCK:                       # matplotlib is shared with report builds
            png = io.export_png(nt, title, notes)
        yield png

    @render.ui
    def ols_export():
        _, nt, title, notes, k = ols_export_parts()
        md_id, tex_id = session.ns("ols_md_text"), session.ns("ols_tex_text")
        hidden = "position:absolute;left:-9999px;top:0;width:1px;height:1px;"
        return ui.div(
            ui.download_button("ols_dl_md", "Markdown (.md)", class_="btn-sm"),
            ui.download_button("ols_dl_tex", "LaTeX (.tex)", class_="btn-sm"),
            ui.download_button("ols_dl_png", "Image (.png)", class_="btn-sm"),
            ui.tags.button("Copy Markdown", type="button", class_="btn btn-sm btn-outline-secondary",
                           onclick=f"stifCopy('{md_id}', this)"),
            ui.tags.button("Copy LaTeX", type="button", class_="btn btn-sm btn-outline-secondary",
                           onclick=f"stifCopy('{tex_id}', this)"),
            ui.tags.textarea(io.export_markdown(nt, title, notes), id=md_id, readonly=True, style=hidden),
            ui.tags.textarea(io.export_latex(nt, title, notes, label="tab:index-ols-" + "-".join(x for x in k if x)),
                             id=tex_id, readonly=True, style=hidden),
            class_="d-flex gap-2 flex-wrap position-relative")

    # The Index OLS report, its assets and its reproduction code
    @render.ui
    def ols_report_note():
        st = ols_state()
        if finished() is None:
            return alert("Compute the index first.", "info")
        o = report_ocfg()
        ran = st["cfg"] if st is not None and st["run"] is finished() else None
        msg = (f"The report covers {o.years[0]}-{o.years[1]}: the primary models"
               + (" (HIV diagnoses with the prevalence index in t−1)" if o.diag_prev_lag else "")
               + (f", ad hoc tests for {', '.join(LABEL[x].lower() for x in o.cross)}" if o.cross else "")
               + (f", {len(o.dynamic)} supplemental equation{'s' if len(o.dynamic) > 1 else ''}" if o.dynamic else "")
               + ".")
        if ran is not None and (ran.years != o.years or ran.cross_intercept != o.cross_intercept
                                or ran.diag_prev_lag != o.diag_prev_lag):
            return alert(msg + " The years, the intercept or the prevalence-lag switch changed since the last Run "
                         "Index OLS; the report uses the current choices.", "warning")
        return caption(msg + " A model ticked for the report but not run on the tab is computed when the report "
                             "builds (a few seconds).")

    @render.download_button(filename=lambda: f"stif_index_ols_{state()}_{report_ocfg().years[0]}-"
                                             f"{report_ocfg().years[1]}.pdf", media_type="application/pdf")
    async def ols_report():
        r, o, author, app_ = result(), report_ocfg(), ctx.author(), input.ols_rep_appendix()
        pdf, rec = await _build("Index OLS PDF report", pipeline.index_ols_pdf, r, o, author=author, appendix=app_)
        ctx.log_changed.set(ctx.log_changed() + 1)
        ui.notification_show(f"Index OLS report archived under reports/ (configuration {rec['config_hash']})",
                             duration=6)
        yield pdf

    @render.download_button(filename=lambda: f"stif_report_assets_index_ols_{state()}.zip",
                            media_type="application/zip")
    async def ols_assets():
        r, o, author, app_ = result(), report_ocfg(), ctx.author(), input.ols_rep_appendix()
        zbytes, _ = await _build("Index OLS Report Assets", pipeline.index_ols_assets, r, o, author=author,
                                 appendix=app_)
        yield zbytes

    @render.download_button(filename=lambda: f"stif_code_index_ols_{state()}.zip", media_type="application/zip")
    async def ols_code():
        r, o, langs = result(), report_ocfg(), list(input.code_langs() or ("python", "r"))
        zbytes, _ = await _build("Index OLS reproduction code", pipeline.index_code, r, langs, ols=o)
        yield zbytes

    # ---- report -------------------------------------------------------------------------------------------------------
    @reactive.effect
    @reactive.event(input.sec_all)
    def _sec_all():
        ui.update_checkbox_group("sections", selected=list(reports.INDEX_SECTION_LABELS))

    @reactive.effect
    @reactive.event(input.sec_none)
    def _sec_none():
        ui.update_checkbox_group("sections", selected=[])

    def chosen_sections() -> list[str]:
        return list(input.sections() or ())

    # Downloads build in a worker thread as watched jobs (stif/watchdog.py): the app stays responsive while a report
    # builds, and a build that stops progressing for HANG_SECONDS is reported on screen and in the terminal.
    async def _build(label, fn, *args, **kwargs):
        try:
            return await watchdog.run_in_job(label, ctx.session_id, fn, *args, **kwargs)
        except Exception as exc:
            ui.notification_show(f"{watchdog.MESSAGE}. {label} failed: {type(exc).__name__}: {exc}", type="error",
                                 duration=None)
            raise

    def _part(stem: str) -> str:
        secs = chosen_sections()
        return stem if len(secs) == len(reports.INDEX_SECTION_LABELS) else stem + "_" + (
            secs[0] if len(secs) == 1 else f"{len(secs)}sections")

    @render.download_button(filename=lambda: f"{_part(f'stif_index_{state()}_base{input.base_year()}')}.pdf",
                            media_type="application/pdf")
    async def report():
        r, secs, author, app_, o = result(), chosen_sections(), ctx.author(), input.appendix(), report_ocfg()
        p = pooled_cfg_now(r["res"])
        pdf, rec = await _build("STI Index PDF report", pipeline.index_pdf, r, author=author, appendix=app_,
                                sections=secs, ols=o, pooled=p)
        ctx.log_changed.set(ctx.log_changed() + 1)
        ui.notification_show(f"Report archived under reports/ (configuration {rec['config_hash']}; "
                             f"{len(secs)} of {len(reports.INDEX_SECTION_LABELS)} sections)", duration=6)
        yield pdf

    @render.download_button(
        filename=lambda: f"{_part(f'stif_report_assets_index_{state()}_base{input.base_year()}')}.zip",
        media_type="application/zip")
    async def assets():
        r, secs, author, app_, o = result(), chosen_sections(), ctx.author(), input.appendix(), report_ocfg()
        p = pooled_cfg_now(r["res"])
        zbytes, _ = await _build("STI Index Report Assets", pipeline.index_assets, r, author=author, appendix=app_,
                                 sections=secs, ols=o, pooled=p)
        yield zbytes

    @render.download_button(filename=lambda: f"stif_code_index_{state()}_base{input.base_year()}.zip",
                            media_type="application/zip")
    async def code():
        r, langs, secs = result(), list(input.code_langs() or ("python", "r")), chosen_sections()
        # the report's own record: with the opt-in sections ticked, the scripts rebuild them and carry the PDF's hash
        o = report_ocfg() if "index_ols" in secs else None
        p = pooled_cfg_now(r["res"]) if "pooled_ols" in secs else None
        zbytes, _ = await _build("STI Index reproduction code", pipeline.index_code, r, langs, ols=o, pooled=p,
                                 report_type="sti_index")
        yield zbytes

    @render.download_button(filename="parquet_data.zip", media_type="application/zip")
    async def data_zip():
        yield await _build("parquet_data.zip", codegen.data_zip)

    @render.ui
    def report_note():
        r = finished()
        if r is None:
            return alert("Compute the index first; the report describes the finished run.", "info")
        if "error" in r:
            return alert(r["error"], "danger")
        if r["cfg"] != cfg():
            return alert("The settings changed after the last run; the report will describe the last run, not the "
                         "current settings. Press Compute index to update it.", "warning")
        n = len(chosen_sections())
        if n == 0:
            return alert("No section is ticked: the PDF will hold only the configuration summary and record (and the "
                         "mathematical appendix if it is ticked).", "warning")
        secs = chosen_sections()
        pw = pooled_cfg_now(r["res"]).years if "pooled_ols" in secs else None
        return caption("The full report takes 10-30 seconds (figures and tables are rendered at print resolution); "
                       f"{n} of {len(reports.INDEX_SECTION_LABELS)} sections are ticked."
                       + (f" Pooled OLS by region: county-years {pw[0]}-{pw[1]}, the county-scatter slider's years."
                          if pw else "")
                       + (" Index OLS: the Index OLS tab's choices." if "index_ols" in secs else ""))

    return cfg


# =====================================================================================================================
# Starting assignments
# =====================================================================================================================
def starting_assignment(state: str) -> tuple[dict, dict]:
    """The preset regions where they exist (the data release's default_regions.json with the preset's corrections,
    PRESET_REGION_CHANGES: Mono County in R4, D-71), otherwise four k-means clusters ordered north to south.

    # R: a <- default_regions[[state]]$assignment; a[names(preset_changes[[state]])] <- preset_changes[[state]]
    """
    dr = data.default_regions().get(state)
    if dr:
        return dict(dr["assignment"]) | PRESET_REGION_CHANGES.get(state, {}), dict(dr["names"])
    d = data.state_frame(state, "exclude")
    have = set(d.loc[d["rate"].notna(), "fips"])
    fips = [f for f in data.map_fips(state, "hiv_prevalence", 2023) if f in have] or sorted(have)
    return auto_regions(state, fips, "kmeans"), {}


def auto_regions(state: str, fips: list[str], how: str) -> dict:
    """Four geographic regions from county centroids, numbered north to south (R1 northernmost)."""
    info = data.county_info().drop_duplicates("fips").set_index("fips").reindex(fips).dropna(subset=["lon"])
    if info.empty:
        return {}
    k = min(4, len(info))
    lat0 = info["lat"].mean()
    X = np.column_stack([info["lon"] * np.cos(np.radians(lat0)), info["lat"]])
    if how == "quadrants":
        lab = (X[:, 1] < np.median(X[:, 1])).astype(int) * 2 + (X[:, 0] >= np.median(X[:, 0])).astype(int)
    else:
        from sklearn.cluster import KMeans
        lab = KMeans(n_clusters=k, n_init=10, random_state=0).fit_predict(X)
    order = pd.Series(X[:, 1]).groupby(lab).mean().sort_values(ascending=False).index.tolist()
    rank = {c: REGIONS[i] for i, c in enumerate(order)}
    return {f: rank[l] for f, l in zip(info.index, lab)}
