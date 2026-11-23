"""
stif-app.py -- STI Forecasting: county STI/HIV forecasting, regional STI indexes, population and EHE views, in one
Shiny for Python app.

    uv run shiny run stif-app.py --launch-browser          (http://127.0.0.1:8000)

Brings together three projects (see README.md and docs/DECISIONS.md):
  * HW5 (CompSci 715): the county forecaster, now with STI covariates, STI x HIV interactions and neighbouring-county
    (space-time lag) covariates, spatial diagnostics and county selection;            -> tab "Forecasts"
  * Paper STI Index: regional STI/HIV indexes for any state and four hand-drawn regions, variable base year,
    population weighting, CR2 / wild-cluster-bootstrap regressions, PDF workup;       -> tab "STI Index"
  * ehe-dashboard-shiny: population and EHE / PS21-2102 views, plus Moran's I within the STI Index regions
                                                                                      -> tab "Population Dashboard"
plus suppression as a unit-level variable with an include/exclude toggle (style of TDA-EHE, which stays separate),
a Methods tab and a log of every report. This file is only the shell: the work is in the stif/ package. It also
hosts the hang watchdog (stif/watchdog.py): a run or report that makes no progress for 30 seconds puts "Error: Check
terminal for any error codes" on screen, with the diagnostic in the terminal.

The app reads the prebuilt files in data/ only (scripts/build_*.py make them) and never touches the network.
LOCAL USE ONLY: data/ehe holds restricted-derived PS21-2102 extracts; do not deploy.

# R: shinyApp(ui = page_navbar(sidebar = ..., nav_panel(...)), server = function(input, output, session) {...})
"""
from __future__ import annotations

import sys
from pathlib import Path
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).resolve().parent))          # `import stif` however the app is started

from shiny import App, reactive, render, ui  # noqa: E402

from stif import data, watchdog  # noqa: E402
from stif.config import APP_VERSION, DEFAULT_MODE, STATE_NAMES, SUPPRESSION_MODES, WWW_DIR  # noqa: E402
from stif.plotly_output import PLOTLY_BINDING_JS  # noqa: E402
from stif.tabs import data_tab, forecast_tab, index_tab, log_tab, methods_tab, population_tab  # noqa: E402
from stif.ui_helpers import STYLE_CSS, caption, md_caption  # noqa: E402

try:
    STATES = data.states_with_data()
    DATA_ERROR = None
except data.DataMissingError as exc:          # a fresh checkout without data/: say which script builds it
    STATES, DATA_ERROR = ["CA"], str(exc)

sidebar = ui.sidebar(
    ui.input_select("state", "State", {s: f"{STATE_NAMES[s]} ({s})" for s in STATES},
                    selected="CA" if "CA" in STATES else STATES[0]),
    ui.input_radio_buttons("mode", "Suppressed HIV county-years", SUPPRESSION_MODES, selected=DEFAULT_MODE),
    ui.div("Applies to every tab. Suppressed HIV counts are 1-4 (AtlasPlus publishes 0 or ≥ 5); 'include' enters "
           "them at the chosen bound over the county's 13+ population. STI cells have no bound and stay missing.",
           class_="stif-help"),
    ui.input_text("author", "Author on reports", "Seth Meyer"),
    ui.hr(),
    ui.output_ui("data_info"),
    width=290,
)

app_ui = ui.page_navbar(
    ui.nav_panel("Forecasts", forecast_tab.panel_ui("fc")),
    ui.nav_panel("STI Index", index_tab.panel_ui("ix")),
    ui.nav_panel("Population Dashboard", population_tab.panel_ui("pop"), value="Population Dashboard"),
    ui.nav_panel("Data & suppression", data_tab.panel_ui("ds")),
    ui.nav_panel("Methods", methods_tab.panel_ui("mt")),
    ui.nav_panel("Report log", log_tab.panel_ui("rl")),
    title="STI Forecasting",
    window_title="STI Forecasting",
    id="tab",
    sidebar=sidebar,
    header=ui.TagList(
        ui.head_content(ui.tags.style(STYLE_CSS)),
        ui.tags.script(PLOTLY_BINDING_JS),
        ui.tags.script(watchdog.CLIENT_JS),            # browser-side hang banner (the server may be the hung part)
        ui.div(ui.markdown(f"**Data error.** {DATA_ERROR}"), class_="alert alert-danger") if DATA_ERROR else None,
    ),
    fillable=False,
)


def server(input, output, session):
    ctx = SimpleNamespace(
        state=input.state, mode=input.mode, author=lambda: input.author() or "Seth Meyer",
        mode_label=lambda: SUPPRESSION_MODES[input.mode()].lower(), log_changed=reactive.value(0),
        index_cfg=lambda: None, session_id=session.id,
        last_index=reactive.value(None),               # the last finished STI Index run (Population Dashboard import)
        # bound to the root session: called from a module, an unbound update would be namespaced ("pop-state")
        set_state=lambda st: ui.update_select("state", selected=st, session=session))
    ctx.index_cfg = index_tab.panel_server("ix", ctx)
    forecast_tab.panel_server("fc", ctx)
    population_tab.panel_server("pop", ctx)
    data_tab.panel_server("ds", ctx)
    log_tab.panel_server("rl", ctx)

    # ---- hang watchdog (stif/watchdog.py) -------------------------------------------------------------------------------
    watchdog.start_loop_monitor()                      # once per process: reports a blocked event loop in the terminal

    @reactive.effect
    def _watchdog():
        reactive.invalidate_later(2)
        for j in watchdog.recovered(session.id):
            j.reported = False
            watchdog.note_recovered(j)
            ui.notification_remove(f"stif-hang-{j.id}")
        for j in watchdog.stalled(session.id):
            if not j.reported:
                j.reported = True
                summary = watchdog.report_hang(j)
                ui.notification_show(ui.TagList(ui.tags.b(watchdog.MESSAGE), ui.div(summary, class_="small")),
                                     type="error", duration=None, id=f"stif-hang-{j.id}")

    @render.ui
    def data_info():
        p = data.panel()
        st = p[p["state"] == input.state()]
        return ui.TagList(
            caption(f"CDC AtlasPlus county data, {len(STATES)} jurisdictions (50 states + DC). "
                    f"{STATE_NAMES[input.state()]}: {st['fips'].nunique()} counties; HIV 2008-2024, STIs 2000-2023. "
                    "Rates per 100,000 (HIV: aged 13+). Syphilis = primary and secondary."),
            md_caption(f"stif-app {APP_VERSION} · local use only"))


app = App(app_ui, server, static_assets={"/www": WWW_DIR})
