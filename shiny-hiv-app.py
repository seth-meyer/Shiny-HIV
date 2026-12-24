"""
shiny-hiv-app.py -- Shiny-HIV: county STI/HIV forecasting, regional STI indexes, population views, in one
Shiny for Python app.

    uv run shiny run shiny-hiv-app.py --launch-browser          (http://127.0.0.1:8000)

Tabs (see README.md; every judgment call is dated in docs/DECISIONS.md):
  * Forecasts: one-year-ahead county forecasts (Ridge, LASSO, elastic net) with STI covariates, interactions and
    neighbouring-county (space-time lag) covariates, spatial diagnostics and county selection;
  * STI Index: regional STI/HIV indexes for any state and four hand-drawn regions, variable base year, population
    weighting, CR2 / wild-cluster-bootstrap regressions, Index LASSO, PDF workup;
  * Population Dashboard: county and state population, plus Moran's I within the STI Index regions;
  * Data & suppression: observation status as a unit-level variable, with the suppression setting in the sidebar;
plus a Methods tab and a log of every report. This file is only the shell: the work is in the stif/ package. It also
hosts the hang watchdog (stif/watchdog.py): a run or report that makes no progress for 30 seconds puts "Error: Check
terminal for any error codes" on screen, with the diagnostic in the terminal.
At the bottom of the sidebar, a configuration hash from any archived report fills in that run's state and settings
(stif/restore.py, D-58), and after the next STI Index run says whether the run reproduces the hash.

The app reads the prebuilt files in data/ only (scripts/build_*.py make them): from the local data/ folder by default,
or, with DATA_MODE=remote, the same files from the pinned public data release (stif/data_access.py, docs/DEPLOYMENT.md).
Every data file is public and may be deployed (Seth, D-62).

# R: shinyApp(ui = page_navbar(sidebar = ..., nav_panel(...)), server = function(input, output, session) {...})
"""
from __future__ import annotations

import os

# One BLAS / OpenMP thread per process, set before numpy loads (D-67). On Linux, numpy's OpenBLAS starts one thread per
# visible core; a hosted container sees the whole machine but is allowed about one CPU, so the threads fight over it and
# the many small matrix products of the imputation model run tens of times slower (the STI Index run stalled on Posit
# Connect Cloud). One thread is also the faster choice for matrices this small. An explicit setting still wins.
for _var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import sys  # noqa: E402
from pathlib import Path  # noqa: E402
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).resolve().parent))          # `import stif` however the app is started

from shiny import App, reactive, render, ui  # noqa: E402

from stif import data, restore, watchdog  # noqa: E402
from stif.config import APP_VERSION, DEFAULT_MODE, STATE_NAMES, SUPPRESSION_MODES, WWW_DIR  # noqa: E402
from stif.plotly_output import PLOTLY_BINDING_JS  # noqa: E402
from stif.tabs import data_tab, forecast_tab, index_tab, log_tab, methods_tab, population_tab  # noqa: E402
from stif.ui_helpers import STYLE_CSS, alert, caption, md_caption  # noqa: E402

try:
    STATES = data.states_with_data()
    DATA_ERROR = None
except data.DataMissingError as exc:          # a fresh checkout without data/: say which script builds it
    STATES, DATA_ERROR = ["CA"], str(exc)

sidebar = ui.sidebar(
    ui.input_select("state", "State", {s: f"{STATE_NAMES[s]} ({s})" for s in STATES},
                    selected="CA" if "CA" in STATES else STATES[0]),
    ui.input_radio_buttons("mode", "Suppressed HIV county-years", SUPPRESSION_MODES, selected=DEFAULT_MODE),
    ui.div("Applies to every tab. Suppressed HIV counts are 1-4 (AtlasPlus publishes 0 or ≥ 5). 'Multiply impute' "
           "draws them within 1-4 in the STI Index tab (Forecasts then uses published values); 'include' enters "
           "them at the chosen value over the county's 13+ population. STI cells have no bound and stay missing.",
           class_="stif-help"),
    ui.input_text("author", "Author on reports", ""),         # blank by default: no name on a report unless typed
    ui.hr(),
    ui.output_ui("data_info"),
    # Bottom left: restore a previous run from its configuration hash (D-58)
    ui.div(
        ui.input_text("restore_hash", "Restore a run from its configuration hash", placeholder="e.g. 3a9da21e9bdf",
                      spellcheck="false"),
        ui.input_action_button("restore_go", "Fill in settings", class_="btn-sm btn-outline-primary mb-2"),
        ui.output_ui("restore_status"),
        class_="stif-restore",
    ),
    width=290,
)
RESTORE_CSS = """
.bslib-sidebar-layout > .sidebar > .sidebar-content:has(> .stif-restore) { min-height: 100%; }
.stif-restore { margin-top: auto; padding-top: 0.6rem; border-top: 1px solid var(--bs-border-color); }
.stif-restore .form-control { font-family: var(--bs-font-monospace); font-size: 0.85rem; }
.stif-flag { position: absolute; left: -9999px; }
.stif-restore ul { padding-left: 1rem; margin-bottom: 0.3rem; }
"""
KIND_LABEL = {"sti_index": "STI Index report", "sti_index_ols": "Index OLS report (retired)",
              "sti_index_pooled_ols": "pooled OLS tables", "ml_forecast": "forecast report"}

app_ui = ui.page_navbar(
    ui.nav_panel("Forecasts", forecast_tab.panel_ui("fc")),
    ui.nav_panel("STI Index", index_tab.panel_ui("ix")),
    ui.nav_panel("Population Dashboard", population_tab.panel_ui("pop"), value="Population Dashboard"),
    ui.nav_panel("Data & suppression", data_tab.panel_ui("ds")),
    ui.nav_panel("Methods", methods_tab.panel_ui("mt")),
    ui.nav_panel("Report log", log_tab.panel_ui("rl")),
    title="Shiny-HIV",
    window_title="Shiny-HIV",
    id="tab",
    sidebar=sidebar,
    header=ui.TagList(
        ui.head_content(ui.tags.style(STYLE_CSS + RESTORE_CSS)),
        ui.tags.script(PLOTLY_BINDING_JS),
        ui.tags.script(watchdog.CLIENT_JS),            # browser-side hang banner (the server may be the hung part)
        ui.div(ui.markdown(f"**Data error.** {DATA_ERROR}"), class_="alert alert-danger") if DATA_ERROR else None,
    ),
    fillable=False,
)


def server(input, output, session):
    ctx = SimpleNamespace(
        state=input.state, mode=input.mode, author=lambda: input.author().strip(),
        mode_label=lambda: SUPPRESSION_MODES[input.mode()].lower(), log_changed=reactive.value(0),
        index_cfg=lambda: None, session_id=session.id,
        last_index=reactive.value(None),               # the last finished STI Index run (Population Dashboard import)
        restore_request=reactive.value(None),          # {"settings": restore.settings(rec), "n": k} (D-58)
        # bound to the root session: called from a module, an unbound update would be namespaced ("pop-state")
        set_state=lambda st: ui.update_select("state", selected=st, session=session))
    ctx.index_cfg = index_tab.panel_server("ix", ctx)
    forecast_tab.panel_server("fc", ctx)
    population_tab.panel_server("pop", ctx)
    data_tab.panel_server("ds", ctx)
    log_tab.panel_server("rl", ctx)

    # ---- restore a run from its configuration hash (D-58) -------------------------------------------------------------
    # The record is found in reports/ (stif/restore.py); the state and suppression mode are set here, every other
    # control by its own tab (ctx.restore_request). Nothing runs: the user presses Compute index / Run forecasts.
    restored = reactive.value(None)                    # {"rec", "where", "settings", "run_before"} or {"error"}

    def do_restore(text: str):
        try:
            rec, where = restore.find_record(text)
            s = restore.settings(rec)
            if s["state"] not in STATES:
                raise restore.RestoreError(f"The record is for {s['state']}, which has no data in this copy of the app.")
        except restore.RestoreError as exc:
            restored.set({"error": str(exc)})
            return
        ui.update_select("state", selected=s["state"])
        ui.update_radio_buttons("mode", selected=s["mode"])
        with reactive.isolate():
            before = ctx.last_index()
            n = (ctx.restore_request() or {}).get("n", 0) + 1
        ctx.restore_request.set({"settings": s, "n": n})
        ui.update_navset("tab", selected="STI Index" if s["kind"] == "index" else "Forecasts")
        restored.set({"rec": rec, "where": where, "settings": s, "run_before": before})

    @reactive.effect
    @reactive.event(input.restore_go)
    def _restore_clicked():
        do_restore(input.restore_hash())

    @reactive.effect
    @reactive.event(input.restore_hash, ignore_init=True)
    def _restore_typed():
        # a full hash pasted or typed fills in at once; partial text waits for the button
        if restore.normalise_hash(input.restore_hash()):
            do_restore(input.restore_hash())

    @reactive.calc
    def restore_check() -> dict | None:
        """After the first STI Index run since the restore: does it reproduce the loaded hash?"""
        r = restored()
        if not r or "error" in r or r["settings"]["kind"] != "index":
            return None
        run = ctx.last_index()
        if run is None or run is r["run_before"] or run["cfg"].state != r["settings"]["state"]:
            return None
        return restore.check(r["rec"], restore.index_check_record(run, r["settings"]))

    @render.ui
    def restore_status():
        r = restored()
        if r is None:
            return caption("Paste a hash from a report's footer, a file name or the Report log: the app fills in that "
                           "run's state and settings, ready to compute.")
        if "error" in r:
            return alert(r["error"], "warning")
        s, rec = r["settings"], r["rec"]
        when = str(rec.get("generated", ""))[:16].replace("T", " ")
        what = KIND_LABEL.get(rec["report_type"], rec["report_type"])
        nxt = ("**Compute index** on the STI Index tab" if s["kind"] == "index" else "**Run forecasts**")
        if rec["report_type"] == "sti_index_pooled_ols":
            nxt += ", then **Run Pooled OLS** under County scatter"
        if s.get("lasso"):
            nxt += ", then **Run Section 1**" + (" and **Run Section 2**" if s["lasso"]["section2"] else "") \
                + " on Index LASSO"
        head = (f"**{s['hash']}** filled in: {what}, {STATE_NAMES.get(s['state'], s['state'])}, {when} "
                f"(Shiny-HIV {rec.get('app_version', '?')}). Press {nxt}.")
        out = [md_caption(head)]
        if s["notes"]:
            out.append(ui.tags.ul(*[ui.tags.li(n) for n in s["notes"]], class_="stif-help"))
        chk = restore_check()
        if chk is not None:
            if chk["verdict"] == "same":
                out.append(alert(f"The run reproduces configuration **{s['hash']}**.", "success"))
            elif chk["verdict"] == "settings":
                out.append(alert(f"Every setting of **{s['hash']}** is reproduced, on the same data files. The run's "
                                 f"hash is **{chk['hash']}**: records now fingerprint data by content and include "
                                 "the two-way fixed-effects regressions (D-59, D-60).", "success"))
            else:
                out.append(alert(f"The run's configuration is **{chk['hash']}**, not {s['hash']}. Differs in: "
                                 + ", ".join(f"`{d}`" for d in chk["diff"][:8])
                                 + (" …" if len(chk["diff"]) > 8 else "") + ".", "warning"))
        return ui.TagList(*out)

    # ---- hang watchdog (stif/watchdog.py) -------------------------------------------------------------------------------
    watchdog.start_loop_monitor()                      # once per process: reports a blocked event loop in the terminal
    watchdog.log_runtime()                             # once per process: CPUs and BLAS threads, for the server log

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
            md_caption(f"Shiny-HIV {APP_VERSION} · {data.STORE.label()}"))


app = App(app_ui, server, static_assets={"/www": WWW_DIR})
