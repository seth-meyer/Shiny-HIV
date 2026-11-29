"""Report log tab: every report generated, with its configuration record (from reports/report_log.jsonl).

# R: DT::datatable(jsonlite::stream_in(file("reports/report_log.jsonl"))).
"""
from __future__ import annotations

import json

import pandas as pd
from shiny import module, reactive, render, req, ui

from .. import reports
from ..config import REPORT_ARCHIVE, REPORTS_DIR, STATE_NAMES, SUPPRESSION_MODES
from ..ui_helpers import caption, md_caption


def _short(text: str, n: int = 48) -> str:
    """Keep log rows one or two lines high; the full record is in the detail pane."""
    text = str(text)
    return text if len(text) <= n else text[: n - 1].rstrip() + "…"


@module.ui
def panel_ui():
    return ui.div(
        ui.h4("Report log", class_="mt-2"),
        md_caption(f"Every PDF built in the app is archived in `{REPORTS_DIR.name}/` with a JSON record of its "
                   "configuration: state, counties, regional assignments, index base year, weighting, model "
                   "specification and evaluation period. Select a row to see the full record."
                   if REPORT_ARCHIVE else
                   "**Reports are not archived on this public server** (`SHINY_HIV_REPORT_ARCHIVE=off`): it is shared by every "
                   "visitor and its disk is reset on restart. Each PDF still carries its full configuration record and "
                   "hash, so a downloaded report can be restored from its hash in a local copy of the app."),
        ui.output_data_frame("log"),
        ui.output_ui("detail"),
    )


@module.server
def panel_server(input, output, session, ctx):
    @reactive.calc
    def frame() -> pd.DataFrame:
        ctx.log_changed()
        return reports.report_log()

    @render.data_frame
    def log():
        f = frame()
        if f.empty:
            return render.DataGrid(pd.DataFrame({"Report": ["No reports yet."]}))
        v = pd.DataFrame({
            "Generated": f["generated"], "Type": f["report_type"], "State": f["state"].map(STATE_NAMES),
            "Config": f["config_hash"], "Base year": f.get("index_base_year"),
            "Weighting": f["weighting"].map(lambda w: "population" if isinstance(w, dict) and w.get("enabled")
                                            else "unweighted"),
            "Suppression": f["suppression_mode"].map(lambda m: SUPPRESSION_MODES.get(m, m)),
            "Model": f["model_specifications"].map(lambda m: _short(m.get("summary", "") if isinstance(m, dict) else "")),
            "Evaluation": f["evaluation_period"].map(lambda e: _short(e.get("summary", "") if isinstance(e, dict)
                                                                       else "")),
            "PDF": f.get("pdf")}).iloc[::-1]
        return render.DataGrid(v, width="100%", selection_mode="row")

    @render.ui
    def detail():
        f = frame()
        req(not f.empty)
        sel = list(log.cell_selection().get("rows", ())) if log.cell_selection() else []
        if not sel:
            return caption("Select a report to see its full configuration record.")
        rec = f.iloc[::-1].iloc[sel[0]].to_dict()
        return ui.tags.pre(json.dumps(rec, indent=1, default=str), style="font-size:0.75rem; max-height:30rem")
