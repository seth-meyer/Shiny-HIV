"""Data & suppression tab: observation status as a unit-level variable, mapped by year, summarised
over time, as year-to-year transitions and as county profiles; plus what the suppression toggle changes.

# R: a Shiny module; the tables are dplyr::count() / tidyr::pivot_wider() of the status column.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from htmltools import TagList
from shiny import module, reactive, render, req, ui

from .. import data, figures
from .. import suppression as sp
from ..config import LABEL, MEASURES, STATE_NAMES, STATUS_COLOR, STATUS_LABEL, SUPPRESSION_MODES
from ..plotly_output import CHART_CONFIG, MAP_CONFIG, output_plotly, render_plotly
from ..ui_helpers import caption, html_table, md_caption, metric, YEAR_PLAY

MEAS = {k: v["label"] for k, v in MEASURES.items()}


@module.ui
def panel_ui():
    return ui.div(
        ui.output_ui("header"),
        ui.layout_columns(ui.input_select("measure", "Measure", MEAS, selected="hiv_diagnoses"),
                          ui.input_slider("year", "Year", min=2000, max=2024, value=2023, sep="", animate=YEAR_PLAY),
                          col_widths=(4, 8)),
        ui.output_ui("metrics"),
        ui.layout_columns(ui.div(output_plotly("status_map"), caption("Observation status of every county in the "
                                                                        "year; hover for the published count or the "
                                                                        "censoring interval.")),
                          ui.div(output_plotly("shares"), ui.output_ui("transition")), col_widths=(6, 6)),
        ui.output_ui("profiles"),
        ui.output_ui("toggle_effect"),
    )


@module.server
def panel_server(input, output, session, ctx):
    @reactive.calc
    def units() -> pd.DataFrame:
        d = data.state_frame(ctx.state(), ctx.mode())
        return d[d["disease"] == input.measure()]

    @reactive.effect
    def _years():
        u = units()
        if u.empty:
            return
        with reactive.isolate():
            cur = input.year()
        lo, hi = int(u["year"].min()), int(u["year"].max())
        ui.update_slider("year", min=lo, max=hi, value=min(max(cur, lo), hi))

    @render.ui
    def header():
        return TagList(ui.h4(f"{STATE_NAMES[ctx.state()]}: observation status and suppression", class_="mt-2"),
                       md_caption("Every county-year carries one status: **positive** (published count > 0; for HIV "
                                  "≥ 5), **zero**, **suppressed** (HIV: 1-4 cases, interval-censored) or **not "
                                  "available**. Status is data, not a nuisance flag. The setting in the sidebar decides "
                                  "how suppressed HIV county-years are handled: multiply imputed within 1-4 cases (the "
                                  "default), excluded, or entered at 1, 2.5 or 4 cases. Imputation is used in the STI "
                                  "Index tab; with it selected, the Forecasts tab uses published values."))

    @render.ui
    def metrics():
        u = units()
        y = u[u["year"] == int(input.year())]
        c = y["obs_status"].astype(str).value_counts()
        return ui.div(*[metric(STATUS_LABEL[s], f"{int(c.get(s, 0))}") for s in STATUS_LABEL],
                      metric("Entered at a bound", f"{int(y['is_bound'].sum())}",
                             help=SUPPRESSION_MODES[ctx.mode()]))

    @render_plotly
    def status_map():
        st, yr = ctx.state(), int(input.year())
        y = units()[units()["year"] == yr].set_index("fips")
        fips = data.map_fips(st, input.measure(), yr)
        nm = data.county_names(st)

        def hov(f):
            if f not in y.index:
                return f"<b>{nm.get(f, f)}</b><br>no row"
            r = y.loc[f]
            s = str(r["obs_status"])
            cases = (f"{int(r['cases_lo'])}-{int(r['cases_hi'])} (censored)" if s == "suppressed" and
                     pd.notna(r["cases_lo"]) else ("—" if pd.isna(r["cases"]) else f"{r['cases']:,.0f}"))
            return (f"<b>{nm.get(f, f)}</b> ({f})<br>{STATUS_LABEL[s]}<br>cases: {cases}<br>"
                    f"years in this status: {int(r['run_length'])}<br>previous year: "
                    f"{STATUS_LABEL.get(str(r['prev_status']), '—')}")
        hover = pd.Series({f: hov(f) for f in fips})
        return figures.county_map(st, fips, categories=y["obs_status"].astype(str), colors=STATUS_COLOR,
                                  labels=STATUS_LABEL, hover=hover, height=480,
                                  uirevision=f"ds-{st}"), MAP_CONFIG

    @render_plotly
    def shares():
        u = units()
        req(len(u))
        return figures.status_shares_fig(sp.status_shares(u), f"{LABEL[input.measure()]}: status by year"), \
            CHART_CONFIG

    @render.ui
    def transition():
        u = units()
        t = sp.transition_matrix(u)
        t.index = [STATUS_LABEL[i] for i in t.index]
        t.columns = [STATUS_LABEL[c] for c in t.columns]
        return TagList(ui.h6("Year-to-year transitions (row: status in t-1; share of next year's status)",
                             class_="mt-2"), html_table(t.reset_index(names="t-1 \\ t"), digits=2))

    @render.ui
    def profiles():
        u = units()
        prof = sp.county_profile(u)
        cnt = prof["profile"].value_counts().rename_axis("Profile").reset_index(name="Counties")
        nm = data.county_names(ctx.state())
        worst = prof.sort_values("share_suppressed", ascending=False).head(15)
        worst = pd.DataFrame({"County": worst["fips"].map(nm), "Years": worst["n_years"],
                              "Suppressed": worst["n_suppressed"], "Share": worst["share_suppressed"],
                              "Switches": worst["n_switches"], "Longest suppressed run": worst["longest_suppressed_run"]})
        return ui.layout_columns(
            ui.div(ui.h6("County profiles over the whole series", class_="mt-3"), html_table(cnt)),
            ui.div(ui.h6("Most suppressed counties", class_="mt-3"), html_table(worst, digits=2)),
            col_widths=(4, 8))

    @render.ui
    def toggle_effect():
        st, j = ctx.state(), input.measure()
        if j not in ("hiv_diagnoses", "hiv_prevalence"):
            return md_caption("STI 'suppression' in these exports is whole-jurisdiction non-reporting (Maryland 2021, "
                              "Connecticut 2022, Kalawao HI), not small counts, so STI cells have no bound and the "
                              "toggle does not change them.")
        rows = []
        for mode in [m for m in SUPPRESSION_MODES if m != "impute"]:      # imputation: STI Index, not a fixed value
            d = data.state_frame(st, mode)
            d = d[(d["disease"] == j)]
            g = d.groupby("year").apply(
                lambda x: np.average(x["rate_used"].dropna(), weights=x.loc[x["rate_used"].notna(), "population"]
                                     .fillna(1)) if x["rate_used"].notna().any() else np.nan, include_groups=False)
            rows.append({"Mode": SUPPRESSION_MODES[mode], "County-years with a value": int(d["rate_used"].notna().sum()),
                         "Entered at a bound": int(d["is_bound"].sum()),
                         "Mean county rate, last year": float(d.loc[d["year"] == d["year"].max(), "rate_used"].mean()),
                         "Population-weighted rate, last year": float(g.iloc[-1]) if len(g) else np.nan})
        return TagList(ui.h6("What the suppression toggle changes for this measure", class_="mt-3"),
                       html_table(pd.DataFrame(rows), digits=2),
                       caption("Bounds use the county's AtlasPlus-implied 13+ population. Multiple imputation (the "
                               "default) is not a fixed value: the STI Index tab draws each suppressed HIV count from a "
                               "negative binomial within 1-4, 50 times, and pools by Rubin's rules (Methods M2); the "
                               "Forecasts tab then uses published values. Forecast back-tests and the index "
                               "performance check always score against published values only."))
