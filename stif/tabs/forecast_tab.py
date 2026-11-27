"""Forecasts tab: Ridge / LASSO / elastic net with STI covariates, interactions and neighbouring-county covariates.

Nothing is fitted until "Run forecasts" is pressed; fits run in a worker thread (Shiny ExtendedTask) and are cached per
(pool, specification, model), so re-running with one more model refits only that model. Changing a control after a run
marks the results out of date; the year slider and the county selection only re-slice a finished run.

# R: a Shiny module (moduleServer) with an ExtendedTask (promises + future) around the fit.
"""
from __future__ import annotations

import asyncio

import numpy as np
import pandas as pd
from htmltools import TagList
from shiny import module, reactive, render, req, ui

from .. import codegen, data, figures, pipeline, reports, watchdog
from .. import forecast as fc
from ..config import (FORECAST_TARGETS, LABEL, MODELS, POOLS, STATE_NAMES, STATUS_COLOR,
                      STATUS_LABEL, STIS, WEIGHT_TYPES)
from ..plotly_output import CHART_CONFIG, MAP_CONFIG, output_plotly, render_plotly
from ..ui_helpers import alert, caption, html_table, md_caption, metric, YEAR_PLAY

TARGETS = {t: LABEL[t] for t in FORECAST_TARGETS}
SPATIAL = {"own": "Neighbours' own rate (W·y, t-1)", "cov": "Neighbours' covariates (W·x, t-1)"}
COLOR_BY = {"rate": "Rate per 100,000", "status": "Observation status", "lisa": "Local Moran cluster (after a run)"}
LISA_COLORS = {"HH": "#d7301f", "LL": "#2a78d6", "HL": "#f4a582", "LH": "#92c5de", "n.s.": "#eeeeee",
               "no neighbours": "#ffffff"}


@module.ui
def panel_ui():
    controls = ui.sidebar(
        ui.input_radio_buttons("target", "Infection to forecast", TARGETS, selected="hiv_diagnoses"),
        ui.input_checkbox_group("models", "Models", list(MODELS), selected=["Ridge"], inline=True),
        ui.input_checkbox_group("covariates", "Infection covariates (t-1)", {}, selected=[]),
        ui.input_checkbox_group("interactions", "Interaction terms", fc.INTERACTION_LABELS, selected=[]),
        ui.div("Interactions use centred log rates; 'own × covariate' gives HIV × chlamydia, HIV × gonorrhea and "
               "HIV × syphilis when the target is HIV. Only included covariates interact.", class_="stif-help"),
        ui.input_checkbox_group("spatial", "Neighbouring-county covariates", SPATIAL, selected=[]),
        ui.input_select("weights", "Neighbours", WEIGHT_TYPES, selected="queen"),
        ui.layout_columns(ui.input_numeric("k", "k nearest", 5, min=2, max=12),
                          ui.input_numeric("band", "Band, km", 100, min=20, max=600, step=10), col_widths=(6, 6)),
        ui.input_switch("cross_state", "Neighbours may be in other states", value=True),
        ui.input_radio_buttons("pool", "Training pool", POOLS, selected="state"),
        ui.input_task_button("run", "Run forecasts", label_busy="Fitting models...", class_="btn-primary"),
        ui.output_ui("stale"),
        width=340, open="always",
    )
    main = ui.div(
        ui.output_ui("header"),
        ui.layout_columns(
            ui.input_slider("year", "Data through (the forecast is for the next year)", min=2010, max=2024,
                            value=2023, step=1, sep="", width="100%", animate=YEAR_PLAY),
            ui.input_radio_buttons("color_by", "Colour counties by", COLOR_BY, selected="rate", inline=True),
            col_widths=(6, 6)),
        output_plotly("map", click_input="map_click"),
        caption("Click a county to add it to the selection (click again to remove). The selection is what the "
                "charts, the basket total and the report show; the training pool is set at left. Grey: no "
                "published value that year."),
        ui.div(
            ui.input_action_button("pick_ehe", "EHE counties", class_="btn-sm btn-outline-secondary me-1"),
            ui.input_action_button("pick_cbo", "PS21-2102 CBO counties", class_="btn-sm btn-outline-secondary me-1"),
            ui.input_action_button("pick_top", "10 largest", class_="btn-sm btn-outline-secondary me-1"),
            ui.input_action_button("pick_all", "All counties", class_="btn-sm btn-outline-secondary me-1"),
            ui.input_action_button("pick_clear", "Clear", class_="btn-sm btn-outline-secondary"),
            class_="mb-1"),
        ui.output_ui("chips"),
        ui.layout_columns(
            ui.input_selectize("county", "County for the comparison table", choices={}),
            ui.input_select("show_model", "Model shown in the charts", list(MODELS), selected="Ridge"),
            col_widths=(6, 6)),
        ui.output_ui("status"),
        ui.navset_card_underline(
            ui.nav_panel("Forecasts", output_plotly("grid"), ui.output_ui("grid_note"),
                         output_plotly("basket_plot"), ui.output_ui("basket_note")),
            ui.nav_panel("Model comparison", ui.output_ui("table_title"), ui.output_data_frame("summary"),
                         ui.output_ui("verdict")),
            ui.nav_panel("Coefficients", ui.output_ui("coef_note"), output_plotly("coefs")),
            ui.nav_panel("Spatial diagnostics", ui.output_ui("spatial_note"), output_plotly("moran"),
                         ui.output_ui("lisa_table")),
            ui.nav_panel("Specification comparison",
                         md_caption("Fits nested specifications (own lags only → + infection covariates → + "
                                    "interactions → + neighbour lags → full) with one model on the same pool and "
                                    "scores them on the same county-years: does each block improve the forecast?"),
                         ui.layout_columns(ui.input_select("ab_model", "Model", list(MODELS), selected="Ridge"),
                                           ui.input_task_button("ab_run", "Compare specifications",
                                                                label_busy="Fitting..."), col_widths=(4, 8)),
                         ui.output_ui("ab_out"), output_plotly("ab_bars")),
            ui.nav_panel("Report",
                         md_caption("The PDF always contains the configuration record (state, counties, regional "
                                    "assignments, index base year, weighting, model specification, evaluation "
                                    "period); the mathematical appendix is optional. **Report Assets** is the same "
                                    "report as Quarto source (report.qmd, Typst) with every figure (PNG) and the "
                                    "numbers behind every table (CSV, drawn by tinytable). Choose the other sections:"),
                         ui.input_checkbox_group("sections", None, reports.ML_SECTION_LABELS,
                                                 selected=list(reports.ML_SECTION_LABELS)),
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
                                    "data bundle the scripts read; it also holds the restricted PS21-2102 extracts, "
                                    "marked local-use only in its README (no script reads them)."),
                         ui.input_checkbox_group("code_langs", None, {"python": "Python", "r": "R"},
                                                 selected=["python", "r"], inline=True),
                         ui.div(ui.download_button("code", "Download reproduction code (.zip)"),
                                ui.download_button("data_zip", "Download parquet_data.zip"),
                                class_="d-flex gap-2 flex-wrap"),
                         ),
            id="fc_tabs"),
    )
    return ui.layout_sidebar(controls, main, fillable=False)


@module.server
def panel_server(input, output, session, ctx):
    baskets = reactive.value({})            # state -> frozenset of selected FIPS
    ablation = reactive.value(None)
    # A restore (D-58) waiting for the controls that the state or target re-derive: covariates (their choices depend
    # on the target), the data-through year (its range does) and the comparison county (its choices are the basket).
    pending = reactive.value({})

    # ---- inputs that depend on the state / target -----------------------------------------------------------------
    @reactive.calc
    def state() -> str:
        return ctx.state()

    def _take(key: str, ok) -> object:
        """A restored value waiting in `pending`, used once when `ok(value)` holds (D-58)."""
        with reactive.isolate():
            p = dict(pending())
        if key in p and ok(p[key]):
            v = p.pop(key)
            pending.set(p)
            return v
        return None

    @reactive.effect
    def _covariate_choices():
        t = input.target()
        choices = {c: LABEL[c] for c in FORECAST_TARGETS if c != t}
        with reactive.isolate():
            cur = input.covariates()
        default = [c for c in choices if c in STIS] if t == "hiv_diagnoses" else list(choices)
        keep = [c for c in (cur or ()) if c in choices] or default
        got = _take("covariates", lambda v: v[0] == t)
        if got is not None:
            keep = [c for c in got[1] if c in choices]
        ui.update_checkbox_group("covariates", choices=choices, selected=keep)

    @reactive.effect
    def _year_bounds():
        t = input.target()
        d = data.state_frame(state(), "exclude")
        y = d.loc[(d["disease"] == t) & d["rate"].notna(), "year"]
        if y.empty:
            return
        lo, hi = int(y.min()) + 7, int(y.max())
        with reactive.isolate():
            cur = input.year()
        value = min(max(cur, lo), hi - 1) if cur else hi - 1
        got = _take("year", lambda v: v[:2] == (state(), t))
        if got is not None:
            value = min(max(got[2], lo), hi)
        ui.update_slider("year", min=lo, max=hi, value=value)

    @reactive.calc
    def names() -> dict:
        return data.county_names(state())

    @reactive.calc
    def basket() -> frozenset:
        b = baskets().get(state())
        if b is None:
            return default_basket(state())
        return b

    def set_basket(s):
        d = dict(baskets())
        d[state()] = frozenset(s)
        baskets.set(d)

    @reactive.effect
    @reactive.event(input.map_click)
    def _toggle():
        loc = (input.map_click() or {}).get("location")
        if not loc or loc not in names():
            return
        b = set(basket())
        b.symmetric_difference_update({loc})
        set_basket(b)

    @reactive.effect
    @reactive.event(input.pick_ehe)
    def _ehe():
        set_basket(data.ehe_fips(state()) or list(basket()))

    @reactive.effect
    @reactive.event(input.pick_cbo)
    def _cbo():
        set_basket(data.cbo_fips(state()) or list(basket()))

    @reactive.effect
    @reactive.event(input.pick_top)
    def _top():
        set_basket(largest(state(), 10))

    @reactive.effect
    @reactive.event(input.pick_all)
    def _all():
        set_basket(list(observed_fips()))

    @reactive.effect
    @reactive.event(input.pick_clear)
    def _clear():
        set_basket([])

    @reactive.effect
    def _county_choices():
        b = sorted(basket(), key=lambda f: names().get(f, f))
        with reactive.isolate():
            cur = input.county()
        got = _take("county", lambda v: v[0] == state() and v[1] in b)
        if got is not None:
            cur = got[1]
        ui.update_selectize("county", choices={f: names().get(f, f) for f in b},
                            selected=cur if cur in b else (b[0] if b else None))

    # ---- restore a run from its configuration hash (D-58; the field is at the bottom of the app's sidebar) ----------
    # The basket is stored for the record's state before the state input changes; the controls the state or target
    # re-derive take their restored values from `pending` (above). The Index tab restores its own part of the record.
    @reactive.effect
    @reactive.event(ctx.restore_request, ignore_init=True)
    def _restore():
        rq = ctx.restore_request()
        if not rq or rq["settings"]["kind"] != "forecast":
            return
        s = rq["settings"]
        st, t = s["state"], s["target"]
        with reactive.isolate():
            cur_state, cur_target = state(), input.target()
            b = dict(baskets())
        moves = st != cur_state or t != cur_target
        p = {"county": (st, s["county"])} if s["county"] else {}
        if t != cur_target:
            p["covariates"] = (t, tuple(s["covariates"]))
        if moves and s["year"]:
            p["year"] = (st, t, s["year"])
        pending.set(p)
        b[st] = frozenset(s["basket"])
        baskets.set(b)
        ui.update_radio_buttons("target", selected=t)
        ui.update_checkbox_group("models", selected=list(s["models"]))
        if t == cur_target:
            ui.update_checkbox_group("covariates", selected=list(s["covariates"]))
        if s["year"] and not moves:
            ui.update_slider("year", value=s["year"])
        ui.update_checkbox_group("interactions", selected=list(s["interactions"]))
        ui.update_checkbox_group("spatial", selected=list(s["spatial"]))
        ui.update_select("weights", selected=s["weights"])
        if s["k"]:
            ui.update_numeric("k", value=s["k"])
        if s["band_km"]:
            ui.update_numeric("band", value=s["band_km"])
        ui.update_switch("cross_state", value=s["cross_state"])
        ui.update_radio_buttons("pool", selected=s["pool"])
        if s["sections"]:
            ui.update_checkbox_group("sections", selected=list(s["sections"]))
        if s["appendix"] is not None:
            ui.update_checkbox("appendix", value=bool(s["appendix"]))

    @reactive.calc
    def observed_fips() -> list[str]:
        d = data.state_frame(state(), ctx.mode())
        return sorted(d.loc[(d["disease"] == input.target()) & d["rate_used"].notna(), "fips"].unique())

    # ---- specification -------------------------------------------------------------------------------------------
    @reactive.calc
    def spec() -> fc.Spec:
        return fc.Spec(target=input.target(), covariates=tuple(c for c in FORECAST_TARGETS
                                                               if c in (input.covariates() or ())),
                       interactions=tuple(i for i in fc.INTERACTION_LABELS if i in (input.interactions() or ())),
                       spatial=tuple(s for s in SPATIAL if s in (input.spatial() or ())),
                       weights=input.weights(), k=int(input.k() or 5), band_km=float(input.band() or 100),
                       cross_state=bool(input.cross_state()),
                       # multiple imputation is an STI Index method (D-44); forecasts use published values then
                       mode="exclude" if ctx.mode() == "impute" else ctx.mode())

    @reactive.calc
    def models() -> tuple[str, ...]:
        return tuple(m for m in MODELS if m in (input.models() or ()))

    @reactive.calc
    def key():
        return (state(), spec(), models(), input.pool(), tuple(sorted(basket())) if input.pool() == "basket" else ())

    # ---- the fit ---------------------------------------------------------------------------------------------------
    # A run belongs to the state it was launched in. Switching state clears it, and the specification comparison with
    # it (D-38): nothing from another state is shown, reported or exported, and a run still fitting when the state
    # changes is discarded when it finishes.
    run_epoch = reactive.value(0)

    @reactive.effect
    @reactive.event(state, ignore_init=True)
    def _clear_on_state_change():
        run_epoch.set(run_epoch() + 1)
        ablation.set(None)

    @ui.bind_task_button(button_id="run")
    @reactive.extended_task
    async def fit_task(k, epoch: int):
        st, sp, ms, pool_mode, bk = k

        def work():
            with watchdog.job(f"Forecasts run ({st})", ctx.session_id):     # watched: stalls are reported
                try:
                    return {**pipeline.run_forecast(st, sp, ms, pool_mode, bk), "key": k, "epoch": epoch}
                except (fc.ForecastError, pipeline.RunError) as exc:
                    return {"key": k, "error": str(exc), "epoch": epoch}
                except Exception:
                    return {"key": k, "error": watchdog.log_exception("The forecast run"), "epoch": epoch}
        return await asyncio.to_thread(work)

    @reactive.effect
    @reactive.event(input.run)
    def _run():
        if not models():
            ui.notification_show("Choose at least one model.", type="warning")
            return
        ablation.set(None)
        fit_task(key(), run_epoch())

    @reactive.calc
    def result():
        req(fit_task.status() == "success")
        r = fit_task.result()
        req(r.get("epoch") == run_epoch() and r["key"][0] == state())
        return r

    @render.ui
    def stale():
        if fit_task.status() == "running":
            reactive.invalidate_later(1)
            step = watchdog.current_step(ctx.session_id, "Forecasts run")
            return caption("Fitting… the rest of the app stays usable." + (f" Now: {step}." if step else ""))
        try:
            r = result()
        except Exception:
            return caption("Nothing fitted yet. Choose the specification, then press Run.")
        if r["key"] != key():
            return alert("The controls changed since the last run: press **Run forecasts** to refit.", "warning")
        return None

    @reactive.calc
    def view():
        r = result()
        req("error" not in r)
        yt = int(input.year())
        bt = r["bt"]
        req(bt["first_forecast"] is not None)
        return {**r, "year_t": yt, "spec": r["key"][1], "models": list(r["key"][2]), "pool_mode": r["key"][3]}

    # ---- header, map, chips -----------------------------------------------------------------------------------------
    @render.ui
    def header():
        sp = spec()
        return TagList(ui.h4(f"{STATE_NAMES[state()]}: {LABEL[sp.target]} forecasts", class_="mt-2"),
                       md_caption(f"Specification: {sp.label()}. Suppression: "
                                  f"{ctx.mode_label()}."))

    @reactive.calc
    def lisa_now():
        try:
            v = view()
        except Exception:
            return None
        a = v["actual"]
        yr = a[(a["year"] == v["year_t"]) & a["rate"].notna()].set_index("fips")["rate"]
        return fc.lisa(v["pool"], np.log1p(yr), v["spec"])

    @render_plotly
    def map():
        st, t, yr = state(), input.target(), int(input.year())
        d = data.state_frame(st, ctx.mode())
        d = d[(d["disease"] == t) & (d["year"] == yr)].set_index("fips")
        fips = data.map_fips(st, t, yr)
        nm = names()
        sel = basket()

        def hov(f):
            if f not in d.index:
                return f"<b>{nm.get(f, f)}</b><br>no row"
            r = d.loc[f]
            s = str(r["obs_status"])
            rate = "—" if pd.isna(r["rate"]) else f"{r['rate']:,.1f}"
            extra = f"<br>bound used: {r['rate_used']:,.2f}" if r["is_bound"] else ""
            cases = (f"{int(r['cases_lo'])}–{int(r['cases_hi'])}" if s == "suppressed" and pd.notna(r["cases_lo"])
                     else ("—" if pd.isna(r["cases"]) else f"{r['cases']:,.0f}"))
            return (f"<b>{nm.get(f, f)}</b> ({f})<br>{LABEL[t]}, {yr}: {rate} per 100,000<br>cases: {cases}"
                    f"<br>status: {STATUS_LABEL.get(s, s)}{extra}<br>{'selected' if f in sel else 'click to select'}")

        hover = pd.Series({f: hov(f) for f in fips})
        cb = input.color_by()
        if cb == "status":
            fig = figures.county_map(st, fips, categories=d["obs_status"].astype(str), colors=STATUS_COLOR,
                                     labels=STATUS_LABEL, hover=hover, selected=sel, uirevision=f"fc-{st}")
        elif cb == "lisa" and lisa_now() is not None and len(lisa_now()):
            li = lisa_now().set_index("fips")["cluster"]
            fig = figures.county_map(st, fips, categories=li, colors=LISA_COLORS, hover=hover, selected=sel,
                                     uirevision=f"fc-{st}")
        else:
            fig = figures.county_map(st, fips, z=d["rate_used"], hover=hover, selected=sel,
                                     colorbar="Rate per<br>100,000", uirevision=f"fc-{st}")
        return fig, MAP_CONFIG

    @render.ui
    def chips():
        b = sorted(basket(), key=lambda f: names().get(f, f))
        if not b:
            return caption("No counties selected.")
        return ui.div(*[ui.span(names().get(f, f).replace(" County", ""), class_="stif-chip") for f in b],
                      ui.span(f"{len(b)} selected", class_="stif-caption ms-2"), class_="stif-chips")

    @render.ui
    def status():
        if fit_task.status() == "running":
            return ui.div(ui.span(class_="spinner-border spinner-border-sm me-2"), "Fitting rolling forecasts…",
                          class_="stif-caption")
        try:
            r = result()
        except Exception:
            return alert("Choose the specification at left and press **Run forecasts**. Nothing is fitted until "
                         "then.", "info")
        if "error" in r:
            return alert(r["error"], "warning")
        bt, yt = r["bt"], int(input.year())
        if yt + 1 < bt["first_forecast"]:
            return alert(f"Forecasts start in {bt['first_forecast']}. Choose {bt['first_forecast'] - 1} or later.")
        if yt + 1 > bt["last_forecast"]:
            return alert(f"The last forecast is for {bt['last_forecast']}. Choose {bt['last_forecast'] - 1} or "
                         "earlier.")
        return None

    # ---- charts -----------------------------------------------------------------------------------------------------
    def shown_model(v) -> str:
        m = input.show_model()
        return m if m in v["models"] else v["models"][0]

    @render_plotly
    def grid():
        v = view()
        b = [f for f in sorted(basket(), key=lambda f: names().get(f, f)) if f in set(v["pool"])]
        req(b)
        return figures.forecast_grid(v["bt"]["preds"], v["actual"], b, names(), shown_model(v), v["year_t"]), \
            CHART_CONFIG

    @render.ui
    def grid_note():
        v = view()
        b = [f for f in basket() if f in set(v["pool"])]
        missing = [f for f in basket() if f not in set(v["pool"])]
        out = [caption(f"Rolling one-year-ahead forecasts ({shown_model(v)}), each using only earlier years; the "
                       f"diamond is the {v['year_t'] + 1} forecast. Solid grey joins published years; dashed grey "
                       "bridges years that were suppressed or not published; dash-dot grey: naive last value.")]
        if len(b) > 12:
            out.append(caption(f"Showing the first 12 of {len(b)} selected counties."))
        if missing:
            out.append(caption(f"{len(missing)} selected counties are outside the training pool or have no data and "
                               "are not forecast."))
        return TagList(*out)

    @render_plotly
    def basket_plot():
        v = view()
        b = [f for f in sel_list() if f in set(v["pool"])]
        req(len(b) > 1)
        tot = fc.basket_total(v["bt"]["preds"], v["actual"], b)
        return figures.basket_fig(tot, v["models"], v["year_t"], f"{len(b)} selected counties: population-weighted "
                                  "total"), CHART_CONFIG

    def sel_list():
        return sorted(basket(), key=lambda f: names().get(f, f))

    @render.ui
    def basket_note():
        v = view()
        if len([f for f in sel_list() if f in set(v["pool"])]) < 2:
            return caption("Select two or more counties to see their population-weighted total.")
        return caption("Basket rate = summed cases over summed population; its forecast is the population-weighted "
                       "mean of the county forecasts, and its band adds the county bands (conservative).")

    @reactive.calc
    def summary_parts():
        v = view()
        f = input.county()
        req(f and f in set(v["pool"]))
        return fc.summary_table(v["bt"], v["actual"], f, v["year_t"], v["models"])

    @render.ui
    def table_title():
        v = view()
        f = input.county()
        req(f)
        return ui.markdown(f"**Model comparison: {names().get(f, f)}, {LABEL[v['spec'].target]}, data through "
                           f"{v['year_t']}**")

    @render.data_frame
    def summary():
        t, _, _ = summary_parts()
        return render.DataGrid(t, width="100%", height=f"{min(34 * (len(t) + 1) + 4, 900)}px")

    @render.ui
    def verdict():
        _, pick, reason = summary_parts()
        return alert(("Preferred model: " if pick else "") + reason, "success" if pick else "warning")

    @render.ui
    def coef_note():
        v = view()
        return caption(f"Standardized coefficients of the models trained through {v['year_t']} (they make the "
                       f"{v['year_t'] + 1} forecast). W· terms are neighbour lags; '×' terms are interactions; "
                       "'suppressed/missing' terms are missing-value indicators.")

    @render_plotly
    def coefs():
        v = view()
        c = v["bt"]["coefs"]
        c = c[c["year"] == v["year_t"] + 1]
        req(len(c))
        import plotly.graph_objects as go
        from plotly.subplots import make_subplots
        ms = [m for m in v["models"] if (c["model"] == m).any()]
        fig = make_subplots(rows=1, cols=len(ms), subplot_titles=ms, shared_yaxes=True)
        order = c.groupby("feature")["coef"].apply(lambda s: s.abs().max()).sort_values().index.tolist()
        for i, m in enumerate(ms):
            cm = c[c["model"] == m].set_index("feature").reindex(order)
            fig.add_trace(go.Bar(x=cm["coef"], y=order, orientation="h", showlegend=False,
                                 marker_color=np.where(cm["coef"] > 0, "#2a78d6", "#eb6834").tolist()), 1, i + 1)
        fig.update_layout(height=22 * len(order) + 90, margin=dict(l=10, r=10, t=40, b=10),
                          paper_bgcolor="rgba(0,0,0,0)")
        return fig, CHART_CONFIG

    @render.ui
    def spatial_note():
        v = view()
        mr, rr = v["moran"]
        out = [caption("Global Moran's I by year for log rates across the training pool (blue) and for the "
                       f"out-of-sample forecast errors of {v['models'][0]} (orange); outlined points have permutation "
                       "p < 0.05. Residual autocorrelation near zero means the model has absorbed the spatial "
                       "structure; neighbour lags are meant to do that.")]
        if len(mr):
            last = mr.iloc[-1]
            out.append(ui.div(metric(f"Moran's I, {int(last.year)}", f"{last.I:.3f}",
                                     help="log rates"), metric("Permutation p", f"{last.p_sim:.3f}"),
                              metric("Counties", f"{int(last.n)}")))
        return TagList(*out)

    @render_plotly
    def moran():
        v = view()
        mr, rr = v["moran"]
        return figures.moran_fig(mr, rr), CHART_CONFIG

    @render.ui
    def lisa_table():
        li = lisa_now()
        req(li is not None and len(li))
        cnt = li["cluster"].value_counts()
        rows = pd.DataFrame({"Cluster": cnt.index, "Counties": cnt.values})
        hh = li[li["cluster"] == "HH"]["fips"].map(names()).tolist()
        return TagList(ui.h6(f"Local Moran clusters, {int(input.year())} (colour the map by 'Local Moran cluster')",
                             class_="mt-3"), html_table(rows),
                       caption("Hot spots (HH): " + (", ".join(hh) if hh else "none") + "."))

    # ---- specification comparison -------------------------------------------------------------------------------------
    @ui.bind_task_button(button_id="ab_run")
    @reactive.extended_task
    async def ab_task(pool, sp, model, epoch):
        return await watchdog.run_in_job("Specification comparison", ctx.session_id,
                                         lambda: (fc.compare_specs(tuple(pool), sp, model), model, epoch))

    @reactive.effect
    @reactive.event(input.ab_run)
    def _ab():
        v = view()
        ab_task(v["pool"], v["spec"], input.ab_model(), run_epoch())

    @reactive.effect
    def _ab_done():
        if ab_task.status() == "success":
            tab, model, epoch = ab_task.result()
            with reactive.isolate():
                current = run_epoch()
            if epoch == current:                       # a comparison launched before a state switch is dropped
                ablation.set((tab, model))

    @render.ui
    def ab_out():
        a = ablation()
        if a is None:
            return caption("Run forecasts first, then press Compare. Uses the current specification as 'full'.")
        tab, m = a
        if tab.empty:
            return alert("No specification had enough data.", "warning")
        show = tab.copy()
        return TagList(html_table(show, digits=3),
                       caption(f"{m}; RMSE on the log scale over the same county-years. Skill > 0 beats the naive "
                               "last-value forecast."))

    @render_plotly
    def ab_bars():
        a = ablation()
        req(a is not None and not a[0].empty)
        return figures.bars(a[0], "RMSE (log)", "Specification", "Back-test RMSE by specification (lower is better)"), \
            CHART_CONFIG

    # ---- report ------------------------------------------------------------------------------------------------------
    def report_inputs():
        """The reactive inputs of a report, read in the session (the context itself is built in the worker thread)."""
        v = view()
        return v, input.county(), sel_list(), ablation()

    def make_ctx(v, county, basket, a):
        return pipeline.ml_context(v, v["year_t"], county, basket, ablation=a[0] if a else None,
                                   ablation_model=a[1] if a else None)

    # Downloads build in a worker thread as watched jobs (stif/watchdog.py), as on the STI Index tab.
    async def _build(label, fn, *args, **kwargs):
        try:
            return await watchdog.run_in_job(label, ctx.session_id, fn, *args, **kwargs)
        except Exception as exc:
            ui.notification_show(f"{watchdog.MESSAGE}. {label} failed: {type(exc).__name__}: {exc}", type="error",
                                 duration=None)
            raise

    @render.download_button(filename=lambda: f"stif_forecast_{state()}_{input.target()}_{input.year()}.pdf",
                            media_type="application/pdf")
    async def report():
        ins, sections, icfg, au, app_ = report_inputs(), list(input.sections() or ()), ctx.index_cfg(), \
            ctx.author(), input.appendix()
        pdf, rec = await _build("Forecast PDF report", lambda: pipeline.ml_pdf(make_ctx(*ins), sections, icfg,
                                                                                author=au, appendix=app_))
        ctx.log_changed.set(ctx.log_changed() + 1)
        ui.notification_show(f"Report archived under reports/ (configuration {rec['config_hash']})", duration=6)
        yield pdf

    @render.download_button(
        filename=lambda: f"stif_report_assets_forecast_{state()}_{input.target()}_{input.year()}.zip",
        media_type="application/zip")
    async def assets():
        ins, sections, icfg, au, app_ = report_inputs(), list(input.sections() or ()), ctx.index_cfg(), \
            ctx.author(), input.appendix()
        zbytes, _ = await _build("Forecast Report Assets", lambda: pipeline.ml_assets(make_ctx(*ins), sections, icfg,
                                                                                       author=au, appendix=app_))
        yield zbytes

    @render.download_button(filename=lambda: f"stif_code_forecast_{state()}_{input.target()}_{input.year()}.zip",
                            media_type="application/zip")
    async def code():
        ins, sections, icfg = report_inputs(), list(input.sections() or ()), ctx.index_cfg()
        langs = list(input.code_langs() or ("python", "r"))
        zbytes, _ = await _build("Forecast reproduction code",
                                 lambda: pipeline.ml_code(make_ctx(*ins), sections, icfg, langs))
        yield zbytes

    @render.download_button(filename="parquet_data.zip", media_type="application/zip")
    async def data_zip():
        yield await _build("parquet_data.zip", codegen.data_zip)

    @render.ui
    def report_note():
        try:
            view()
        except Exception:
            return alert("Run forecasts first; the report describes the finished run.", "info")
        return caption("Each report is also archived under reports/ with its JSON configuration record and listed in "
                       "the Report log tab.")


def default_basket(state: str) -> frozenset:
    e = data.ehe_fips(state)
    if e:
        return frozenset(e)
    return frozenset(largest(state, 1))


def largest(state: str, n: int) -> list[str]:
    p = data.population()
    p = p[(p["state"] == state) & (p["source"] == "atlas_total")]
    p = p[p["year"] == p["year"].max()].sort_values("population", ascending=False)
    return p["fips"].head(n).tolist()
