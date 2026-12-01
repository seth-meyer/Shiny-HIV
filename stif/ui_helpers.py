"""Small UI helpers shared by the tabs (HW5's caption / alert / metric idioms) and the page stylesheet.

# R: the equivalents are small functions returning bslib/htmltools tags.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from shiny import ui

STYLE_CSS = """
.stif-plotly { position: relative; min-height: 1px; }
.stif-plotly-message { padding: 1rem; text-align: center; color: var(--bs-danger); white-space: pre-wrap; }
.stif-caption { font-size: 0.85rem; color: var(--bs-secondary-color); margin: 0.3rem 0 0.6rem; }
.stif-caption p { margin-bottom: 0.3rem; }
.stif-help { font-size: 0.78rem; color: var(--bs-secondary-color); margin: -0.5rem 0 0.6rem; }
.stif-bubble { position: relative; font-size: 0.78rem; line-height: 1.35; background: #eef3fb; border: 1px solid #cde2fb;
               border-radius: 0.6rem; padding: 0.4rem 0.6rem; margin: -0.35rem 0 0.9rem; }
.stif-bubble::before { content: ""; position: absolute; top: -0.4rem; left: 1.1rem; width: 0.7rem; height: 0.7rem;
                       background: #eef3fb; border-left: 1px solid #cde2fb; border-top: 1px solid #cde2fb;
                       transform: rotate(45deg); }
.stif-small { font-size: 0.85rem; }
.stif-alert { padding: 0.55rem 0.85rem; margin-bottom: 0.6rem; }
.stif-alert p:last-child { margin-bottom: 0; }
.stif-metric { margin: 0.4rem 0.8rem 0.4rem 0; display: inline-block; min-width: 9rem; }
.stif-metric-label { font-size: 0.8rem; color: var(--bs-secondary-color); }
.stif-metric-value { font-size: 1.5rem; line-height: 1.15; font-variant-numeric: tabular-nums; }
.stif-table { font-size: 0.8rem; margin-bottom: 0.4rem; }
.stif-table td.num, .stif-table th.num { text-align: right; font-variant-numeric: tabular-nums; }
.stif-scroll { max-height: 26rem; overflow-y: auto; }
.stif-chips { display: flex; flex-wrap: wrap; gap: 0.25rem; margin: 0.25rem 0 0.5rem; }
.stif-chip { font-size: 0.75rem; padding: 0.05rem 0.45rem; border-radius: 0.8rem; background: #eef3fb;
             border: 1px solid #cde2fb; }
.stif-swatch { display: inline-block; width: 0.8rem; height: 0.8rem; border-radius: 2px; margin-right: 0.3rem;
               vertical-align: -0.1rem; }
.stif-legend span.item { margin-right: 0.9rem; font-size: 0.82rem; white-space: nowrap; }
.stif-eq { margin: 0.4rem 0 0.8rem; overflow-x: auto; }
.stif-eq img { max-width: 100%; }
.stif-math { max-width: 100%; }
.stif-methods h4 { margin-top: 1.4rem; }
.stif-methods { max-width: 62rem; }
html .stif-plotly.recalculating { opacity: 1; animation: stif-slow 0.2s ease 0.45s forwards; }
@keyframes stif-slow { to { opacity: 0.45; } }
.bslib-sidebar-layout > .sidebar { font-size: 0.9rem; }
"""


# Play button on year sliders: steps one year every 5 seconds and loops (Shiny's slider animation).
# R: sliderInput(..., animate = animationOptions(interval = 5000, loop = TRUE))
YEAR_PLAY = ui.AnimationOptions(interval=5000, loop=True)


def caption(*children):
    return ui.div(*children, class_="stif-caption")


def md_caption(text: str):
    return ui.div(ui.markdown(text), class_="stif-caption")


def alert(text: str, kind: str = "info"):
    return ui.div(ui.markdown(text), class_=f"alert alert-{kind} stif-alert", role="alert")


def metric(label: str, value: str, help: str | None = None):
    return ui.div(ui.div(label, class_="stif-metric-label", title=help),
                  ui.div(value, class_="stif-metric-value"), class_="stif-metric")


def fmt(v, digits: int = 1) -> str:
    if v is None or (isinstance(v, float) and not np.isfinite(v)):
        return "—"
    return f"{v:,.{digits}f}"


def html_table(df: pd.DataFrame, num_cols: tuple[str, ...] = (), digits: int = 2):
    def cell(col, v):
        if isinstance(v, (float, np.floating)):
            text = "—" if not np.isfinite(v) else f"{v:,.{digits}f}"
        else:
            text = "" if v is None else str(v)
        return ui.tags.td(text, class_="num" if (col in num_cols or isinstance(v, (int, float, np.number))) else None)

    return ui.tags.table(
        ui.tags.thead(ui.tags.tr(*[ui.tags.th(c) for c in df.columns])),
        ui.tags.tbody(*[ui.tags.tr(*[cell(c, v) for c, v in zip(df.columns, row)])
                        for row in df.itertuples(index=False)]),
        class_="table table-sm table-striped stif-table")


def swatch(color: str):
    return ui.span(class_="stif-swatch", style=f"background:{color}")
