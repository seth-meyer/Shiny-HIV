"""Interactive Plotly figures for the app (the PDF reports use pdf_figures.py).

Maps are `choroplethmap` traces on the tile-free "white-bg" style (no network), as in TDA-EHE and the EHE dashboard's
California map. Figures are plain go.Figure objects, testable without a Shiny session.

# R: plotly::plot_ly(type = "choroplethmap") / plot_ly(type = "scatter") with layout(map = list(style = "white-bg")).
"""
from __future__ import annotations

import functools
import math

import numpy as np
import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots

from . import data
from .config import (INK, LABEL, MODEL_COLORS, MUTED, NAIVE, REGION_COLORS, SEQ_BLUE, STATUS_COLOR, STATUS_LABEL,
                     SUPPRESSED_COLOR, UNASSIGNED_COLOR)

ACTUAL_INK = "#77756f"


def _scale(colors):
    return [[i / (len(colors) - 1), c] for i, c in enumerate(colors)]


def _rgba(hex_color: str, alpha: float) -> str:
    h = hex_color.lstrip("#")
    r, g, b = (int(h[i:i + 2], 16) for i in (0, 2, 4))
    return f"rgba({r},{g},{b},{alpha})"


# =====================================================================================================================
# Map framing
# =====================================================================================================================
@functools.lru_cache(maxsize=128)
def bounds(states: tuple[str, ...]) -> tuple[float, float, float, float]:
    xs, ys = [], []
    for f in data.counties_geojson(states)["features"]:
        g = f["geometry"]
        polys = g["coordinates"] if g["type"] == "MultiPolygon" else [g["coordinates"]]
        for poly in polys:
            ring = np.asarray(poly[0], dtype=float)
            if ring.ndim != 2 or ring[:, 0].max() > 0:          # skip parts across the antimeridian
                continue
            xs += [ring[:, 0].min(), ring[:, 0].max()]
            ys += [ring[:, 1].min(), ring[:, 1].max()]
    return min(xs), max(xs), min(ys), max(ys)


def view(states: tuple[str, ...], width: int = 720, height: int = 560) -> dict:
    """center and zoom that frame the given states in a web-Mercator map of the given pixel size."""
    x0, x1, y0, y1 = bounds(states)
    merc = lambda lat: math.log(math.tan(math.pi / 4 + math.radians(lat) / 2))
    dlon = math.radians(max(x1 - x0, 0.05))
    dy = max(merc(y1) - merc(y0), 0.001)
    z = math.log2(2 * math.pi * min(width / dlon, height / dy) / 512) - 0.12   # MapLibre: 512-px world at zoom 0
    cy = math.degrees(2 * math.atan(math.exp((merc(y0) + merc(y1)) / 2)) - math.pi / 2)
    return {"center": {"lon": (x0 + x1) / 2, "lat": cy}, "zoom": round(min(max(z, 1.0), 11.0), 2)}


def _map_layout(fig, state_or_states, height=560, uirevision=None, legend=True):
    states = (state_or_states,) if isinstance(state_or_states, str) else tuple(state_or_states)
    x0, x1, y0, y1 = bounds(states)
    fig.update_layout(map=dict(style="white-bg", **view(states, height=height)), height=height,
                      meta={"stif_map": {"fit": [x0, x1, y0, y1]}},      # zoom and pan limits (plotly_output, D-39)
                      margin=dict(l=0, r=0, t=6, b=0), paper_bgcolor="rgba(0,0,0,0)",
                      uirevision=uirevision or "|".join(states), showlegend=legend,
                      legend=dict(orientation="h", y=-0.02, x=0, font=dict(size=11)),
                      hoverlabel=dict(align="left"))
    return fig


def county_map(state: str, fips: list[str], z: pd.Series | None = None, *, hover: pd.Series | None = None,
               categories: pd.Series | None = None, colors: dict | None = None, labels: dict | None = None,
               selected=(), colorbar: str = "", zmax: float | None = None, height: int = 560,
               uirevision: str | None = None, colorscale=None, zmin: float | None = 0.0) -> go.Figure:
    """County choropleth for one state. Continuous (z) or categorical (categories + colors). Counties without a value
    are grey; selected counties get a thick dark outline. Clicks report the county FIPS as the point location."""
    gj = data.counties_geojson((state,))
    hover = hover if hover is not None else pd.Series(dtype=str)
    names = data.county_names(state)
    sel = set(selected)
    fig = go.Figure()

    def line(fl):
        return dict(width=[3 if f in sel else 0.6 for f in fl], color=["#111111" if f in sel else "white" for f in fl])

    def htext(fl):
        return [hover.get(f, f"<b>{names.get(f, f)}</b>") for f in fl]

    if categories is not None:
        cats = categories.reindex(fips)
        for cat, color in (colors or {}).items():
            fl = [f for f in fips if cats.get(f) == cat]
            if not fl:
                continue
            fig.add_trace(go.Choroplethmap(
                geojson=gj, locations=fl, z=[1] * len(fl), colorscale=[[0, color], [1, color]], showscale=False,
                name=(labels or {}).get(cat, str(cat)) + f" ({len(fl)})", showlegend=True,
                marker=dict(line=line(fl)), text=htext(fl), hoverinfo="text"))
        rest = [f for f in fips if pd.isna(cats.get(f)) or cats.get(f) not in (colors or {})]
    else:
        zz = z.reindex(fips) if z is not None else pd.Series(np.nan, index=fips)
        fl = [f for f in fips if pd.notna(zz.get(f))]
        if fl:
            vals = zz[fl].astype(float)
            fig.add_trace(go.Choroplethmap(
                geojson=gj, locations=fl, z=vals.to_numpy(), zmin=zmin if zmin is not None else float(vals.min()),
                zmax=zmax if zmax is not None else float(vals.quantile(0.95) or vals.max() or 1),
                colorscale=colorscale or _scale(SEQ_BLUE), marker=dict(line=line(fl)), text=htext(fl),
                hoverinfo="text", showlegend=False,
                colorbar=dict(title=dict(text=colorbar), thickness=12, len=0.6)))
        rest = [f for f in fips if f not in set(fl)]
    if rest:
        fig.add_trace(go.Choroplethmap(
            geojson=gj, locations=rest, z=[0] * len(rest), colorscale=[[0, SUPPRESSED_COLOR], [1, SUPPRESSED_COLOR]],
            showscale=False, marker=dict(line=line(rest)), text=htext(rest), hoverinfo="text", showlegend=False))
    return _map_layout(fig, state, height, uirevision, legend=categories is not None)


def states_map(values: pd.Series, title: str, hover: pd.Series | None = None, height: int = 520) -> go.Figure:
    """National map of state-level values (choroplethmap of state outlines)."""
    gj = data.states_geojson()
    st = [f["id"] for f in gj["features"]]
    v = values.reindex(st)
    ok = [s for s in st if pd.notna(v.get(s))]
    fig = go.Figure(go.Choroplethmap(
        geojson=gj, locations=ok, z=v[ok].to_numpy(dtype=float), colorscale=_scale(SEQ_BLUE),
        marker=dict(line=dict(width=0.6, color="white")),
        text=[hover.get(s, s) if hover is not None else s for s in ok], hoverinfo="text",
        colorbar=dict(title=dict(text=title), thickness=12, len=0.6)))
    fig.update_layout(map=dict(style="white-bg", center={"lon": -98.5, "lat": 39.5}, zoom=2.6), height=height,
                      margin=dict(l=0, r=0, t=6, b=0), paper_bgcolor="rgba(0,0,0,0)", uirevision="us",
                      # fits the lower 48 at 1:1; panning reaches Alaska and Hawaii (plotly_output, D-39)
                      meta={"stif_map": {"fit": [-124.8, -66.9, 24.4, 49.4], "pan": [-179.0, -66.9, 18.8, 71.5]}})
    return fig


# =====================================================================================================================
# Forecast charts
# =====================================================================================================================
def forecast_grid(preds: pd.DataFrame, actual: pd.DataFrame, fips: list[str], names: dict, model: str,
                  year_t: int, max_panels: int = 12) -> go.Figure:
    """Small multiples, one per selected county: actual, rolling forecasts of one model with the 95% band, naive.

    The actual line follows D-42: published years are dots joined by a solid line; a suppressed or unpublished year
    is a gap that a dashed segment bridges, dot to dot. A bound used in an include mode is a cross off the line.
    The naive forecast is dash-dot so it cannot be read as a bridge (same grey).
    """
    from .sti_index import gap_bridges
    fips = list(fips)[:max_panels]
    any_gap = False
    n = max(len(fips), 1)
    cols = min(3, n)
    rows = math.ceil(n / cols)
    fig = make_subplots(rows=rows, cols=cols, subplot_titles=[names.get(f, f) for f in fips],
                        vertical_spacing=0.12 / max(rows, 1) + 0.04, horizontal_spacing=0.06)
    color = MODEL_COLORS.get(model, "#2a78d6")
    for i, f in enumerate(fips):
        r, c = i // cols + 1, i % cols + 1
        p = preds[(preds["fips"] == f) & (preds["model"] == model) & (preds["year"] <= year_t + 1)].sort_values("year")
        nv = preds[(preds["fips"] == f) & (preds["model"] == NAIVE) & (preds["year"] <= year_t + 1)].sort_values("year")
        a = actual[(actual["fips"] == f) & (actual["year"] <= year_t + 1)].sort_values("year")
        show = i == 0
        fig.add_trace(go.Scatter(x=p["year"], y=p["hi"], mode="lines", line=dict(width=0), hoverinfo="skip",
                                 showlegend=False), r, c)
        fig.add_trace(go.Scatter(x=p["year"], y=p["lo"], mode="lines", line=dict(width=0), fill="tonexty",
                                 fillcolor=_rgba(color, 0.16), name="95% interval", showlegend=show,
                                 hoverinfo="skip"), r, c)
        fig.add_trace(go.Scatter(x=p["year"], y=p["pred"], mode="lines+markers", name=model, showlegend=show,
                                 line=dict(color=color, width=1.8, dash="dot"), marker=dict(size=5),
                                 hovertemplate=f"{model}: %{{y:,.1f}}<extra></extra>"), r, c)
        fig.add_trace(go.Scatter(x=nv["year"], y=nv["pred"], mode="lines", name=NAIVE, showlegend=show,
                                 line=dict(color=MUTED, width=1, dash="dashdot"),
                                 hovertemplate="Naive: %{y:,.1f}<extra></extra>"), r, c)
        ya = a.set_index("year")["rate"]
        yrs = np.arange(int(ya.index.min()), int(ya.index.max()) + 1) if len(ya) else np.array([], dtype=int)
        yv, bx, by, _ = gap_bridges(yrs, ya.reindex(yrs), positive=False)
        fig.add_trace(go.Scatter(x=yrs, y=yv, mode="lines+markers", name="Actual (published)", legendgroup="actual",
                                 showlegend=show, connectgaps=False, line=dict(color=ACTUAL_INK, width=2),
                                 marker=dict(size=6, color=ACTUAL_INK),
                                 hovertemplate="Actual: %{y:,.1f}<extra></extra>"), r, c)
        if bx:
            any_gap = True
            fig.add_trace(go.Scatter(x=bx, y=by, mode="lines", legendgroup="actual", showlegend=False,
                                     hoverinfo="skip", line=dict(color=ACTUAL_INK, width=1.6, dash="dash")), r, c)
        b = a[a["is_bound"]]
        if len(b):
            fig.add_trace(go.Scatter(x=b["year"], y=b["rate_used"], mode="markers", name="Suppressed (bound used)",
                                     showlegend=show, marker=dict(symbol="x", size=7, color=STATUS_COLOR["suppressed"]),
                                     hovertemplate="Bound: %{y:,.2f}<extra></extra>"), r, c)
        nx = p[p["year"] == year_t + 1]
        if len(nx):
            fig.add_trace(go.Scatter(x=nx["year"], y=nx["pred"], mode="markers", showlegend=False,
                                     marker=dict(symbol="diamond", size=11, color=color,
                                                 line=dict(color="white", width=1.5)),
                                     error_y=dict(type="data", symmetric=False, array=nx["hi"] - nx["pred"],
                                                  arrayminus=nx["pred"] - nx["lo"], color=color, thickness=1.5),
                                     hoverinfo="skip"), r, c)
    if any_gap:
        fig.add_trace(_key_trace("Not published (bridged)", "dash", color=ACTUAL_INK), 1, 1)
    fig.update_yaxes(rangemode="tozero")
    fig.update_xaxes(dtick=4)
    height, top = 250 * rows + 110, 80             # the legend sits in the top margin, above the county titles
    fig.update_layout(height=height, margin=dict(l=10, r=10, t=top, b=10), hovermode="x unified",
                      legend=dict(orientation="h", yanchor="bottom", y=1 + 24 / (height - top - 10), x=0,
                                  font=dict(size=11)),
                      paper_bgcolor="rgba(0,0,0,0)")
    fig.update_annotations(font_size=12)
    return fig


def basket_fig(total: pd.DataFrame, models: list[str], year_t: int, title: str) -> go.Figure:
    fig = go.Figure()
    for m in models:
        d = total[(total["model"] == m) & (total["year"] <= year_t + 1)].sort_values("year")
        c = MODEL_COLORS.get(m, "#2a78d6")
        fig.add_trace(go.Scatter(x=d["year"], y=d["hi"], mode="lines", line=dict(width=0), hoverinfo="skip",
                                 showlegend=False))
        fig.add_trace(go.Scatter(x=d["year"], y=d["lo"], mode="lines", line=dict(width=0), fill="tonexty",
                                 fillcolor=_rgba(c, 0.12), hoverinfo="skip", showlegend=False))
        fig.add_trace(go.Scatter(x=d["year"], y=d["pred"], mode="lines+markers", name=m,
                                 line=dict(color=c, dash="dot")))
    a = total.drop_duplicates("year").sort_values("year")
    a = a[a["year"] <= year_t + 1]
    fig.add_trace(go.Scatter(x=a["year"], y=a["actual"], mode="lines+markers", name="Actual",
                             line=dict(color=ACTUAL_INK, width=2.2)))
    fig.update_layout(title=dict(text=title, font=dict(size=14)), height=360, yaxis=dict(rangemode="tozero",
                      title="Rate per 100,000"), margin=dict(l=10, r=10, t=50, b=10), hovermode="x unified",
                      legend=dict(orientation="h", y=-0.15), paper_bgcolor="rgba(0,0,0,0)")
    return fig


def moran_fig(rates: pd.DataFrame, resid: pd.DataFrame | None) -> go.Figure:
    fig = go.Figure()
    for d, name, color, sym in ((rates, "Log rates", "#2a78d6", "circle"),
                                (resid, "Forecast errors (out of sample)", "#eb6834", "square")):
        if d is None or not len(d):
            continue
        sig = np.where(d["p_sim"] < 0.05, "p < 0.05", "n.s.")
        fig.add_trace(go.Scatter(x=d["year"], y=d["I"], mode="lines+markers", name=name,
                                 line=dict(color=color), marker=dict(symbol=sym, size=8,
                                 line=dict(width=2, color=np.where(d["p_sim"] < 0.05, "#111111", color).tolist())),
                                 customdata=np.column_stack([d["p_sim"], d["n"], sig]),
                                 hovertemplate="%{x}: I = %{y:.3f}<br>p = %{customdata[0]:.3f} (%{customdata[2]}), "
                                               "n = %{customdata[1]}<extra>" + name + "</extra>"))
    fig.add_hline(y=0, line_color=MUTED, line_dash="dot")
    fig.update_layout(height=320, yaxis_title="Global Moran's I", margin=dict(l=10, r=10, t=20, b=10),
                      legend=dict(orientation="h", y=-0.2), paper_bgcolor="rgba(0,0,0,0)")
    return fig


def moran_groups_fig(df: pd.DataFrame, labels: dict[str, str], year: int | None = None) -> go.Figure:
    """Global Moran's I by year, one line per group (the state in blue, or each region in its colour); a point with
    permutation p < 0.05 is outlined in black; the selected year is marked (Population Dashboard, D-47)."""
    fig = go.Figure()
    for g, d in df.groupby("group", sort=False):
        col = REGION_COLORS.get(g, "#2a78d6")
        d = d.sort_values("year")
        sig = np.where(d["p_sim"] < 0.05, "p < 0.05", "n.s.")
        fig.add_trace(go.Scatter(
            x=d["year"], y=d["I"], mode="lines+markers", name=labels.get(g, g), line=dict(color=col, width=1.8),
            marker=dict(size=8, color=col, line=dict(width=2, color=np.where(d["p_sim"] < 0.05, "#111111",
                                                                              col).tolist())),
            customdata=np.column_stack([d["p_sim"], d["n"], sig, d["z_norm"]]),
            hovertemplate=("%{x}: I = %{y:.3f}<br>permutation p = %{customdata[0]:.3f} (%{customdata[2]}); "
                           "z = %{customdata[3]:.2f}<br>%{customdata[1]} counties<extra>" + labels.get(g, g)
                           + "</extra>")))
    fig.add_hline(y=0, line_color=MUTED, line_dash="dot")
    if year is not None:
        fig.add_vline(x=year, line_color="#c3c2b7", line_width=1)
    fig.update_layout(height=340, yaxis_title="Global Moran's I", margin=dict(l=10, r=10, t=20, b=10),
                      legend=dict(orientation="h", y=-0.2), paper_bgcolor="rgba(0,0,0,0)")
    return fig


def bars(df: pd.DataFrame, x: str, y: str, title: str, color: str = "#2a78d6", height: int = 300) -> go.Figure:
    fig = go.Figure(go.Bar(x=df[x], y=df[y], marker_color=color, orientation="h",
                           text=[f"{v:.3f}" for v in df[x]], textposition="outside"))
    fig.update_layout(title=dict(text=title, font=dict(size=13)), height=height, margin=dict(l=10, r=40, t=40, b=10),
                      yaxis=dict(autorange="reversed"), paper_bgcolor="rgba(0,0,0,0)")
    return fig


# =====================================================================================================================
# STI index charts
# =====================================================================================================================
def _log_ticks(lo: float, hi: float) -> list[float]:
    """Readable ticks for a log axis spanning less than a decade or two (Plotly's default labels every minor digit)."""
    coarse = [0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50, 100]
    mid = coarse + [0.03, 0.3, 0.7, 1.5, 3, 7, 15, 30, 70]
    fine = mid + [0.15, 0.25, 0.4, 0.6, 0.8, 0.9, 1.1, 1.2, 1.3, 1.4]
    for cand in (coarse, mid, fine):
        t = sorted(x for x in cand if lo * 0.97 <= x <= hi * 1.03)
        if len(t) >= 3:
            return t
    return sorted(x for x in fine if lo * 0.97 <= x <= hi * 1.03) or [1]


def _key_trace(name: str, dash: str, symbol: str | None = None, color: str = MUTED) -> go.Scatter:
    """A legend-only entry (no data) explaining a line style."""
    return go.Scatter(x=[None], y=[None], mode="lines+markers" if symbol else "lines", name=name,
                      line=dict(color=color, width=1.6, dash=dash), hoverinfo="skip",
                      marker=dict(symbol=symbol or "circle", size=7, color=color) if symbol else None)


def trends_fig(ri: pd.DataFrame, cfg, bands: pd.DataFrame | None = None) -> go.Figure:
    """Regional indexes on a log axis (D-34, D-42). Reported years are solid dots joined by a solid line in the
    region's colour; a year with no index, or an index of 0 (not drawable on a log axis), is a gap that a dashed
    segment in the same colour bridges, dot to dot, instead of a drop or a jump. 2024 STI forecasts are hollow
    circles reached by a dotted segment, with the forecast model's 95% band (sti_forecast.bands, D-45) as an error
    bar; the regions' 2024 points are nudged apart so the bands do not overlap. Panels name regions with nothing to
    draw."""
    from .sti_index import gap_bridges, no_index_regions
    nudge = {r: 0.16 * (k - (len(cfg.regions) - 1) / 2) for k, r in enumerate(cfg.regions)}
    measures = ["chlamydia", "gonorrhea", "syphilis", "hiv_diagnoses", "hiv_prevalence"]
    fig = make_subplots(rows=2, cols=3, subplot_titles=[LABEL[m] for m in measures], horizontal_spacing=0.07,
                        vertical_spacing=0.14)
    ri = ri[ri["year"] >= 2008]
    last = int(ri["year"].max()) if len(ri) else 2024
    years = np.arange(2008, last + 1)
    any_gap = any_est = False
    for i, m in enumerate(measures):
        r, c = i // 3 + 1, i % 3 + 1
        for reg in cfg.regions:
            g = ri[(ri["disease"] == m) & (ri["region"] == reg)].set_index("year").reindex(years)
            if not (g["w_bar"] > 0).any():
                continue
            est = g["is_estimate"].fillna(False).astype(bool).to_numpy()
            w = g["w_bar"].to_numpy(dtype=float)
            yv, bx, by, gaps = gap_bridges(years, np.where(est, np.nan, w))      # reported years only
            col = REGION_COLORS[reg]
            label = cfg.region_label(reg)
            cd = np.column_stack([g["n_obs"].fillna(0).astype(int), g["n_counties"].fillna(0).astype(int)])
            fig.add_trace(go.Scatter(
                x=years, y=yv, mode="lines+markers", name=label, legendgroup=reg,
                showlegend=i == 0, connectgaps=False, line=dict(color=col, width=1.8),
                marker=dict(size=6, color=col), customdata=cd,
                hovertemplate=(f"{label} %{{x}}: %{{y:.2f}}<br>%{{customdata[0]}} of "
                               "%{customdata[1]} counties observed<extra></extra>")), r, c)
            if bx:
                any_gap = True
                fig.add_trace(go.Scatter(
                    x=bx, y=by, mode="lines", legendgroup=reg, showlegend=False, hoverinfo="skip",
                    line=dict(color=col, width=1.4, dash="dash")), r, c)
            e = np.flatnonzero(est & np.isfinite(w) & (w > 0))
            if len(e):
                any_est = True
                prev = np.flatnonzero(np.isfinite(yv[:e.min()]))
                seg = ([prev[-1]] if len(prev) else []) + list(e)
                xe = years[e] + nudge.get(reg, 0.0)
                xs = np.concatenate([years[seg][:-len(e)], xe]) if len(seg) > len(e) else xe
                fig.add_trace(go.Scatter(
                    x=xs, y=w[seg], mode="lines", legendgroup=reg, showlegend=False, hoverinfo="skip",
                    line=dict(color=col, width=1.4, dash="dot")), r, c)
                q = (bands[(bands["region"] == reg) & (bands["disease"] == m)] if bands is not None and len(bands)
                     else pd.DataFrame())
                lo = float(q["lo"].iat[0]) if len(q) else np.nan
                hi = float(q["hi"].iat[0]) if len(q) else np.nan
                band = np.isfinite(lo) and np.isfinite(hi)
                lo_d = max(lo, w[e][0] * 0.02) if band else np.nan          # a bound at 0 cannot sit on a log axis
                mdl = (f" ({q['model'].iat[0]})" if len(q) and q["model"].iat[0] else "")
                fig.add_trace(go.Scatter(
                    x=xe, y=w[e], mode="markers", legendgroup=reg, showlegend=False,
                    marker=dict(size=8, symbol="circle-open", color=col, line=dict(width=1.5)),
                    error_y=(dict(type="data", symmetric=False, array=[hi - w[e][0]], arrayminus=[w[e][0] - lo_d],
                                  color=col, thickness=1.3, width=3) if band else None),
                    hovertemplate=(f"{label} 2024 forecast{mdl}: %{{y:.2f}}"
                                   + (f"<br>95% band {lo:.2f}-{hi:.2f}" if band else "") + "<extra></extra>")), r, c)
        fig.add_hline(y=1, line_color="#c3c2b7", line_width=1, row=r, col=c)
        fig.add_vrect(x0=2019.6, x1=2020.4, fillcolor="#e1e0d9", opacity=0.6, line_width=0, row=r, col=c)
        v = ri.loc[ri["disease"] == m, "w_bar"]
        v = v[v > 0]
        if len(v):
            t = _log_ticks(float(v.min()), float(v.max()))
            # The axis follows the trend (at most 1.35 times beyond it); a 2024 band cut by it ends in an arrowhead
            # (zoom out to see all of it), as in the PDF.
            q = (bands[(bands["disease"] == m) & np.isfinite(bands["lo"]) & np.isfinite(bands["hi"])]
                 if bands is not None and len(bands) else pd.DataFrame(columns=["region", "lo", "hi"]))
            ylo = max(min(float(v.min()), float(q["lo"].min()) if len(q) else np.inf), float(v.min()) / 1.35) / 1.04
            yhi = min(max(float(v.max()), float(q["hi"].max()) if len(q) else 0.0), float(v.max()) * 1.35) * 1.04
            fig.update_yaxes(type="log", tickvals=t, ticktext=[f"{x:g}" for x in t],
                             range=[math.log10(ylo), math.log10(yhi)], row=r, col=c)
            for _, b_ in q.iterrows():
                for cut, yv, sym in ((b_["hi"] > yhi, yhi, "triangle-up"), (b_["lo"] < ylo, ylo, "triangle-down")):
                    if cut:
                        fig.add_trace(go.Scatter(x=[2024 + nudge.get(b_["region"], 0.0)], y=[yv], mode="markers",
                                                 showlegend=False, hoverinfo="skip", cliponaxis=False,
                                                 marker=dict(symbol=sym, size=7,
                                                             color=REGION_COLORS[b_["region"]])), r, c)
        none = no_index_regions(ri, cfg, m)
        if none:
            fig.add_annotation(text="No index: " + ", ".join(cfg.region_label(x) for x in none), x=0.02, y=0.03,
                               xref="x domain", yref="y domain", xanchor="left", yanchor="bottom", showarrow=False,
                               font=dict(size=10, color=MUTED), row=r, col=c)
    if any_gap:
        fig.add_trace(_key_trace("Missing years (bridged)", "dash"), 1, 1)
    if any_est:
        fig.add_trace(_key_trace("2024 STI forecast" + (" (95% band)" if bands is not None and len(bands) else ""),
                                 "dot", "circle-open"), 1, 1)
    fig.update_yaxes(type="log")
    fig.update_layout(height=560, margin=dict(l=10, r=10, t=40, b=10), legend=dict(x=0.72, y=0.2),
                      paper_bgcolor="rgba(0,0,0,0)")
    return fig


def coef_fig(res: dict) -> go.Figure:
    """Slopes by region (always R1 to R4, top to bottom); a design with no estimate is an empty grey circle at 0."""
    cfg = res["cfg"]
    m = res["results"][res["results"]["sample"] == res["main_sample"]].merge(
        res["robustness"][["hiv", "sti", "region", "loo_min", "loo_max"]], on=["hiv", "sti", "region"], how="left")
    miss = res.get("missing")
    why = {} if miss is None else {(a, b, c): d for a, b, c, d in miss[["hiv", "sti", "region", "reason"]].itertuples(
        index=False)}
    stis = ["chlamydia", "gonorrhea", "syphilis"]
    fig = make_subplots(rows=2, cols=3, subplot_titles=[LABEL[s] for s in stis] + [""] * 3, shared_yaxes=True,
                        horizontal_spacing=0.05, vertical_spacing=0.1)
    regions = list(cfg.regions)
    labels = [cfg.region_label(r) for r in regions]
    for i, hiv in enumerate(("hiv_diagnoses", "hiv_prevalence")):
        for k, sti in enumerate(stis):
            d = m[(m["hiv"] == hiv) & (m["sti"] == sti)]
            for reg in regions:
                q = d[d["region"] == reg]
                y = cfg.region_label(reg)
                if q.empty or pd.isna(q["slope"].iat[0]):
                    fig.add_trace(go.Scatter(
                        x=[0], y=[y], mode="markers", showlegend=False,
                        marker=dict(symbol="circle-open", size=11, color=MUTED, line=dict(width=1.5)),
                        hovertemplate=(f"{y}, {LABEL[hiv]} on {LABEL[sti]}<br>no estimate: "
                                       f"{why.get((hiv, sti, reg), 'not estimable')}<extra></extra>")), i + 1, k + 1)
                    continue
                q = q.iloc[0]
                col = REGION_COLORS[reg]
                if pd.notna(q.loo_min):
                    fig.add_trace(go.Scatter(x=[q.loo_min, q.loo_max], y=[y, y], mode="lines", showlegend=False,
                                             line=dict(color=_rgba(col, 0.25), width=9), hoverinfo="skip"),
                                  i + 1, k + 1)
                lo = q.ci_l if np.isfinite(q.ci_l) else None
                hi = q.ci_u if np.isfinite(q.ci_u) else None
                ci_txt = f"[{q.ci_l:.2f}, {q.ci_u:.2f}]" if lo is not None and hi is not None else "(no cluster CI)"
                fig.add_trace(go.Scatter(
                    x=[q.slope], y=[y], mode="markers", showlegend=False, marker=dict(color=col, size=9),
                    error_x=dict(type="data", symmetric=False, array=[(hi - q.slope) if hi is not None else 0],
                                 arrayminus=[(q.slope - lo) if lo is not None else 0], color=col, thickness=1.5),
                    hovertemplate=(f"{y}, {LABEL[hiv]} on {LABEL[sti]}<br>slope {q.slope:.2f} {ci_txt}"
                                   f"<br>partial R² {q.r2_partial:.2f}, {int(q.counties)} counties<extra></extra>")),
                    i + 1, k + 1)
            fig.add_vline(x=0, line_color=MUTED, line_width=1, row=i + 1, col=k + 1)
    fig.update_yaxes(categoryorder="array", categoryarray=labels, autorange="reversed")
    fig.update_layout(height=560, margin=dict(l=10, r=10, t=40, b=10), paper_bgcolor="rgba(0,0,0,0)",
                      annotations=list(fig.layout.annotations) + [
                          dict(text="HIV diagnoses", x=1.0, y=0.78, xref="paper", yref="paper", textangle=90,
                               showarrow=False, font=dict(size=12)),
                          dict(text="HIV prevalence", x=1.0, y=0.22, xref="paper", yref="paper", textangle=90,
                               showarrow=False, font=dict(size=12))])
    return fig


def scatter_fig(res: dict, hiv: str, years: tuple[int, int] | None = None) -> go.Figure:
    """County-years behind each slope (the PDF's county scatter): rows chlamydia, gonorrhea, syphilis; one column per
    region with data, R1 first. Both axes are differences from the region's mean that year (population-weighted in a
    weighted run, where point size shows the county's weight), so the black line through the origin is the regression
    slope exactly. Hollow points: 2024 (STI value forecast).

    `years` (first, last) shows only those years' points (the Regressions tab's year slider, to cut visual noise).
    Each point is demeaned within its own region-year, so a point does not move when other years are hidden; the
    line stays the slope estimated on the full sample, and the panel says so when years are hidden."""
    from .sti_index import main_slope, scatter_points, scatter_regions
    cfg = res["cfg"]
    stis = ["chlamydia", "gonorrhea", "syphilis"]
    regions = scatter_regions(res, hiv)
    if not regions:
        fig = go.Figure()
        fig.add_annotation(text=f"No region has county-years with both {LABEL[hiv]} and an STI index.",
                           showarrow=False, x=0.5, y=0.5, xref="paper", yref="paper")
        fig.update_layout(height=160, xaxis_visible=False, yaxis_visible=False, paper_bgcolor="rgba(0,0,0,0)")
        return fig
    fig = make_subplots(rows=3, cols=len(regions), column_titles=[cfg.region_label(r) for r in regions],
                        row_titles=[LABEL[s] for s in stis], horizontal_spacing=0.06, vertical_spacing=0.07)
    for k, sti in enumerate(stis):
        for c, reg in enumerate(regions):
            d = scatter_points(res, hiv, sti, reg)
            if years is not None and len(d):
                d = d[d["year"].between(int(years[0]), int(years[1]))]
            col = REGION_COLORS[reg]
            if d.empty:
                fig.add_annotation(text="no county-years", x=0.5, y=0.5, xref="x domain", yref="y domain",
                                   showarrow=False, font=dict(color=MUTED), row=k + 1, col=c + 1)
                continue
            for est, sym in ((False, "circle"), (True, "circle-open")):
                q = d[(d["year"] == 2024) == est]
                if q.empty:
                    continue
                size = (4 + 12 * np.sqrt(q["w"] / d["w"].max())) if cfg.weighted else (6 if est else 5)
                imp = q["imputed"].astype(bool).to_numpy() if "imputed" in q else np.zeros(len(q), bool)
                fig.add_trace(go.Scatter(
                    x=q["x"], y=q["y"], mode="markers", showlegend=False,
                    marker=dict(symbol=sym, size=size, color=_rgba(col, 0.9 if est else 0.5),
                                line=dict(width=np.where(imp, 1.5, 1 if est else 0).tolist(),
                                          color=np.where(imp, INK, col).tolist())),   # dark ring (D-44)
                    customdata=np.column_stack([q["county"], q["year"],
                                                np.where(imp, " (HIV suppressed: mean imputed value)", "")]),
                    hovertemplate=("%{customdata[0]}, %{customdata[1]}" + (" (STI forecast)" if est else "")
                                   + "%{customdata[2]}<br>STI %{x:+.2f}, HIV %{y:+.2f} vs region-year mean"
                                     "<extra></extra>")),
                    k + 1, c + 1)
            s = main_slope(res, hiv, sti, reg)
            if np.isfinite(s):
                xs = np.array([d["x"].min(), d["x"].max()])
                fig.add_trace(go.Scatter(x=xs, y=s * xs, mode="lines", showlegend=False, hoverinfo="skip",
                                         line=dict(color=INK, width=1.2)), k + 1, c + 1)
                fig.add_annotation(text=f"slope {s:.2f}" + (" (all years)" if years is not None else ""),
                                   x=0.03, y=0.97, xref="x domain", yref="y domain",
                                   xanchor="left", yanchor="top", showarrow=False, font=dict(size=11, color=MUTED),
                                   row=k + 1, col=c + 1)
    fig.update_xaxes(zeroline=True, zerolinecolor="#e1e0d9")
    fig.update_yaxes(zeroline=True, zerolinecolor="#e1e0d9")
    fig.update_layout(height=760, margin=dict(l=70, r=30, t=40, b=50), paper_bgcolor="rgba(0,0,0,0)")
    fig.add_annotation(text="STI index, difference from the region's mean that year", x=0.5, y=-0.06,
                       xref="paper", yref="paper", showarrow=False, font=dict(size=12))
    fig.add_annotation(text=f"{LABEL[hiv]} index, difference from the region's mean that year", x=0, y=0.5,
                       xref="paper", yref="paper", xanchor="right", xshift=-42, textangle=-90,
                       showarrow=False, font=dict(size=12))
    return fig


def pooled_scatter_fig(pres: dict, hiv: str) -> go.Figure:
    """Pooled OLS by region (D-53/D-54): county-years of each estimate on the index scale (not demeaned), rows
    gonorrhea, chlamydia, P&S syphilis (the pooled tables' order), one column per region with an estimate, and the
    pooled fit α + βx. Hollow points: 2024 (STI forecast); dark rings: imputed HIV values (D-44); point size: the
    county's weight in a weighted run.
    # R: ggplot(pts, aes(x, y)) + geom_point() + geom_abline(aes(intercept = alpha, slope = beta)) +
    #    facet_grid(sti ~ region, scales = "free")"""
    from .pooled_ols import STI_ORDER, STI_SHORT_LABEL, figure_regions, line
    cfg = pres["index_cfg"]
    regions = figure_regions(pres, hiv)
    if not regions:
        fig = go.Figure()
        fig.add_annotation(text=f"No pooled estimate for {LABEL[hiv]} in this window.", showarrow=False,
                           x=0.5, y=0.5, xref="paper", yref="paper")
        fig.update_layout(height=160, xaxis_visible=False, yaxis_visible=False, paper_bgcolor="rgba(0,0,0,0)")
        return fig
    P = pres["points"]
    fig = make_subplots(rows=3, cols=len(regions), column_titles=[cfg.region_label(r) for r in regions],
                        row_titles=[STI_SHORT_LABEL[s] for s in STI_ORDER], horizontal_spacing=0.06,
                        vertical_spacing=0.07)
    for k, sti in enumerate(STI_ORDER):
        for c, reg in enumerate(regions):
            d = P[(P["hiv"] == hiv) & (P["sti"] == sti) & (P["region"] == reg)]
            col = REGION_COLORS[reg]
            if d.empty:
                fig.add_annotation(text="no estimate", x=0.5, y=0.5, xref="x domain", yref="y domain",
                                   showarrow=False, font=dict(color=MUTED), row=k + 1, col=c + 1)
                continue
            for est, sym in ((False, "circle"), (True, "circle-open")):
                q = d[(d["year"] == 2024) == est]
                if q.empty:
                    continue
                size = (4 + 12 * np.sqrt(q["w"] / d["w"].max())) if cfg.weighted else (6 if est else 5)
                imp = q["imputed"].astype(bool).to_numpy()
                fig.add_trace(go.Scatter(
                    x=q["x"], y=q["y"], mode="markers", showlegend=False,
                    marker=dict(symbol=sym, size=size, color=_rgba(col, 0.9 if est else 0.5),
                                line=dict(width=np.where(imp, 1.5, 1 if est else 0).tolist(),
                                          color=np.where(imp, INK, col).tolist())),
                    customdata=np.column_stack([q["county"], q["year"],
                                                np.where(imp, " (HIV suppressed: mean imputed value)", "")]),
                    hovertemplate=("%{customdata[0]}, %{customdata[1]}" + (" (STI forecast)" if est else "")
                                   + "%{customdata[2]}<br>STI index %{x:.2f}, HIV index %{y:.2f}<extra></extra>")),
                    k + 1, c + 1)
            ln = line(pres, hiv, sti, reg)
            if ln is not None:
                xs = np.array([d["x"].min(), d["x"].max()])
                fig.add_trace(go.Scatter(x=xs, y=ln["alpha"] + ln["beta"] * xs, mode="lines", showlegend=False,
                                         hoverinfo="skip", line=dict(color=INK, width=1.2)), k + 1, c + 1)
                se = f" ({ln['se']:.2f})" if np.isfinite(ln["se"]) else ""
                fig.add_annotation(text=f"β {ln['beta']:.2f}{se}, n {ln['n']}", x=0.03, y=0.97, xref="x domain",
                                   yref="y domain", xanchor="left", yanchor="top", showarrow=False,
                                   font=dict(size=11, color=MUTED), row=k + 1, col=c + 1)
    a, b = pres["cfg"].years
    fig.update_layout(height=760, margin=dict(l=70, r=30, t=40, b=50), paper_bgcolor="rgba(0,0,0,0)")
    fig.add_annotation(text=f"STI index (region base = 1), county-years {a}-{b}", x=0.5, y=-0.06, xref="paper",
                       yref="paper", showarrow=False, font=dict(size=12))
    fig.add_annotation(text=f"{LABEL[hiv]} index (region base = 1)", x=0, y=0.5, xref="paper", yref="paper",
                       xanchor="right", xshift=-42, textangle=-90, showarrow=False, font=dict(size=12))
    return fig


def predictive_fig(pc: pd.DataFrame, cfg) -> go.Figure:
    """Skill by design, read top down R1 to R4 (each: diagnoses then prevalence, on chlamydia, gonorrhea, syphilis).
    The bar joining a design's two skills is in its region's colour; hollow dot unweighted, filled dot weighted; an
    empty grey circle at 0 marks a design with no estimate."""
    from .sti_index import performance_rows
    p = performance_rows(pc, cfg)
    p["label"] = [f"{cfg.region_label(r)} · {LABEL[h]} ~ {LABEL[s]}" for r, h, s in zip(p["region"], p["hiv"], p["sti"])]
    u, w = p["unweighted"], p["population-weighted"]
    fig = go.Figure()
    for reg in cfg.regions:
        q = p[(p["region"] == reg) & u.notna() & w.notna()]
        bx, by = [], []
        for lab, a, b in zip(q["label"], q["unweighted"], q["population-weighted"]):
            bx += [a, b, None]
            by += [lab, lab, None]
        if bx:
            fig.add_trace(go.Scatter(x=bx, y=by, mode="lines", showlegend=False, hoverinfo="skip",
                                     line=dict(color=_rgba(REGION_COLORS[reg], 0.55), width=5)))
    cols = [REGION_COLORS[r] for r in p["region"]]
    fig.add_trace(go.Scatter(x=u, y=p["label"], mode="markers", showlegend=False,
                             marker=dict(symbol="circle-open", size=9, color=cols, line=dict(width=2)),
                             hovertemplate="%{y}<br>unweighted skill %{x:.3f}<extra></extra>"))
    fig.add_trace(go.Scatter(x=w, y=p["label"], mode="markers", showlegend=False,
                             marker=dict(symbol="circle", size=9, color=cols),
                             hovertemplate="%{y}<br>weighted skill %{x:.3f}<extra></extra>"))
    for name, sym in (("unweighted", "circle-open"), ("population-weighted", "circle")):   # legend: shape only
        fig.add_trace(go.Scatter(x=[None], y=[None], mode="markers", name=name,
                                 marker=dict(symbol=sym, size=9, color=MUTED, line=dict(width=2))))
    none = p[u.isna() & w.isna()]
    if len(none):
        fig.add_trace(go.Scatter(x=[0] * len(none), y=none["label"], mode="markers", name="no estimate",
                                 marker=dict(symbol="circle-open", size=10, color=MUTED, line=dict(width=1.5)),
                                 hovertemplate="%{y}<br>no estimate<extra></extra>"))
    for k in range(1, len(cfg.regions)):                      # a thin rule between regions
        fig.add_hline(y=6 * k - 0.5, line_color="#e1e0d9", line_width=1)
    fig.add_vline(x=0, line_color=MUTED)
    fig.update_layout(height=24 * len(p) + 100, xaxis_title="Skill vs persistence (1 - RMSE ratio)",
                      margin=dict(l=10, r=10, t=20, b=10), legend=dict(orientation="h", y=1.04),
                      yaxis=dict(autorange="reversed", categoryorder="array", categoryarray=list(p["label"])),
                      paper_bgcolor="rgba(0,0,0,0)")
    return fig


def status_shares_fig(shares: pd.DataFrame, title: str) -> go.Figure:
    fig = go.Figure()
    for s in shares.columns:
        fig.add_trace(go.Bar(x=shares.index, y=shares[s], name=STATUS_LABEL.get(s, s),
                             marker_color=STATUS_COLOR.get(s, "#ccc")))
    fig.update_layout(barmode="stack", height=320, yaxis=dict(tickformat=".0%", title="Share of county-years"),
                      title=dict(text=title, font=dict(size=13)), margin=dict(l=10, r=10, t=40, b=10),
                      legend=dict(orientation="h", y=-0.2), paper_bgcolor="rgba(0,0,0,0)")
    return fig


def population_trend_fig(pop: pd.DataFrame, title: str) -> go.Figure:
    labels = {"atlas_total": "AtlasPlus-implied, total", "atlas_13plus": "AtlasPlus-implied, aged 13+",
              "census2020": "2020 Census", "acs5": "ACS 5-year"}
    colors = {"atlas_total": "#2a78d6", "atlas_13plus": "#1baf7a", "census2020": "#eb6834", "acs5": "#aa3377"}
    fig = go.Figure()
    for src, g in pop.groupby("source"):
        g = g.sort_values("year")
        fig.add_trace(go.Scatter(x=g["year"], y=g["population"], name=labels.get(src, src),
                                 mode="lines+markers" if len(g) > 2 else "markers",
                                 marker=dict(size=6 if len(g) > 2 else 11, color=colors.get(src)),
                                 line=dict(color=colors.get(src)),
                                 hovertemplate="%{x}: %{y:,.0f}<extra>" + labels.get(src, src) + "</extra>"))
    fig.update_layout(title=dict(text=title, font=dict(size=13)), height=330, yaxis=dict(title="Population",
                      rangemode="tozero"), margin=dict(l=10, r=10, t=40, b=10), legend=dict(orientation="h", y=-0.2),
                      paper_bgcolor="rgba(0,0,0,0)")
    return fig


def region_counts_legend(cfg_like: dict) -> str:
    return ""


UNASSIGNED = UNASSIGNED_COLOR
INK_COLOR = INK


# =====================================================================================================================
# Index OLS (D-50): observed regional HIV index against the fitted X'β̂, one panel per region, stacked
# =====================================================================================================================
def index_ols_fig(ols_res: dict, family: str, hiv: str, option: str = "") -> go.Figure:
    """Four panels stacked R1 to R4 in the region colours. x: the fitted index X'β̂ (the coefficient-weighted
    combination of the regressors), y: the observed HIV index; the grey line is y = x, so a point's vertical distance
    from it is that year's residual. Point diameter is proportional to the region's population that year (one scale
    for all panels); each point carries its year as a small subscript.
    # R: ggplot(pts, aes(yhat, y, size = population)) + geom_abline() + geom_text(aes(label = year)) +
    #    facet_wrap(~ region, ncol = 1)"""
    from .index_ols import figure_points, panel_title
    regions = ols_res["regions"]
    pts = figure_points(ols_res, family, hiv, option)
    n = max(len(regions), 1)
    fig = make_subplots(rows=n, cols=1, vertical_spacing=0.32 / n,
                        subplot_titles=[panel_title(ols_res, family, hiv, option, r) for r in regions])
    pmax = float(pts["population"].max()) if len(pts) and pts["population"].notna().any() else 1.0
    for i, r in enumerate(regions):
        d = pts[pts["region"] == r]
        if d.empty:
            fig.add_annotation(text="no estimate", x=0.5, y=0.5, xref=f"x{i + 1 if i else ''} domain",
                               yref=f"y{i + 1 if i else ''} domain", showarrow=False, font=dict(color=MUTED))
            continue
        lo = float(min(d["y"].min(), d["yhat"].min()))
        hi = float(max(d["y"].max(), d["yhat"].max()))
        pad = 0.06 * (hi - lo or 1.0)
        fig.add_trace(go.Scatter(x=[lo - pad, hi + pad], y=[lo - pad, hi + pad], mode="lines", showlegend=False,
                                 hoverinfo="skip", line=dict(color=MUTED, width=1)), i + 1, 1)
        size = np.clip(30 * d["population"].to_numpy(float) / pmax, 6, None)
        fig.add_trace(go.Scatter(
            x=d["yhat"], y=d["y"], mode="markers+text", showlegend=False,
            marker=dict(size=size, sizemode="diameter", color=_rgba(REGION_COLORS[r], 0.75),
                        line=dict(color="white", width=0.8)),
            text=[f"<sub>{int(t)}</sub>" for t in d["year"]], textposition="bottom right",
            textfont=dict(size=10, color=INK),
            customdata=np.column_stack([d["year"], d["population"]]),
            hovertemplate=("%{customdata[0]}<br>observed %{y:.3f}<br>fitted X'β̂ %{x:.3f}"
                           "<br>region population %{customdata[1]:,.0f}<extra></extra>")), i + 1, 1)
        fig.update_xaxes(range=[lo - 2 * pad, hi + 2 * pad], row=i + 1, col=1)
        fig.update_yaxes(range=[lo - 2 * pad, hi + 2 * pad], row=i + 1, col=1)
    fig.update_xaxes(title_text="Fitted index X′β̂", row=n, col=1)
    fig.update_layout(height=250 * n + 90, margin=dict(l=70, r=20, t=40, b=50), paper_bgcolor="rgba(0,0,0,0)")
    fig.update_annotations(font_size=12)
    fig.add_annotation(text=f"{LABEL[hiv]} index (observed)", x=0, y=0.5, xref="paper", yref="paper",
                       xanchor="right", xshift=-42, textangle=-90, showarrow=False, font=dict(size=12))
    return fig
