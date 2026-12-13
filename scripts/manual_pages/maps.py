"""
scripts/manual_pages/maps.py -- the manual's county maps (D-69, D-70). Each draws the map the app draws on that panel,
with the app's own functions (stif/figures.py), as a Plotly figure the reader can hover and click.

Every map goes through lock_zoom: two zoom levels only, the base view (the whole state) and 2x, with buttons above
the map; at 2x, drag to move around. The notebook's setup cell turns the mouse wheel off for figures (it scrolls the
page instead).

# R: leaflet::leaflet(counties, options = leafletOptions(minZoom = z0, maxZoom = z0 + 1)) |> leaflet::addPolygons(...)
"""
from __future__ import annotations

import math

import numpy as np
import pandas as pd
import plotly.graph_objects as go

from stif import data, figures
from stif.config import REGION_COLORS, REGION_RAMPS, STATUS_COLOR, STATUS_LABEL, UNASSIGNED_COLOR

MAP_W, MAP_H = 760, 560          # every map has this size, so its base view is the same wherever it is opened
NAMES = data.county_names("CA")


def lock_zoom(fig, state="CA"):
    """Base view and 2x, nothing else (D-70). The base view frames the state as the app does (figures.view, D-39);
    the pan limits are that view's own edges, so the map can neither shrink below it nor slide off it, and the
    buttons set the zoom to the base view or one step (2x) in.
    # R: leaflet::setMaxBounds() at the base view, minZoom = z0, maxZoom = z0 + 1"""
    scale = any(t.type == "choroplethmap" and t.showscale is not False for t in fig.data)
    legend = fig.layout.showlegend is not False and any(t.showlegend for t in fig.data)
    top, bottom, right = 40, (96 if fig.layout.sliders else 64 if legend else 4), (170 if scale else 0)
    w, h = MAP_W - right, MAP_H - top - bottom
    v = figures.view((state,), width=w, height=h)
    z0, c = v["zoom"], v["center"]
    world = 512 * 2 ** z0                                   # MapLibre: a 512-pixel world at zoom 0
    merc = math.log(math.tan(math.pi / 4 + math.radians(c["lat"]) / 2))
    lat = lambda m: math.degrees(2 * math.atan(math.exp(m)) - math.pi / 2)       # noqa: E731
    half_lon, half_m = 1.005 * 180 * w / world, 1.005 * math.pi * h / world
    zoom_menu = dict(type="buttons", direction="right", showactive=True, active=0, x=0, y=1, xanchor="left",
                     yanchor="bottom", pad=dict(b=6), font=dict(size=12),
                     buttons=[dict(label="Base view", method="relayout",
                                   args=[{"map.zoom": z0, "map.center.lon": c["lon"], "map.center.lat": c["lat"]}]),
                              dict(label="Zoom in 2×", method="relayout", args=[{"map.zoom": z0 + 1}])])
    fig.update_layout(width=MAP_W, height=MAP_H, autosize=False,
                      margin=dict(l=0, r=right, t=top, b=bottom, autoexpand=False),
                      map=dict(center=c, zoom=z0, bounds=dict(west=c["lon"] - half_lon, east=c["lon"] + half_lon,
                                                            south=lat(merc - half_m), north=lat(merc + half_m))),
                      modebar=dict(remove=["zoomInMap", "zoomOutMap"]),
                      updatemenus=[*fig.layout.updatemenus, zoom_menu])
    return fig


def region_map(cfg, highlight: list[str] | None = None):
    """STI Index > Regions (stif/tabs/index_tab.py, region_map): each county in its region's colour. `highlight`
    outlines counties (e.g. Mono County, the one county the preset moves from the data release's default region).
    # R: leaflet::addPolygons(fillColor = region_colours[region])"""
    a = dict(cfg.assignment)
    fips = data.map_fips("CA", "hiv_prevalence", 2023)
    cats = pd.Series({f: a.get(f, "none") for f in fips})
    labels = {r: cfg.region_label(r) for r in REGION_COLORS} | {"none": "not assigned"}
    hover = pd.Series({f: f"<b>{NAMES.get(f, f)}</b> ({f})<br>{labels[cats[f]]}" for f in fips})
    return lock_zoom(figures.county_map("CA", fips, categories=cats, colors={**REGION_COLORS, "none": UNASSIGNED_COLOR},
                                        labels=labels, hover=hover, selected=highlight or []))


def index_map(res, measure="hiv_prevalence", year=2023, base="w"):
    """STI Index > Levels & map (index_tab.index_map): each region in its own colour ramp. Buttons above the map switch
    the Index between 'Own region's base' (w) and 'Statewide base' (w_state), as the tab's radio buttons do; `base`
    picks the one shown first. Hover names the base year.
    # R: leaflet::addPolygons(fillColor = ramp[[region]](w))"""
    ci = res["county_index"]
    by = res["cfg"].base_year
    d = ci[(ci["disease"] == measure) & (ci["year"] >= 2008)]
    gj = data.counties_geojson(("CA",))
    fig, shown, vis = go.Figure(), set(), {"w": [], "w_state": []}
    for kind in ("w", "w_state"):
        lo_all, hi_all = d[kind].min(), d[kind].quantile(0.95)
        for i, (reg, g) in enumerate(d.groupby("region")):
            gy = g[(g["year"] == year) & g[kind].notna()]
            if gy.empty:
                continue
            lo, hi = (lo_all, hi_all) if kind == "w_state" else (g[kind].min(), g[kind].quantile(0.95))
            shown |= set(gy["fips"])
            vis[kind].append(len(fig.data))
            fig.add_trace(go.Choroplethmap(
                geojson=gj, locations=gy["fips"], z=gy[kind], zmin=lo, zmax=hi, visible=kind == base,
                colorscale=[[k / 4, c] for k, c in enumerate(REGION_RAMPS[reg])],
                marker=dict(line=dict(color="white", width=0.5)), hoverinfo="text",
                text=[f"<b>{NAMES.get(f, f)}</b><br>{res['cfg'].region_label(reg)}<br>{year} rate {rt:,.1f} per 100,000"
                      f"{' (forecast)' if e else ''}<br>index, own region's {by} base: {w:.2f}"
                      f"<br>index, statewide {by} base: {ws:.2f}"
                      for f, rt, e, w, ws in zip(gy["fips"], gy["rate"], gy["is_estimate"], gy["w"], gy["w_state"])],
                colorbar=dict(title=dict(text=reg), x=1.0, y=0.88 - i * 0.25, len=0.2, thickness=10,
                              tickformat=".2f")))
    rest = [f for f in data.map_fips("CA", measure, year) if f not in shown]
    if rest:
        vis["rest"] = [len(fig.data)]
        fig.add_trace(go.Choroplethmap(geojson=gj, locations=rest, z=[0] * len(rest), showscale=False,
                                       colorscale=[[0, "#b9b8b1"], [1, "#b9b8b1"]],
                                       marker=dict(line=dict(color="#333", width=0.8)), hoverinfo="text",
                                       text=[f"{NAMES.get(f, f)}: no value / not assigned" for f in rest]))
    n = len(fig.data)

    def visible(kind):
        return [i in vis[kind] or i in vis.get("rest", []) for i in range(n)]
    fig = figures._map_layout(fig, "CA", 560, legend=False)
    fig.update_layout(updatemenus=[dict(type="buttons", direction="right", showactive=True, x=1, y=1,
                                        xanchor="right", yanchor="bottom", pad=dict(b=6), font=dict(size=12),
                                        active=0 if base == "w" else 1,
                                        buttons=[dict(label=f"Own region's {by} base", method="restyle",
                                                      args=[{"visible": visible("w")}]),
                                                 dict(label=f"Statewide {by} base", method="restyle",
                                                      args=[{"visible": visible("w_state")}])])])
    return lock_zoom(fig)


def category_map(cats, colors, labels=None, highlight: list[str] | None = None):
    """A categorical county map (LISA clusters, EHE typology) in the app's style (figures.county_map).
    # R: leaflet::addPolygons(fillColor = palette[category])"""
    fips = data.map_fips("CA", "hiv_prevalence", 2023)
    cats = cats.reindex(fips)
    hover = pd.Series({f: f"<b>{NAMES.get(f, f)}</b><br>{(labels or {}).get(cats.get(f), cats.get(f))}"
                       for f in fips})
    return lock_zoom(figures.county_map("CA", fips, categories=cats, colors=colors, labels=labels, hover=hover,
                                        selected=highlight or []))


def value_map(z: pd.Series, colorbar: str, hover: pd.Series | None = None, selected: list[str] | None = None):
    """A county map of one number per county (rate, population, ...), as the app's Forecasts and Population maps.
    # R: leaflet::addPolygons(fillColor = colorNumeric("Blues", z)(z))"""
    fips = data.map_fips("CA", "hiv_prevalence", 2023)
    if hover is None:
        hover = pd.Series({f: f"<b>{NAMES.get(f, f)}</b><br>{z.get(f, np.nan):,.1f}" for f in fips})
    return lock_zoom(figures.county_map("CA", fips, z=z, hover=hover, colorbar=colorbar, selected=selected or []))


def status_map_years(measure="hiv_diagnoses", mode="impute"):
    """Data & suppression map (stif/tabs/data_tab.py, status_map) with the Year slider built in: drag it or press
    play. One colour per observation status; hover for the county, the status and the published count.
    # R: plotly::plot_ly(frame = ~year) of the status map"""
    d = data.state_frame("CA", mode)
    d = d[d["disease"] == measure]
    years = sorted(int(y) for y in d["year"].unique())
    fips = data.map_fips("CA", measure, years[-1])
    code = {s: i for i, s in enumerate(STATUS_LABEL)}
    cols = [STATUS_COLOR[s] for s in STATUS_LABEL]
    scale = [x for i, c in enumerate(cols) for x in ([i / 4, c], [(i + 1) / 4, c])]

    def one(yr):
        y = d[d["year"] == yr].set_index("fips").reindex(fips)
        z = [code.get(str(s), np.nan) for s in y["obs_status"]]
        text = [f"<b>{NAMES.get(f, f)}</b><br>{yr}: {STATUS_LABEL.get(str(s), 'no row')}"
                + (f"<br>cases: {lo:.0f}-{hi:.0f} (censored)" if str(s) == "suppressed" else
                   f"<br>cases: {c:,.0f}" if pd.notna(c) else "")
                for f, s, c, lo, hi in zip(fips, y["obs_status"], y["cases"], y["cases_lo"], y["cases_hi"])]
        return z, text

    z, text = one(years[-1])
    fig = go.Figure(go.Choroplethmap(
        geojson=data.counties_geojson(("CA",)), locations=fips, z=z, text=text, hoverinfo="text", zmin=-0.5,
        zmax=3.5, colorscale=scale, marker=dict(line=dict(color="white", width=0.6)),
        colorbar=dict(tickvals=[0, 1, 2, 3], ticktext=list(STATUS_LABEL.values()), thickness=12, len=0.6)))
    fig.frames = [go.Frame(data=[go.Choroplethmap(z=one(y)[0], text=one(y)[1])], name=str(y)) for y in years]
    step = dict(mode="immediate", frame=dict(duration=0, redraw=True), transition=dict(duration=0))
    fig = figures._map_layout(fig, "CA", 560, legend=False)
    fig.update_layout(
        sliders=[dict(active=len(years) - 1, currentvalue=dict(prefix="Year: "), pad=dict(t=8), x=0.07, len=0.93,
                      y=0, yanchor="top",
                      steps=[dict(label=str(y), method="animate", args=[[str(y)], step]) for y in years])],
        updatemenus=[dict(type="buttons", showactive=False, x=0, y=0, xanchor="left", yanchor="top",
                          pad=dict(t=40), buttons=[dict(label="▶", method="animate",
                                                       args=[None, dict(mode="immediate", fromcurrent=True,
                                                                        frame=dict(duration=800, redraw=True))])])])
    return lock_zoom(fig)
