"""
scripts/manual_pages/fig_population.py -- figure and fact helpers for the manual's page 9 (Population Dashboard).

Four teaching figures (all Plotly, all with hover; the first two have a dropdown or a slider):
  source_compare_fig   one county's population over time under each of the four sources (dropdown: county)
  source_ratio_fig     every county's ratio of one source to another in one year (slider: year)
  moran_years_fig      global Moran's I by year for the state and each region (slider: year, with the p-value flag)
  moran_scatter_fig    the Moran scatterplot behind the LISA map: a county's value against its neighbours' average
                       (dropdown: the whole state or one region)
and two helpers for the practice cell (global_i_year, hot_spot_sentence).

# R: ggplot2/plotly::plot_ly() with frames for the sliders; spdep::moran.plot() for the scatterplot.
"""
from __future__ import annotations

from .common import menu_header
import numpy as np
import pandas as pd
import plotly.graph_objects as go

from stif import spatial
from stif import moran as mo
from stif.config import REGION_COLORS

SRC_LABEL = {"atlas_total": "AtlasPlus-implied, total", "atlas_13plus": "AtlasPlus-implied, aged 13+",
             "census2020": "2020 Census", "acs5": "ACS 5-year"}
SRC_COLOR = {"atlas_total": "#2a78d6", "atlas_13plus": "#1baf7a", "census2020": "#eb6834", "acs5": "#aa3377"}
CLUSTER_COLOR = {"HH": "#d7301f", "LL": "#2a78d6", "HL": "#f4a582", "LH": "#92c5de", "n.s.": "#b9b8b1"}
CLUSTER_NAME = {"HH": "HH (high among high)", "LL": "LL (low among low)", "HL": "HL (high among low)",
                "LH": "LH (low among high)", "n.s.": "not significant"}


def source_compare_fig(p: pd.DataFrame, names: dict, first: str = "Los Angeles County") -> go.Figure:
    """One county's population by year under each source; a dropdown picks the county. Hover shows how the value was
    made (the `method` column: implied, interpolated, carried, state_share, published, recoded, merged).
    # R: plotly::plot_ly(df, x = ~year, y = ~population, color = ~source) with a dropdown over counties"""
    fips = sorted(p["fips"].unique(), key=lambda f: names.get(f, f))
    start = next((f for f in fips if names.get(f) == first), fips[0])
    fig, vis = go.Figure(), {}
    for f in fips:
        d = p[p["fips"] == f]
        vis[f] = []
        for src in SRC_LABEL:
            g = d[d["source"] == src].sort_values("year")
            vis[f].append(len(fig.data))
            fig.add_trace(go.Scatter(
                x=g["year"], y=g["population"], name=SRC_LABEL[src], visible=f == start,
                mode="lines+markers" if len(g) > 2 else "markers", legendgroup=src,
                marker=dict(size=6 if len(g) > 2 else 11, color=SRC_COLOR[src]), line=dict(color=SRC_COLOR[src]),
                customdata=g["method"], hovertemplate="%{x}: %{y:,.0f} people<br>made by: %{customdata}<extra>"
                + SRC_LABEL[src] + "</extra>"))
    n = len(fig.data)
    buttons = [dict(label=names.get(f, f), method="update",
                    args=[{"visible": [i in vis[f] for i in range(n)]},
                          {"title.text": f"{names.get(f, f)}: population by source"}]) for f in fips]
    fig.update_layout(title=dict(text=f"{names.get(start, start)}: population by source", font=dict(size=13)),
                      height=380, yaxis=dict(title="People", rangemode="tozero"), xaxis=dict(dtick=2),
                      margin=dict(l=10, r=10, t=70, b=10), legend=dict(orientation="h", y=-0.15),
                      updatemenus=[dict(type="dropdown", buttons=buttons, x=0, y=1.18, xanchor="left", active=fips.index(start))])
    return menu_header(fig)


def source_ratio_fig(p: pd.DataFrame, names: dict, years: list[int]) -> go.Figure:
    """For every county, ACS 5-year over AtlasPlus-implied total (purple) and implied 13+ over implied total (green),
    one year at a time (slider). A ratio of 1 means the two sources agree; the 13+ ratio sits below 1 by design.
    # R: plotly::plot_ly(frame = ~year) of ratio ~ log10(population)"""
    w = p.pivot_table(index=["year", "fips"], columns="source", values="population")

    def one(y):
        d = w.xs(y, level="year")
        d = d.dropna(subset=["atlas_total"])
        nm = [names.get(f, f) for f in d.index]
        idx = {f: i for i, f in enumerate(d.index)}
        out = []
        for num, lab in (("acs5", "ACS 5-year / AtlasPlus total"), ("atlas_13plus", "AtlasPlus 13+ / AtlasPlus total")):
            r = (d[num] / d["atlas_total"]).dropna()
            out.append(dict(x=d.loc[r.index, "atlas_total"].tolist(), y=r.tolist(), text=[nm[idx[f]] for f in r.index]))
        return out
    y0 = years[-1]
    first = one(y0)
    fig = go.Figure([go.Scatter(x=t["x"], y=t["y"], text=t["text"], hovertemplate="<b>%{text}</b><br>ratio %{y:.3f}<br>%{x:,.0f} people (AtlasPlus total)<extra></extra>",
                                mode="markers", name=n,
                                marker=dict(size=7, color=c, opacity=0.8))
                     for t, n, c in zip(first, ("ACS 5-year / AtlasPlus total", "AtlasPlus 13+ / AtlasPlus total"),
                                        (SRC_COLOR["acs5"], SRC_COLOR["atlas_13plus"]))])
    fig.frames = [go.Frame(name=str(y), data=[go.Scatter(x=t["x"], y=t["y"], text=t["text"]) for t in one(y)])
                  for y in years]
    step = dict(mode="immediate", frame=dict(duration=0, redraw=True), transition=dict(duration=0))
    fig.add_hline(y=1, line_color="#555", line_dash="dot")
    fig.update_layout(height=420, xaxis=dict(title="County population, AtlasPlus total (log scale)", type="log"),
                      yaxis=dict(title="Ratio to the AtlasPlus total"), margin=dict(l=10, r=10, t=10, b=10),
                      legend=dict(orientation="h", y=1.08),
                      sliders=[dict(active=len(years) - 1, currentvalue=dict(prefix="Year: "), pad=dict(t=30),
                                    steps=[dict(label=str(y), method="animate", args=[[str(y)], step])
                                           for y in years])])
    return fig


def moran_years_fig(state: pd.DataFrame, regions: pd.DataFrame, labels: dict) -> go.Figure:
    """Global Moran's I by year: the whole state (blue) and each region (its colour). A slider moves a big marker to
    the chosen year on every line (black outline = permutation p < 0.05) and the caption lists each group's I and p.
    # R: plotly::plot_ly(frame = ~year) of moran.mc() results by year and region"""
    d = pd.concat([state, regions], ignore_index=True)
    groups = list(dict.fromkeys(d["group"]))
    years = sorted(d["year"].unique())
    col = lambda g: REGION_COLORS.get(g, "#2a78d6")        # noqa: E731
    fig = go.Figure()
    for g in groups:
        s = d[d["group"] == g].sort_values("year")
        fig.add_trace(go.Scatter(x=s["year"], y=s["I"], mode="lines", name=labels.get(g, g),
                                 line=dict(color=col(g), width=1.6), hoverinfo="skip", legendgroup=g))

    def frame(y):
        pts, lines = [], []
        for g in groups:
            r = d[(d["group"] == g) & (d["year"] == y)]
            if r.empty:
                pts.append(go.Scatter(x=[], y=[]))
                lines.append(f"{labels.get(g, g)}: no value")
                continue
            r = r.iloc[0]
            sig = r.p_sim < 0.05
            pts.append(go.Scatter(x=[y], y=[r.I], marker=dict(size=15, color=col(g),
                                                              line=dict(width=3, color="#111111" if sig else col(g))),
                                  hovertext=f"{labels.get(g, g)}, {y}: I = {r.I:.3f}, p = {r.p_sim:.3f}, "
                                            f"{int(r.n)} counties", hoverinfo="text"))
            lines.append(f"{labels.get(g, g)}: I = {r.I:.2f}, p = {r.p_sim:.3f}{' *' if sig else ''}")
        note = dict(text=f"<b>{y}</b> &nbsp; " + " &nbsp;|&nbsp; ".join(lines) + "<br><sub>* permutation p &lt; 0.05 "
                    "(black outline)</sub>", x=0, y=1.16, xref="paper", yref="paper", showarrow=False, xanchor="left",
                    align="left", font=dict(size=11))
        return pts, note
    k = len(groups)
    pts, note = frame(years[-1])
    for t in pts:
        t.update(mode="markers", showlegend=False)
        fig.add_trace(t)
    fig.frames = [go.Frame(name=str(y), data=frame(y)[0], traces=list(range(k, 2 * k)),
                           layout=dict(annotations=[frame(y)[1]])) for y in years]
    step = dict(mode="immediate", frame=dict(duration=0, redraw=False), transition=dict(duration=0))
    fig.add_hline(y=0, line_color="#555", line_dash="dot")
    fig.update_layout(height=430, yaxis_title="Global Moran's I", xaxis=dict(dtick=2), annotations=[note],
                      margin=dict(l=10, r=10, t=90, b=10), legend=dict(orientation="h", y=-0.3),
                      sliders=[dict(active=len(years) - 1, currentvalue=dict(prefix="Year: "), pad=dict(t=10),
                                    steps=[dict(label=str(y), method="animate", args=[[str(y)], step])
                                           for y in years])])
    return fig


def moran_scatter_fig(lisa: pd.DataFrame, names: dict, labels: dict, year: int) -> go.Figure:
    """The Moran scatterplot behind the LISA map: x = the county's value (log(1 + rate), minus its region's average); y = the average of
    its neighbours (the 'lag'). Upper right = HH, lower left = LL, lower right = HL, upper left = LH. A dropdown picks
    the whole set or one region; colour = significant cluster.
    # R: spdep::moran.plot(x, listw)"""
    d = lisa.copy()
    d["name"] = d["fips"].map(lambda f: names.get(f, f))
    d["xc"] = d["value"] - d.groupby("group")["value"].transform("mean")        # centred on its region's mean
    gs = list(dict.fromkeys(d["group"]))
    fig, vis = go.Figure(), {}
    for sel in ["all", *gs]:
        vis[sel] = []
        sub = d if sel == "all" else d[d["group"] == sel]
        for cl in CLUSTER_COLOR:
            s = sub[sub["cluster"] == cl]
            vis[sel].append(len(fig.data))
            fig.add_trace(go.Scatter(
                x=s["xc"], y=s["lag"], mode="markers", name=CLUSTER_NAME[cl], visible=sel == "all",
                marker=dict(size=9, color=CLUSTER_COLOR[cl], line=dict(width=0.7, color="#333")),
                customdata=np.column_stack([s["name"], s["group"], s["p_sim"], s["Ii"]]) if len(s) else None,
                hovertemplate="<b>%{customdata[0]}</b> (%{customdata[1]})<br>value %{x:.2f} (vs region average); neighbours "
                              "%{y:.2f}<br>local I = %{customdata[3]:.2f}, p = %{customdata[2]:.3f}<extra></extra>"))
    n = len(fig.data)
    buttons = [dict(label="All counties" if s == "all" else labels.get(s, s), method="update",
                    args=[{"visible": [i in vis[s] for i in range(n)]}]) for s in ["all", *gs]]
    fig.add_hline(y=0, line_color="#555", line_dash="dot")
    fig.add_vline(x=0, line_color="#555", line_dash="dot")
    fig.update_layout(height=430, xaxis_title="County's own value, log(1 + rate), minus its region's average",
                      yaxis_title="Average of its neighbours, same scale",
                      margin=dict(l=10, r=10, t=50, b=10), legend=dict(orientation="h", y=-0.25),
                      title=dict(text=f"Each dot is a county, {year}", font=dict(size=13)),
                      updatemenus=[dict(type="dropdown", buttons=buttons, x=1, y=1.12, xanchor="right")])
    return fig


def global_i_year(groups, variable: str, year: int, kind: str = "queen", k: int = 5, band_km: float = 100.0,
                  pop_source: str = "atlas_total") -> pd.DataFrame:
    """Global Moran's I for one year only, per group, exactly as stif.moran.by_year computes it (same weights, 499
    permutations, seed = year), without looping over every year.
    # R: lapply(groups, function(g) spdep::moran.mc(log1p(rate[g]), listw[[g]], nsim = 499))"""
    v = mo.values("CA", variable, pop_source)
    v = v[v["year"] == int(year)].drop_duplicates("fips")
    rows = []
    for g, fips in groups:
        q = v[v["fips"].isin(set(fips))]
        if len(q) < mo.MIN_COUNTIES:
            continue
        W = spatial.weight_matrix(list(q["fips"]), mo._edges(fips, kind, k, band_km))
        r = spatial.morans_i(q["value"].to_numpy(float), W, mo.PERMUTATIONS, seed=int(year))
        rows.append({"group": g, "I": r["I"], "p_sim": r["p_sim"], "n": r["n"]})
    return pd.DataFrame(rows, columns=["group", "I", "p_sim", "n"])


def hot_spot_sentence(lisa: pd.DataFrame, names: dict, labels: dict, variable_label: str, year: int) -> str:
    """The practice cell's sentence: how many counties form a significant cluster, which ones, and how many would be
    expected by chance alone (5% of those tested).
    # R: paste0(...) over the table of local Moran clusters"""
    d = lisa[lisa["p_sim"].notna()]
    sig = d[d["cluster"].isin(["HH", "LL", "HL", "LH"])]
    if d.empty:
        return f"No county has a value for {variable_label} in {year}, so there is nothing to map."
    parts = []
    for cl, what in (("HH", "hot spots (HH: a high county among high neighbours)"),
                     ("LL", "cold spots (LL: a low county among low neighbours)"),
                     ("HL", "high outliers (HL)"), ("LH", "low outliers (LH)")):
        s = sig[sig["cluster"] == cl]
        if len(s):
            parts.append(f"{len(s)} {what}: " + ", ".join(f"{names.get(f, f).replace(' County', '')} "
                                                           f"({labels.get(g, g)})" for f, g in zip(s["fips"], s["group"])))
    head = (f"For {variable_label} in {year}, {len(d)} counties could be tested, each against its neighbours inside its own "
            f"region. {len(sig)} reach p < 0.05")
    tail = (f" With {len(d)} separate tests, about {0.05 * len(d):.1f} counties would reach p < 0.05 by chance even if "
            "nothing were clustered, so read single counties as leads to check, not as findings.")
    return head + (": " + "; ".join(parts) + "." if parts else ", so no county is flagged.") + tail
