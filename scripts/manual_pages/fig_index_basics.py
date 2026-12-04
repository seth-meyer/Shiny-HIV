"""
scripts/manual_pages/fig_index_basics.py -- figure and table helpers for manual page 5 (STI Index I): the index
explorer, the base-year "what if" figure, the trends figure with its base-year line, and the hand calculation of one
county's index. Everything is computed from the run's county_index table (stif/sti_index.county_index), the same table
the app's Trends and Levels & map panels read.

# R: ggplot2 + plotly::ggplotly(), with crosstalk or shiny controls in place of Plotly's dropdowns and sliders
"""
from __future__ import annotations

from .common import menu_header
import numpy as np
import pandas as pd
import plotly.graph_objects as go

from stif.config import LABEL, REGION_COLORS

MEASURES = ["hiv_diagnoses", "hiv_prevalence", "chlamydia", "gonorrhea", "syphilis"]


def hand_index(ci: pd.DataFrame, fips: str, measure: str, year: int, base_year: int) -> dict:
    """One county's index worked by hand from the county_index table: its rate in `year`, its region's base-year
    mean (the plain average of the region's county rates in the base year, over counties with an index), the
    own-region index (rate / that mean) and the statewide-base index, next to the app's own w and w_state.
    # R: base <- ci |> filter(year == b, region == r, !is.na(w)) |> summarise(mean(rate)); rate / base"""
    d = ci[(ci["disease"] == measure) & ci["w"].notna()]
    row = d[(d["fips"] == fips) & (d["year"] == year)]
    if row.empty:
        return {}
    row = row.iloc[0]
    region = row["region"]
    base_rows = d[(d["year"] == base_year) & (d["region"] == region)]
    state_rows = ci[(ci["disease"] == measure) & (ci["year"] == base_year) & ci["rate"].notna()]
    base = float(base_rows["rate"].mean())
    base_state = float(state_rows["rate"].mean())
    return {"region": region, "rate": float(row["rate"]), "base": base, "base_state": base_state,
            "n_base": len(base_rows), "n_state": len(state_rows), "by_hand": float(row["rate"]) / base,
            "by_hand_state": float(row["rate"]) / base_state, "w": float(row["w"]), "w_state": float(row["w_state"]),
            "is_estimate": bool(row["is_estimate"])}


def index_explorer(res: dict, names: dict) -> go.Figure:
    """Each county's base-year rate as a bar, the region's base-year mean as a horizontal line labelled '= 1 in the
    index'. A dropdown picks region x measure; hover gives the county's rate and its index (own-region and statewide).
    # R: ggplot(d, aes(reorder(county, rate), rate)) + geom_col() + geom_hline(yintercept = base); plotly::ggplotly()"""
    cfg, ci = res["cfg"], res["county_index"]
    by = cfg.base_year
    d = ci[(ci["year"] == by) & ci["w"].notna()]
    fig, combos = go.Figure(), []
    for reg in cfg.regions:
        for m in MEASURES:
            g = d[(d["region"] == reg) & (d["disease"] == m)].sort_values("rate")
            if g.empty:
                continue
            base = float(g["rate"].mean())
            nm = [names.get(f, f).replace(" County", "") for f in g["fips"]]
            combos.append((reg, m))
            first = not fig.data
            fig.add_trace(go.Bar(
                x=nm, y=g["rate"], marker_color=REGION_COLORS[reg], visible=first, name=f"County rate in {by}",
                customdata=np.column_stack([g["w"], g["w_state"]]),
                hovertemplate=(f"<b>%{{x}}</b><br>{by} rate %{{y:,.1f}} per 100,000"
                               f"<br>index, own region's {by} base: %{{customdata[0]:.2f}}"
                               f"<br>index, statewide {by} base: %{{customdata[1]:.2f}}<extra></extra>")))
            fig.add_trace(go.Scatter(
                x=nm, y=[base] * len(nm), mode="lines+text", visible=first, line=dict(color="#222", dash="solid",
                                                                                      width=2),
                # label at the left end, over the smallest bars (they are sorted), so it does not sit on tall ones
                text=[f"region mean {base:,.1f} = 1 in the index"] + [""] * (len(nm) - 1), textposition="top right",
                name=f"Region's {by} mean", hovertemplate=f"Region's {by} mean: {base:,.2f} per 100,000 = 1 in the "
                                                          "index<extra></extra>"))
    n = len(fig.data)
    buttons = []
    for k, (reg, m) in enumerate(combos):
        vis = [i // 2 == k for i in range(n)]
        buttons.append(dict(label=f"{cfg.region_label(reg)}: {LABEL[m]}", method="update",
                            args=[{"visible": vis}, {"title.text": f"{cfg.region_label(reg)}, {LABEL[m]}: county "
                                                                   f"rates in {by} and the region's mean"}]))
    first_title = buttons[0]["args"][1]["title.text"] if buttons else ""
    fig.update_layout(title=first_title, yaxis_title=f"{by} rate per 100,000", showlegend=False, height=470,
                      margin=dict(l=10, r=10, t=90, b=10), xaxis=dict(tickangle=-45),
                      updatemenus=[dict(buttons=buttons, direction="down", x=0, y=1.18, xanchor="left",
                                        yanchor="top", showactive=True)])
    return menu_header(fig)


def regional_by_base(ci: pd.DataFrame, regions: list[str], measure: str, years: list[int], base_year: int) -> dict:
    """The regional index of each region for every year in `years`, with `base_year` as the base: base_b = the mean
    over the region's counties of the rate in year b (rows of county_index where the index w is not null), and
    index = mean over counties of rate / base_b. Returns {region: array over years}; NaN where the base is 0.
    # R: ci |> group_by(region, year) |> summarise(wbar = mean(rate / base_b[region]))"""
    d = ci[(ci["disease"] == measure) & ci["w"].notna() & ci["year"].isin(years)]
    P = d.pivot_table(index="fips", columns="year", values="rate").reindex(columns=years)
    reg = d.drop_duplicates("fips").set_index("fips")["region"].reindex(P.index)
    out = {}
    for r in regions:
        Pr = P[reg == r]
        base = Pr[base_year].mean() if base_year in Pr else np.nan
        out[r] = (Pr / base).mean().to_numpy() if base and base > 0 else np.full(len(years), np.nan)
    return out


def base_year_whatif(res: dict, years=range(2008, 2024)) -> go.Figure:
    """The four regional index lines for one measure at a time (dropdown), for any base year 2008-2023 (slider); the
    vertical line marks the base year, where every line is 1. Rates do not change with the base year; only the
    divisor does, so the lines are the same curves multiplied by a constant per region (a log axis shows that as a
    parallel shift).
    # R: purrr::map(2008:2023, \\(b) regional_by_base(ci, b)) then plotly sliders"""
    cfg, ci = res["cfg"], res["county_index"]
    years = list(years)
    regions = list(cfg.regions)
    by0 = cfg.base_year
    table = {(m, b): regional_by_base(ci, regions, m, years, b) for m in MEASURES for b in years}
    fig = go.Figure()
    for k, m in enumerate(MEASURES):
        for r in regions:
            fig.add_trace(go.Scatter(x=years, y=table[(m, by0)][r], mode="lines+markers", name=cfg.region_label(r),
                                     visible=k == 0, legendgroup=r, showlegend=True,
                                     line=dict(color=REGION_COLORS[r], width=1.8), marker=dict(size=5),
                                     hovertemplate=f"{cfg.region_label(r)} %{{x}}: %{{y:.2f}}<extra></extra>"))
    ny = len(MEASURES) * len(regions)

    def ys(b):
        return [list(table[(m, b)][r]) for m in MEASURES for r in regions]

    def vis(k):
        return [i // len(regions) == k for i in range(ny)]
    steps = [dict(label=str(b), method="update",
                  args=[{"y": ys(b)}, {"shapes[0].x0": b, "shapes[0].x1": b, "annotations[0].x": b,
                                       "annotations[0].text": f"base year {b} = 1"}]) for b in years]
    fig.update_layout(
        height=470, margin=dict(l=10, r=10, t=90, b=10), yaxis=dict(type="log", title="regional index (log scale)"),
        title=f"{LABEL[MEASURES[0]]}: regional index for any base year",
        shapes=[dict(type="line", x0=by0, x1=by0, yref="paper", y0=0, y1=1, line=dict(color="#222", width=1.5))],
        annotations=[dict(x=by0, y=1, yref="paper", text=f"base year {by0} = 1", showarrow=False, xanchor="left",
                          yanchor="bottom", font=dict(size=11))],
        sliders=[dict(active=years.index(by0), currentvalue=dict(prefix="Base year: "), pad=dict(t=10), steps=steps)],
        updatemenus=[dict(direction="down", x=0, y=1.18, xanchor="left", yanchor="top", showactive=True,
                          buttons=[dict(label=LABEL[m], method="update",
                                        args=[{"visible": vis(k)}, {"title.text": f"{LABEL[m]}: regional index for "
                                                                                  "any base year"}])
                                   for k, m in enumerate(MEASURES)])])
    return menu_header(fig)


def trends_with_base(res: dict, trends_fig, bands) -> go.Figure:
    """The app's Trends figure plus a solid vertical line at the base year in each of the five panels and a title
    naming the base year. `trends_fig` is stif.figures.trends_fig.
    # R: p + geom_vline(xintercept = base_year) + labs(title = ...)"""
    cfg = res["cfg"]
    by = cfg.base_year
    fig = trends_fig(res["region_index"], cfg, bands)
    for i in range(5):
        fig.add_vline(x=by, line_color="#222", line_width=1.5, row=i // 3 + 1, col=i % 3 + 1,
                      annotation_text=f"base year {by} = 1", annotation_position="top right",
                      annotation_font_size=9)
    fig.update_layout(title=f"Regional index relative to the {by} base year (each region's average county rate in "
                            f"{by} = 1; log scale)", margin=dict(l=10, r=10, t=80, b=10))
    return fig


def table_2023(res: dict, year: int = 2023) -> pd.DataFrame:
    """Regional index in `year`: own-region base and statewide base, one row per region, two columns per measure.
    # R: tidyr::pivot_wider(ri, names_from = disease, values_from = c(w_bar, w_state_bar))"""
    cfg, ri = res["cfg"], res["region_index"]
    t = ri[ri["year"] == year].set_index(["region", "disease"])
    rows = []
    for r in cfg.regions:
        row = {"Region": cfg.region_label(r)}
        for m in MEASURES:
            for col, lab in (("w_bar", "own base"), ("w_state_bar", "statewide base")):
                row[f"{LABEL[m]}, {lab}"] = float(t[col].get((r, m), np.nan))
        rows.append(row)
    return pd.DataFrame(rows)
