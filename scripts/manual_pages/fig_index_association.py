"""
scripts/manual_pages/fig_index_association.py -- helpers for manual page 6 (STI Index II: do HIV and STI indexes move
together?): a table with one row per design, the design explorer (a dropdown over the 24 designs), the dumbbell figure
that sets the year-effects slope beside the county-and-year slope, and the plain-language description a practice cell
prints. Everything is computed from the cached California run (`res`), with the app's own functions in stif/sti_index.py.

# R: a tibble of designs (dplyr::left_join of the two result tables), plotly::plot_ly() with updatemenus
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import plotly.graph_objects as go

from stif import sti_index as si
from stif.config import LABEL, REGION_COLORS

from .common import low, menu_header

HIVS = ("hiv_diagnoses", "hiv_prevalence")
STI_ORDER = ("chlamydia", "gonorrhea", "syphilis")
PER = 100            # the translation counts 100 extra STI cases per 100,000




def excludes_zero(lo: float, hi: float) -> bool:
    """True when a 95% interval lies wholly on one side of zero.
    # R: lo > 0 | hi < 0"""
    return bool(np.isfinite(lo) and np.isfinite(hi) and (lo > 0 or hi < 0))


def base_rate(res: dict, region: str, measure: str) -> float:
    """The region's mean county rate per 100,000 in the base year: the divisor that makes the index (one index unit =
    this many cases per 100,000).
    # R: dplyr::filter(region_index, region == r, disease == m, year == base_year) |> dplyr::pull(base)"""
    ri = res["region_index"]
    q = ri[(ri["region"] == region) & (ri["disease"] == measure) & (ri["year"] == res["cfg"].base_year)]
    return float(q["base"].iat[0]) if len(q) else np.nan


def rate_difference(res: dict, region: str, hiv: str, sti: str, slope: float, per: float = PER) -> float:
    """HIV rate difference (per 100,000) that goes with `per` extra STI cases per 100,000: per x slope x base_HIV / base_STI.
    # R: per * slope * base_hiv / base_sti"""
    return per * slope * base_rate(res, region, hiv) / base_rate(res, region, sti)


def design_table(res: dict) -> pd.DataFrame:
    """One row per design (main sample): region, hiv, sti, counties, the year-effects slope with interval, partial R2, df,
    the county-and-year slope with interval, the robustness columns and the base rates. Ordered region, HIV measure, STI.
    # R: dplyr::left_join(results, results_twfe, by = c("hiv", "sti", "region"), suffix = c("", "_tw"))"""
    a = res["results"][res["results"]["sample"] == res["main_sample"]]
    b = res["results_twfe"]
    b = b[b["sample"] == res["main_sample"]]
    keep = ["hiv", "sti", "region", "slope", "ci_l", "ci_u", "df", "counties"]
    t = a.merge(b[keep].rename(columns={k: f"{k}_tw" for k in ("slope", "ci_l", "ci_u", "df", "counties")}),
                on=["hiv", "sti", "region"], how="left")
    t = t.merge(res["robustness"][["hiv", "sti", "region", "slope_no_fe", "slope_county_fe", "loo_min", "loo_max",
                                   "loo_county"]], on=["hiv", "sti", "region"], how="left")
    t["sig"] = [excludes_zero(lo, hi) for lo, hi in zip(t["ci_l"], t["ci_u"])]
    t["sig_tw"] = [excludes_zero(lo, hi) for lo, hi in zip(t["ci_l_tw"], t["ci_u_tw"])]
    t["base_hiv"] = [base_rate(res, r, h) for r, h in zip(t["region"], t["hiv"])]
    t["base_sti"] = [base_rate(res, r, s) for r, s in zip(t["region"], t["sti"])]
    t["rate_diff"] = PER * t["slope"] * t["base_hiv"] / t["base_sti"]
    order = {r: i for i, r in enumerate(res["cfg"].regions)}
    t["_o"] = list(zip(t["region"].map(order), t["hiv"].map({h: i for i, h in enumerate(HIVS)}),
                       t["sti"].map({s: i for i, s in enumerate(STI_ORDER)})))
    return t.sort_values("_o").drop(columns="_o").reset_index(drop=True)


def clearest(res: dict) -> pd.Series:
    """The design with the smallest p among those whose interval excludes zero (the one F['ex_sig'] names).
    # R: results |> filter(ci_l > 0 | ci_u < 0) |> slice_min(p)"""
    t = design_table(res)
    s = t[t["sig"]]
    return (s if len(s) else t).sort_values("p").iloc[0]


def design_name(res: dict, row) -> str:
    """'R3 Central, HIV diagnoses on gonorrhea'."""
    return f"{res['cfg'].region_label(row['region'])}, {LABEL[row['hiv']]} on {low(LABEL[row['sti']])}"


def design_explorer(res: dict, start: pd.Series | None = None) -> go.Figure:
    """One figure, a dropdown over every design: its county-year points (both indexes as differences from the region's mean
    that year; ringed when the HIV count was imputed) with the slope line through the origin, and a title that gives the
    slope, interval, counties, partial R2 and the county-and-year slope.
    # R: plotly::plot_ly(...) |> plotly::layout(updatemenus = list(list(buttons = ...)))"""
    t = design_table(res)
    start = clearest(res) if start is None else start
    cfg = res["cfg"]
    fig, titles, labels, first = go.Figure(), [], [], 0
    for _, r in t.iterrows():
        d = si.scatter_points(res, r["hiv"], r["sti"], r["region"])
        if d.empty:
            continue
        k = len(labels)
        if (r["region"], r["hiv"], r["sti"]) == (start["region"], start["hiv"], start["sti"]):
            first = k
        col = REGION_COLORS.get(r["region"], "#555555")
        hover = (d["county"] + ", " + d["year"].astype(str)).tolist()
        for flag, name, sym in ((False, "Published count", "circle"), (True, "Imputed count (was suppressed)",
                                                                       "circle-open")):
            e = d[d["imputed"] == flag]
            fig.add_trace(go.Scatter(
                x=e["x"].round(3), y=e["y"].round(3), mode="markers", name=name, visible=(k == first),
                text=[hover[i] for i in e.index], showlegend=(k == first),
                marker=dict(color=col if not flag else "black", symbol=sym, size=6 if not flag else 8,
                            opacity=0.55 if not flag else 1, line=dict(width=1.6 if flag else 0, color="black")),
                hovertemplate="%{text}<br>STI index vs region that year: %{x:+.2f}<br>HIV index vs region that year: "
                              "%{y:+.2f}<extra></extra>"))
        xs = np.array([d["x"].min(), d["x"].max()])
        fig.add_trace(go.Scatter(x=xs, y=r["slope"] * xs, mode="lines", name="Slope", visible=(k == first),
                                 showlegend=(k == first), line=dict(color="black", width=2),
                                 hovertemplate=f"slope {r['slope']:.2f}<extra></extra>"))
        tw = (f"county-and-year slope {r['slope_tw']:.2f} [{r['ci_l_tw']:.2f}, {r['ci_u_tw']:.2f}]"
              if np.isfinite(r["slope_tw"]) else "no county-and-year estimate")
        titles.append(f"<b>{design_name(res, r)}</b><br>slope {r['slope']:.2f}, 95% interval [{r['ci_l']:.2f}, "
                      f"{r['ci_u']:.2f}], {int(r['counties'])} counties, partial R² {r['r2_partial']:.2f}<br>{tw}")
        labels.append(f"{cfg.region_label(r['region'])} | {LABEL[r['hiv']]} on {low(LABEL[r['sti']])}")
    n = len(labels)
    # `first` is known only after the loop (it can be set after design 0 was added), so set what shows here: the
    # three traces of the starting design. Hidden traces stay out of the legend, so every design keeps its legend.
    for j, tr in enumerate(fig.data):
        tr.visible, tr.showlegend = j // 3 == first, True
    buttons = []
    for k in range(n):
        vis = [j // 3 == k for j in range(3 * n)]
        buttons.append(dict(label=labels[k], method="update", args=[{"visible": vis}, {"title.text": titles[k]}]))
    fig.update_layout(
        title=dict(text=titles[first], x=0.01, xanchor="left", y=0.97, yanchor="top", font=dict(size=13)),
        updatemenus=[dict(type="dropdown", buttons=buttons, active=first, x=0.0, xanchor="left", y=1.30,
                          yanchor="top", showactive=True)],
        xaxis=dict(title=f"STI index minus the region's mean that year (index points; 1 = region's {cfg.base_year} mean)",
                   zeroline=True, zerolinewidth=1.4),
        yaxis=dict(title="HIV index minus the region's mean that year", zeroline=True, zerolinewidth=1.4),
        width=900, height=600, margin=dict(t=170, b=60), legend=dict(orientation="h", y=-0.14))
    return menu_header(fig)


def dumbbell(res: dict) -> go.Figure:
    """Every design's year-effects slope (dot) and county-and-year slope (diamond), each with its 95% interval; buttons
    switch between HIV diagnoses and HIV prevalence. Filled marks are intervals that exclude zero.
    # R: ggplot2::geom_pointrange(position = position_dodge(0.4)) + facet_wrap(~ hiv)"""
    t = design_table(res)
    cfg = res["cfg"]
    fig = go.Figure()
    ticks = {}
    for hiv in HIVS:
        d = t[t["hiv"] == hiv].reset_index(drop=True)
        d = d.iloc[::-1].reset_index(drop=True)            # first design at the top
        y = np.arange(len(d), dtype=float)
        ticks[hiv] = (list(y), [f"{cfg.region_label(r)}, {low(LABEL[s])}" for r, s in zip(d["region"], d["sti"])])
        for name, off, sym, slope, lo, hi, sg, col in (
                ("Year effects only", 0.17, "circle", d["slope"], d["ci_l"], d["ci_u"], d["sig"], "#1f4e79"),
                ("County and year effects", -0.17, "diamond", d["slope_tw"], d["ci_l_tw"], d["ci_u_tw"], d["sig_tw"],
                 "#c0504d")):
            fig.add_trace(go.Scatter(
                x=slope, y=y + off, mode="markers", name=name, visible=(hiv == HIVS[0]), legendgroup=name,
                showlegend=(hiv == HIVS[0]),
                error_x=dict(type="data", symmetric=False, array=(hi - slope).fillna(0), arrayminus=(slope - lo).fillna(0),
                             color=col, thickness=1.6, width=3),
                marker=dict(symbol=sym, size=9, color=[col if s else "white" for s in sg],
                            line=dict(color=col, width=1.8)),
                customdata=np.c_[lo, hi],
                hovertemplate="%{text}<br>slope %{x:.2f}, 95% interval [%{customdata[0]:.2f}, %{customdata[1]:.2f}]"
                              f"<extra>{name}</extra>",
                text=[f"{cfg.region_label(r)}, {LABEL[hiv]} on {low(LABEL[s])}" for r, s in zip(d["region"], d["sti"])]))
    buttons = [dict(label=LABEL[h], method="update",
                    args=[{"visible": [j // 2 == i for j in range(2 * len(HIVS))]},
                          {"yaxis.tickvals": ticks[h][0], "yaxis.ticktext": ticks[h][1],
                           "title.text": f"{LABEL[h]}: slope of the HIV index on the STI index, with two sets of fixed "
                                         "effects"}]) for i, h in enumerate(HIVS)]
    fig.update_layout(
        title=dict(text=f"{LABEL[HIVS[0]]}: slope of the HIV index on the STI index, with two sets of fixed effects",
                   x=0.01, xanchor="left", y=0.97, yanchor="top", font=dict(size=13)),
        updatemenus=[dict(type="buttons", direction="right", buttons=buttons, active=0, x=0.0, xanchor="left", y=1.14,
                          yanchor="top", showactive=True)],
        xaxis=dict(title="Slope (HIV index points per STI index point); filled mark = interval excludes zero",
                   zeroline=True, zerolinecolor="black", zerolinewidth=1.4),
        yaxis=dict(tickvals=ticks[HIVS[0]][0], ticktext=ticks[HIVS[0]][1], automargin=True),
        width=900, height=560, margin=dict(t=120, b=60), legend=dict(orientation="h", y=-0.14))
    return menu_header(fig)


def describe(res: dict, region: str, hiv: str, sti: str) -> list[str]:
    """The practice cell's printout: the slope and interval, whether it excludes zero, the translation into rates per
    100,000, the county-and-year slope, the leave-one-county-out range and the most influential county, and a sentence a
    researcher could write. Accepts 'R3' (the code) for `region`.
    # R: cat(sprintf(...), sep = "\\n")"""
    cfg = res["cfg"]
    t = design_table(res)
    q = t[(t["region"] == region) & (t["hiv"] == hiv) & (t["sti"] == sti)]
    if q.empty:
        miss = res["missing"]
        why = miss[(miss["hiv"] == hiv) & (miss["sti"] == sti) & (miss["region"] == region)]
        return [f"No estimate for this design: {why['reason'].iat[0] if len(why) else 'region, HIV measure or STI not recognised'}."]
    r = q.iloc[0]
    reg, h, s, b = cfg.region_label(region), LABEL[hiv], low(LABEL[sti]), cfg.base_year
    sig = r["sig"]
    out = [f"Design: {reg}, {h} on {s}  ({int(r['counties'])} counties, {int(r['n'])} county-years, "
           f"indexes relative to {b}).",
           f"Slope {r['slope']:.2f} index points of HIV per index point of STI; 95% interval [{r['ci_l']:.2f}, "
           f"{r['ci_u']:.2f}] (CR2, df {r['df']:.1f}); partial R² {r['r2_partial']:.2f}.",
           f"The interval {'excludes' if sig else 'includes'} zero: "
           + ("chance alone is an unlikely explanation for the association, within this region and year." if sig else
              "the data cannot tell a positive from a negative association."),
           f"In rates: one index point of {h} is {r['base_hiv']:.1f} per 100,000 (the region's {b} mean) and one index "
           f"point of {s} is {r['base_sti']:.1f} per 100,000. So {PER} more {s} cases per 100,000 goes with an "
           f"{h} rate that is {r['rate_diff']:.1f} per 100,000 {'higher' if r['rate_diff'] >= 0 else 'lower'} "
           f"(interval {PER * r['ci_l'] * r['base_hiv'] / r['base_sti']:.1f} to "
           f"{PER * r['ci_u'] * r['base_hiv'] / r['base_sti']:.1f})."]
    if np.isfinite(r["slope_tw"]):
        out.append(f"With county and year effects: slope {r['slope_tw']:.2f}, 95% interval [{r['ci_l_tw']:.2f}, "
                   f"{r['ci_u_tw']:.2f}], {'excludes' if r['sig_tw'] else 'includes'} zero"
                   + ("" if np.sign(r["slope_tw"]) == np.sign(r["slope"]) else "; the sign is opposite")
                   + (". The association is between counties more than within them." if sig and not r["sig_tw"] else "."))
    if np.isfinite(r["loo_min"]):
        flips = r["loo_min"] < 0 < r["loo_max"]
        out.append(f"Dropping one county at a time, the slope runs from {r['loo_min']:.2f} to {r['loo_max']:.2f}; the most "
                   f"influential county is {r['loo_county']}"
                   + ("; dropping one county can change the sign." if flips else "; the sign never changes."))
    out.append("")
    out.append(
        f"Sentence: \"In {reg}, relative to {b}, county-years with a higher {s} index than the region's other counties that "
        f"year {'also had' if sig and r['slope'] > 0 else 'had'} an HIV {h.replace('HIV ', '')} index "
        f"{abs(r['slope']):.2f} points {'higher' if r['slope'] >= 0 else 'lower'} per index point (95% interval "
        f"{r['ci_l']:.2f} to {r['ci_u']:.2f}; {int(r['counties'])} counties)"
        + ("." if sig else ", an interval that includes zero.") + " This describes an association, not an effect.\"")
    return out
