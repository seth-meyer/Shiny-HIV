"""
scripts/manual_pages/fig_index_models.py -- figure and table helpers for manual page 7 (STI Index III: yearly models,
the prediction check and the report). Every helper reads the cached California runs (the notebook's `cache`), and the
interactive figures use only Plotly menus and sliders.

# R: plotly::plot_ly() |> plotly::layout(updatemenus = ..., sliders = ...) over data frames built from the cached runs
"""
from __future__ import annotations

from .common import menu_header
import numpy as np
import pandas as pd
import plotly.graph_objects as go

from stif.config import LABEL, REGION_COLORS

HIV = ("hiv_prevalence", "hiv_diagnoses")
STI = ("gonorrhea", "chlamydia", "syphilis")
STI_COLOR = {"gonorrhea": "#c28a2c", "chlamydia": "#4a8f7a", "syphilis": "#8c5fa8"}
INK, MUTED = "#2b2b2b", "#8a8a85"


def _label(cache, region: str) -> str:
    return cache["run"]["cfg"].region_label(region)


def series(cache, region: str) -> pd.DataFrame:
    """The region's yearly index series of the run (one row per year, one column per measure).
    # R: tidyr::pivot_wider(region_index |> filter(region == r), names_from = disease, values_from = w_bar)"""
    ri = cache["run"]["res"]["region_index"]
    return ri[ri["region"] == region].pivot(index="year", columns="disease", values="w_bar").sort_index()


def rolling_fig(cache) -> go.Figure:
    """Index LASSO, Section 2, year by year: a dropdown over HIV measure x region shows the observed HIV index and, for
    each test year, the last value observed, LASSO's forecast and the regression benchmark's. Each forecast uses
    earlier years only.
    # R: ggplot(fc, aes(year, value, colour = method)) + geom_line(), one plot per design behind a dropdown"""
    res, cfg = cache["lasso_res"], cache["run"]["cfg"]
    fits, fc = res["section2"]["fits"], res["section2"]["forecasts"]
    combos = [(q.region, q.measure) for q in fits.itertuples() if q.n_forecasts > 0]
    fig, buttons, titles = go.Figure(), [], []
    for k, (r, h) in enumerate(combos):
        s = series(cache, r)[h].dropna()
        d = fc[(fc["region"] == r) & (fc["measure"] == h)]
        f = fits[(fits["region"] == r) & (fits["measure"] == h)].iloc[0]
        for x, y, name, color, width in (
                (s.index, s, f"{LABEL[h]} index (observed)", INK, 2.5),
                (d["year"], d["naive"], "Last value observed (naive)", MUTED, 1.8),
                (d["year"], d["lasso"], "LASSO", REGION_COLORS[r], 2.2),
                (d["year"], d["ols"], "Regression benchmark", "#7a5195", 1.5)):
            fig.add_trace(go.Scatter(x=x, y=y, mode="lines+markers", name=name, visible=k == 0,
                                     line=dict(color=color, width=width, dash=None if width == 2.5 else "dot"),
                                     hovertemplate="%{x}: %{y:.2f}<extra>" + name + "</extra>"))
        titles.append(f"{_label(cache, r)}, {LABEL[h]}: typical error {f['rmse_naive']:.3f} last value, "
                      f"{f['rmse_lasso']:.3f} LASSO, {f['rmse_ols']:.3f} benchmark")
        mask = [i // 4 == k for i in range(4 * len(combos))]
        buttons.append(dict(label=f"{r} {LABEL[h]}", method="update", args=[{"visible": mask},
                                                                           {"title.text": titles[-1]}]))
    fig.update_layout(title=dict(text=titles[0], font=dict(size=13)), height=440, hovermode="x unified",
                      xaxis_title="Year", yaxis_title=f"Index (1 = region's {cfg.base_year} average)",
                      margin=dict(l=60, r=20, t=110, b=50), legend=dict(orientation="h", y=-0.2),
                      paper_bgcolor="rgba(0,0,0,0)",
                      updatemenus=[dict(buttons=buttons, direction="down", x=0, xanchor="left", y=1.24,
                                        yanchor="top", showactive=True)])
    return menu_header(fig)


def trend_correlations(cache) -> pd.DataFrame:
    """Correlation of each index with the calendar year, by region, over the years both HIV and the STIs are
    observed: how strongly each series simply trends. Hover-free table; read across a row to see the series share a direction.
    # R: sapply(series, cor, y = year)"""
    cfg = cache["run"]["cfg"]
    a, b = 2008, 2023
    rows = []
    for r in cfg.regions:
        s = series(cache, r).loc[a:b]
        rows.append({"Region": _label(cache, r), **{LABEL[m]: float(np.corrcoef(s.index, s[m])[0, 1])
                                                    for m in (*HIV, *STI)}})
    return pd.DataFrame(rows)


def skill_slider_fig() -> go.Figure:
    """A teaching figure, no data: persistence has a typical error of 1.0 (in any unit); slide the model's typical error
    and read the skill = 1 - model / persistence and what it means.
    # R: skill <- 1 - rmse_model / rmse_persistence"""
    ratios = [round(0.5 + 0.05 * i, 2) for i in range(0, 17)]       # 0.50 ... 1.30

    def words(x):
        s = 1 - x
        if abs(s) < 0.005:
            return "skill 0.00: the model is no better than carrying last year forward"
        if s > 0:
            return f"skill {s:+.2f}: the model's typical error is {s:.0%} smaller than persistence's"
        return f"skill {s:+.2f}: the model's typical error is {-s:.0%} larger than persistence's (worse)"

    def col(x):
        return "#3f7f5f" if x < 1 else ("#8a8a85" if x == 1 else "#b5483a")

    fig = go.Figure(go.Bar(x=["Persistence (last year's value)", "The model"], y=[1.0, 1.0], width=0.45,
                           marker_color=[MUTED, col(1.0)], text=["1.00", "1.00"], textposition="outside",
                           hovertemplate="%{x}: typical error %{y:.2f}<extra></extra>"))
    steps = [dict(method="update", label=f"{x:.2f}",
                  args=[{"y": [[1.0, x]], "text": [["1.00", f"{x:.2f}"]], "marker.color": [[MUTED, col(x)]]},
                        {"annotations[0].text": words(x)}]) for x in ratios]
    start = ratios.index(1.0)
    fig.update_layout(
        height=380, yaxis=dict(title="Typical prediction error (RMSE), relative", range=[0, 1.6]),
        annotations=[dict(text=words(1.0), x=0.5, y=1.02, xref="paper", yref="paper", showarrow=False,
                          font=dict(size=14))],
        sliders=[dict(active=start, steps=steps, x=0.1, len=0.8, y=-0.08,
                      currentvalue=dict(prefix="Model's typical error / persistence's typical error = "))],
        margin=dict(l=60, r=20, t=50, b=90), paper_bgcolor="rgba(0,0,0,0)")
    return fig


def performance_bars_fig(cache) -> go.Figure:
    """Index performance by design: a dropdown over region x HIV measure shows, for each of the three STIs, the
    typical one-year-ahead error (RMSE, per 100,000) of persistence and of the model, unweighted and population-
    weighted, with the skill printed on the model's bar. Weighted errors weight each county-year by population, so
    compare the model with persistence inside one weighting, not across.
    # R: ggplot(pc, aes(sti, rmse, fill = kind)) + geom_col(position = "dodge") + facet_wrap(~ weighting)"""
    pc, cfg = cache["run"]["pc"], cache["run"]["cfg"]
    combos = [(r, h) for h in HIV for r in cfg.regions]
    kinds = [("unweighted", "naive", "Persistence, unweighted", "#b9b9b2"),
             ("unweighted", "model", "Model, unweighted", "#3a5f8a"),
             ("population-weighted", "naive", "Persistence, population-weighted", "#d8d6cc"),
             ("population-weighted", "model", "Model, population-weighted", "#8fb0d6")]
    fig = go.Figure()
    buttons = []
    for k, (r, h) in enumerate(combos):
        for w, kind, name, color in kinds:
            q = pc[(pc["region"] == r) & (pc["hiv"] == h) & (pc["weighting"] == w)].set_index("sti").reindex(STI)
            y = q["rmse_naive" if kind == "naive" else "rmse_model"]
            text = [f"skill {s:+.2f}" if kind == "model" and np.isfinite(s) else "" for s in q["skill"]]
            fig.add_trace(go.Bar(x=[LABEL[j] for j in STI], y=y, name=name, marker_color=color, visible=k == 0,
                                 text=text, textposition="outside",
                                 hovertemplate="%{x}: typical error %{y:.2f} per 100,000<extra>" + name + "</extra>"))
        mask = [False] * (len(combos) * 4)
        mask[k * 4:k * 4 + 4] = [True] * 4
        buttons.append(dict(label=f"{r} {LABEL[h]}", method="update", args=[{"visible": mask}]))
    fig.update_layout(barmode="group", height=420, yaxis_title="Typical one-year-ahead error, per 100,000 (RMSE)",
                      xaxis_title="STI index added to last year's HIV index", margin=dict(l=60, r=20, t=70, b=60),
                      legend=dict(orientation="h", y=-0.28), paper_bgcolor="rgba(0,0,0,0)",
                      updatemenus=[dict(buttons=buttons, direction="down", x=0, xanchor="left", y=1.18,
                                        yanchor="top", showactive=True)])
    return menu_header(fig)


def lasso_summary(cache, region: str, hiv: str) -> str:
    """Both sections of Index LASSO for one region and HIV measure, in sentences (the practice cell's output).
    # R: cat(script_lines(section1), script_lines(section2), sep = "\\n")"""
    from stif import index_lasso as il
    res = cache["lasso_res"]
    lab = _label(cache, region)
    pick = lambda sec, j: next(x for x in il.script_lines(res, sec, j) if x.startswith(lab + ":"))      # noqa: E731
    return "\n".join(["Section 1, the lags selected:", *[f"  {pick(1, j)}" for j in (hiv, *STI)],
                      "Section 2, the HIV index on those lags:", f"  {pick(2, hiv)}"])


def skill_summary(cache, region: str, hiv: str, sti: str) -> str:
    """A design's skill both ways, with a sentence interpreting each (the practice cell's output).
    # R: 1 - rmse_model / rmse_naive, per weighting"""
    pc, cfg = cache["run"]["pc"], cache["run"]["cfg"]
    q = pc[(pc["region"] == region) & (pc["hiv"] == hiv) & (pc["sti"] == sti)].set_index("weighting")
    lab = _label(cache, region)
    a, b = cfg.eval_years
    out = [f"{lab}, HIV {LABEL[hiv].replace('HIV ', '')} predicted from last year's HIV index and last year's "
           f"{LABEL[sti]} index, forecast years {a}-{b}."]
    for w in ("unweighted", "population-weighted"):
        if w not in q.index:
            out.append(f"{w}: no estimate.")
            continue
        r = q.loc[w]
        s = r["skill"]
        verdict = ("better than persistence" if s > 0.005 else "no better than persistence" if s > -0.005 else
                   "worse than persistence")
        out.append(f"{w}: typical error {r['rmse_model']:.2f} per 100,000 for the model, {r['rmse_naive']:.2f} for "
                   f"persistence, over {int(r['n'])} county-years: skill {s:+.3f}, {verdict}"
                   + (f" (the model's typical error is {s:.1%} smaller)." if s > 0.005 else
                      f" (the model's typical error is {-s:.1%} larger)." if s < -0.005 else "."))
    if {"unweighted", "population-weighted"} <= set(q.index):
        d = q.loc["population-weighted", "skill"] - q.loc["unweighted", "skill"]
        out.append("Weighting counties by population " + ("raises" if d > 0 else "lowers") + f" the skill by {abs(d):.3f}: "
                   "the model does " + ("relatively better" if d > 0 else "relatively worse") + " when large counties "
                   "count for more.")
    return "\n".join(out)
