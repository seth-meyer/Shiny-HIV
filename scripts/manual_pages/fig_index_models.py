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


def fit_and_trends_fig(cache) -> go.Figure:
    """Index OLS, one point per year: a dropdown over region x HIV measure shows that region's yearly HIV index
    (dots), the value the three-STI model fits for each year (line) and the three STI indexes (thin lines). The
    year the STI values are forecasts is shaded; the dotted line is the base year, where every regional index is 1.
    # R: ggplot(d, aes(year, value, colour = series)) + geom_line() + facet by dropdown (plotly::layout updatemenus)"""
    o, run = cache["ols_res"], cache["run"]
    cfg = run["cfg"]
    fits, pts = o["fits"], o["points"]
    combos = [(r, h) for h in HIV for r in cfg.regions]
    fig = go.Figure()
    buttons = []
    n_tr = 5
    for k, (r, h) in enumerate(combos):
        s = series(cache, r)
        p = pts[(pts["family"] == "own") & (pts["hiv"] == h) & (pts["region"] == r)].sort_values("year")
        vis = k == 0
        fig.add_trace(go.Scatter(x=p["year"], y=p["y"], mode="lines+markers", name=f"{LABEL[h]} index (observed)",
                                 visible=vis, line=dict(color=INK, width=2), marker=dict(size=7),
                                 hovertemplate="%{x}: %{y:.2f}<extra>observed</extra>"))
        fig.add_trace(go.Scatter(x=p["year"], y=p["yhat"], mode="lines", name="fitted by the three STI indexes",
                                 visible=vis, line=dict(color=REGION_COLORS[r], width=3, dash="dash"),
                                 hovertemplate="%{x}: %{y:.2f}<extra>fitted</extra>"))
        for j in STI:
            fig.add_trace(go.Scatter(x=s.index, y=s[j], mode="lines", name=f"{LABEL[j]} index", visible=vis,
                                     line=dict(color=STI_COLOR[j], width=1.3),
                                     hovertemplate="%{x}: %{y:.2f}<extra>" + LABEL[j] + "</extra>"))
        f = fits[(fits["family"] == "own") & (fits["hiv"] == h) & (fits["region"] == r)].iloc[0]
        title = (f"{_label(cache, r)}, {LABEL[h]}: R² {f['r2']:.2f}, F-test p "
                 f"{'< 0.001' if f['p_F'] < 0.001 else '= ' + format(f['p_F'], '.3f')}, Durbin-Watson {f['dw']:.2f}, "
                 f"{int(f['n'])} yearly values")
        mask = [False] * (len(combos) * n_tr)
        for i in range(n_tr):
            mask[k * n_tr + i] = True
        buttons.append(dict(label=f"{r} {LABEL[h]}", method="update",
                            args=[{"visible": mask}, {"title.text": title}]))
        if k == 0:
            first_title = title
    base = cfg.base_year
    fig.add_hline(y=1, line_dash="dot", line_color=MUTED)
    fig.add_vline(x=base, line_dash="dot", line_color=MUTED, annotation_text=f"base year {base}",
                  annotation_position="top left")
    for y in o["estimated_years"]:
        fig.add_vrect(x0=y - 0.5, x1=y + 0.5, fillcolor=MUTED, opacity=0.15, line_width=0,
                      annotation_text="STI forecast", annotation_position="top left")
    fig.update_layout(title=dict(text=first_title, font=dict(size=13)), height=470, hovermode="x unified",
                      xaxis_title="Year", yaxis_title=f"Index (1 = region's {base} average)",
                      margin=dict(l=60, r=20, t=110, b=50), legend=dict(orientation="h", y=-0.2),
                      paper_bgcolor="rgba(0,0,0,0)",
                      updatemenus=[dict(buttons=buttons, direction="down", x=0, xanchor="left", y=1.22,
                                        yanchor="top", showactive=True)])
    return menu_header(fig)


def levels_vs_changes(cache) -> pd.DataFrame:
    """For each primary Index OLS design: R² of the yearly regression (levels, as in the Index OLS table) and R² of the
    same regression on year-to-year changes (each index minus the year before). A fit that comes from shared upward
    trends loses most of its R² once the trends are removed. The changes regression is computed here, from the run's
    regional series, with the same window as Index OLS.
    # R: summary(lm(diff(hiv) ~ diff(gon) + diff(chl) + diff(syp)))$r.squared"""
    o, cfg = cache["ols_res"], cache["run"]["cfg"]
    a, b = o["cfg"].years
    fits = o["fits"]
    rows = []
    for h in HIV:
        for r in cfg.regions:
            s = series(cache, r).loc[a:b]
            d = s.diff().dropna()
            X = np.column_stack([np.ones(len(d)), d[list(STI)].to_numpy()])
            y = d[h].to_numpy()
            beta, *_ = np.linalg.lstsq(X, y, rcond=None)
            e = y - X @ beta
            r2c = 1 - float(e @ e) / float(((y - y.mean()) ** 2).sum())
            f = fits[(fits["family"] == "own") & (fits["hiv"] == h) & (fits["region"] == r)].iloc[0]
            rows.append({"region": r, "hiv": h, "design": f"{r} {LABEL[h]}", "r2_levels": float(f["r2"]),
                         "r2_changes": r2c, "n_changes": len(d)})
    return pd.DataFrame(rows)


def levels_vs_changes_fig(cache) -> go.Figure:
    """Grouped bars: R² of the yearly regression in levels beside R² on year-to-year changes, one pair per design.
    # R: ggplot(d, aes(design, r2, fill = kind)) + geom_col(position = "dodge")"""
    d = levels_vs_changes(cache)
    fig = go.Figure()
    fig.add_bar(x=d["design"], y=d["r2_levels"], name="Yearly values (the Index OLS table)", marker_color=INK,
                hovertemplate="%{x}<br>R² of yearly values %{y:.2f}<extra></extra>")
    fig.add_bar(x=d["design"], y=d["r2_changes"], name="Year-to-year changes (trend removed)", marker_color="#c9a227",
                hovertemplate="%{x}<br>R² of year-to-year changes %{y:.2f}<extra></extra>")
    fig.update_layout(barmode="group", height=380, yaxis=dict(title="R²", range=[0, 1]), margin=dict(l=60, r=20, t=20, b=90),
                      legend=dict(orientation="h", y=1.12), paper_bgcolor="rgba(0,0,0,0)")
    return fig


def trend_correlations(cache) -> pd.DataFrame:
    """Correlation of each index with the calendar year, by region, over the Index OLS window: how strongly each series
    simply trends. Hover-free table; read across a row to see the series share a direction.
    # R: sapply(series, cor, y = year)"""
    cfg = cache["run"]["cfg"]
    a, b = cache["ols_res"]["cfg"].years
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


def ols_summary(cache, region: str, hiv: str) -> str:
    """The Index OLS fit of one region and HIV measure, in sentences (the practice cell's output).
    # R: broom::glance(lm(...)); car::durbinWatsonTest(); car::vif()"""
    o = cache["ols_res"]
    f = o["fits"][(o["fits"]["family"] == "own") & (o["fits"]["hiv"] == hiv) & (o["fits"]["region"] == region)]
    if f.empty:
        return f"No Index OLS estimate for {region}, {LABEL[hiv]}."
    f = f.iloc[0]
    c = o["coefs"][(o["coefs"]["family"] == "own") & (o["coefs"]["hiv"] == hiv) & (o["coefs"]["region"] == region)]
    c = c[c["term"] != "const"]
    lab = _label(cache, region)
    pF = "< 0.001" if f["p_F"] < 0.001 else f"= {f['p_F']:.3f}"
    lines = [f"{lab}, {LABEL[hiv]} index on the gonorrhea, chlamydia and syphilis indexes, {int(f['n'])} yearly values "
             f"({int(f['first_year'])}-{int(f['last_year'])}), {int(f['df'])} residual degrees of freedom.",
             f"R² = {f['r2']:.2f}: the three indexes together account for {f['r2']:.0%} of the yearly ups and downs "
             f"of the HIV index. F-test p {pF}.",
             "Single coefficients: " + "; ".join(f"{LABEL[t]} {e:+.2f} (p = {p:.3f})" for t, e, p in
                                                  zip(c["term"], c["est"], c["p"])) + "."]
    sig = int((c["p"] < 0.05).sum())
    if f["p_F"] < 0.05 and sig == 0:
        lines.append("The F-test is significant but no single coefficient is: the three indexes move together, so "
                     "together they track the HIV index but none can be singled out.")
    elif f["p_F"] < 0.05:
        lines.append(f"The F-test is significant and {sig} of the 3 coefficients {'is' if sig == 1 else 'are'} "
                     "individually significant: read them with the overlap in mind.")
    else:
        lines.append("The F-test is not significant: with this few yearly values, the three indexes do not clearly "
                     "track this HIV index.")
    lines.append(f"Largest VIF {f['vif']:.1f}" + (" (above 10: the indexes overlap strongly)." if f["vif"] > 10 else ".")
                 + f" Durbin-Watson {f['dw']:.2f}"
                 + (" (far from 2: yearly leftovers follow each other, so the standard errors are too small)."
                    if abs(f["dw"] - 2) > 1 else " (near 2: no strong sign of that problem)."))
    return "\n".join(lines)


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
