"""
scripts/manual_pages/fig_forecasts.py -- the teaching figures of the Forecasts page (page 8): they redraw the cached
back-test (c["fctx"], the run behind configuration F["h_fc"]) with dropdowns and sliders. Nothing is refitted.

  rolling_origin_figure   a slider over the forecast year: which years trained the model, which year was forecast
  backtest_explorer       a dropdown over the selected counties: published rates, each model's rolling forecasts with
                          95% intervals, the naive forecast, and each model's back-test RMSE in the title
  small_county_figure     each county's back-test RMSE against its average yearly cases (why small counties are hard)
  coef_explorer           a dropdown over the forecast year: standardized coefficients of the three models
  scored_errors           forecasts joined to published rates, scored as the app scores them (years <= data-through)

# R: plotly::plot_ly() with plotly::layout(updatemenus = ..., sliders = ...); the scoring is dplyr::inner_join() of the
#    forecasts to the published rates, then sqrt(mean(err^2)) by model.
"""
from __future__ import annotations

from .common import menu_header
import numpy as np
import pandas as pd
import plotly.graph_objects as go

from stif import forecast as fc
from stif.config import MIN_TRAIN_YEARS, MODEL_COLORS, NAIVE

OFFSET = {"Ridge": -0.18, "LASSO": -0.06, "Elastic net": 0.06, NAIVE: 0.18}      # years; keeps intervals apart
GREY = "#77756f"


def scored_errors(ctx: dict, through: int | None = None) -> pd.DataFrame:
    """Every forecast made for a year up to `through` (default: the run's data-through year) joined to the published
    rate of that county-year, with err_log = forecast - log(1 + published rate). County-years the app does not score
    (no published value, or a model that did not forecast) are left out, exactly as stif/forecast.py does.
    # R: dplyr::inner_join(preds, published, by = c("fips", "year")) |> dplyr::mutate(err_log = pred_log - log1p(rate))"""
    yt = ctx["year_t"] if through is None else through
    p = ctx["bt"]["preds"]
    return fc.backtest_errors(p[p["year"] <= yt], ctx["actual"])


def county_scores(ctx: dict, through: int | None = None) -> pd.DataFrame:
    """RMSE on the log(1 + rate) scale for every (fips, model): rows are counties, columns the models and the naive.
    # R: err |> dplyr::group_by(fips, model) |> dplyr::summarise(rmse = sqrt(mean(err_log^2)))"""
    e = scored_errors(ctx, through)
    return e.groupby(["fips", "model"])["err_log"].apply(lambda s: float(np.sqrt(np.mean(s ** 2)))).unstack("model")


def _published(ctx: dict, fips: str) -> pd.Series:
    a = ctx["actual"]
    a = a[(a["fips"] == fips) & a["rate"].notna()]
    return a.set_index("year")["rate"].sort_index()


def rolling_origin_figure(ctx: dict, fips: str | None = None, model: str | None = None) -> go.Figure:
    """Slider over the forecast year T for one county. Dark blue dots: the county's years the model trained on (the
    model also trains on every other county of the pool, which is not drawn). Pale dots: earlier years used only as
    inputs (the five lags of the first training year). Grey dots: years after T-1, which the model has not seen. Orange
    diamond: the forecast for T with its 95% interval; black ring: the published rate for T.
    # R: plotly::plot_ly() |> plotly::layout(sliders = list(...)) with one visible trace set per forecast year"""
    fips = fips or ctx["county"]
    model = model or ctx["pick"] or ctx["models"][0]
    name = ctx["names"].get(fips, fips)
    pub = _published(ctx, fips)
    p = ctx["bt"]["preds"]
    pm, pn = p[(p["fips"] == fips) & (p["model"] == model)].set_index("year"), \
        p[(p["fips"] == fips) & (p["model"] == NAIVE)].set_index("year")
    first_fc, last_fc = ctx["bt"]["first_forecast"], ctx["bt"]["last_forecast"]
    first_target = first_fc - MIN_TRAIN_YEARS
    years = list(range(first_fc, last_fc + 1))
    fig = go.Figure()
    fig.add_trace(go.Scatter(x=pub.index, y=pub.values, mode="lines", line=dict(color="#c9c8c2", width=1.5),
                             hoverinfo="skip", showlegend=False))
    groups = []
    for T in years:
        trained = pub[(pub.index >= first_target) & (pub.index < T)]
        inputs = pub[pub.index < first_target]
        future = pub[pub.index > T]
        here = pub.get(T, np.nan)
        r = pm.loc[T]
        t = [
            go.Scatter(x=trained.index, y=trained.values, mode="markers", name="Years the model trained on",
                       marker=dict(color="#2a78d6", size=9), hovertemplate="%{x}: %{y:.1f} (trained on)<extra></extra>"),
            go.Scatter(x=inputs.index, y=inputs.values, mode="markers", name="Earlier years, used only as inputs",
                       marker=dict(color="#a9c7ee", size=9), hovertemplate="%{x}: %{y:.1f} (input only)<extra></extra>"),
            go.Scatter(x=future.index, y=future.values, mode="markers", name="Later years (not yet seen)",
                       marker=dict(color="#b9b8b1", size=7, symbol="x"),
                       hovertemplate="%{x}: %{y:.1f} (not yet seen)<extra></extra>"),
            go.Scatter(x=[T], y=[r["pred"]], mode="markers", name=f"{model} forecast for {T}",
                       marker=dict(color=MODEL_COLORS[model], size=14, symbol="diamond"),
                       error_y=dict(type="data", symmetric=False, array=[r["hi"] - r["pred"]],
                                    arrayminus=[r["pred"] - r["lo"]], color=MODEL_COLORS[model], thickness=2, width=8),
                       hovertemplate=f"forecast for {T}: {r['pred']:.1f} (95% {r['lo']:.1f} to {r['hi']:.1f})"
                                     "<extra></extra>"),
            go.Scatter(x=[T] if pd.notna(here) else [], y=[here] if pd.notna(here) else [], mode="markers",
                       name=f"Published {T}", marker=dict(color="rgba(0,0,0,0)", size=14,
                                                          line=dict(color="black", width=2)),
                       hovertemplate=f"published {T}: {here:.1f}<extra></extra>"),
        ]
        groups.append(t)
        for tr in t:
            fig.add_trace(tr)
    n = 1 + 5 * len(years)
    steps = []
    for i, T in enumerate(years):
        vis = [True] + [j // 5 == i for j in range(5 * len(years))]
        r, rn, here = pm.loc[T], pn.loc[T], pub.get(T, np.nan)
        seen = (f"published {here:.1f}" if pd.notna(here) else "no published value yet")
        title = (f"Forecast for {T} using only years before {T}: {model} {r['pred']:.1f} per 100,000 "
                 f"(95% interval {r['lo']:.1f} to {r['hi']:.1f}); naive {rn['pred']:.1f}; {seen}")
        shapes = [dict(type="rect", xref="x", yref="paper", x0=first_target - 0.5, x1=T - 0.5, y0=0, y1=1,
                       fillcolor="rgba(42,120,214,0.08)", line=dict(width=0), layer="below"),
                  dict(type="rect", xref="x", yref="paper", x0=T - 0.5, x1=T + 0.5, y0=0, y1=1,
                       fillcolor="rgba(235,104,52,0.12)", line=dict(width=0), layer="below")]
        steps.append(dict(label=str(T), method="update",
                          args=[{"visible": vis}, {"title.text": title, "shapes": shapes}]))
    start = years.index(ctx["year_t"] + 1) if ctx["year_t"] + 1 in years else 0
    fig.update_traces(visible=False)
    for k in range(n):
        fig.data[k].visible = k == 0 or (k - 1) // 5 == start
    fig.data[0].visible = True
    fig.update_layout(
        title=dict(text=steps[start]["args"][1]["title.text"], font=dict(size=13), x=0.01, xanchor="left"),
        shapes=steps[start]["args"][1]["shapes"], sliders=[dict(active=start, currentvalue=dict(prefix="Forecast year: "),
                                                                pad=dict(t=45), steps=steps)],
        xaxis=dict(title="Year", dtick=2), yaxis=dict(title=f"{name}: rate per 100,000", rangemode="tozero"),
        height=520, width=900, margin=dict(l=60, r=20, t=70, b=120), legend=dict(orientation="h", y=-0.28),
        plot_bgcolor="white")
    return fig


def backtest_explorer(ctx: dict) -> go.Figure:
    """Dropdown over the selected counties. Grey: published rates. Coloured dotted lines: each model's rolling
    one-year-ahead forecasts with 95% interval bars (nudged sideways so they do not overlap; hover shows the real
    year); grey dash-dot: the naive last-value forecast. Diamonds: the forecast for the year after the data-through
    year. The title lists each model's back-test RMSE (log scale) for the county shown.
    # R: plotly::plot_ly() |> plotly::layout(updatemenus = list(list(type = "dropdown", buttons = ...)))"""
    yt = ctx["year_t"]
    models = [m for m in ctx["models"] if (ctx["bt"]["preds"]["model"] == m).any()] + [NAIVE]
    sc = county_scores(ctx)
    p = ctx["bt"]["preds"]
    p = p[p["year"] <= yt + 1]
    basket = sorted(ctx["basket"], key=lambda f: ctx["names"].get(f, f))
    default = ctx["county"] if ctx["county"] in basket else basket[0]
    fig = go.Figure()
    owner, titles = [], {}
    for f in basket:
        pub = _published(ctx, f)
        fig.add_trace(go.Scatter(x=pub.index, y=pub.values, mode="lines+markers", name="Published rate",
                                 line=dict(color="#333333", width=2), marker=dict(size=6),
                                 hovertemplate="published %{x}: %{y:.1f}<extra></extra>", legendgroup="pub"))
        owner.append(f)
        for m in models:
            g = p[(p["fips"] == f) & (p["model"] == m)].sort_values("year")
            col = MODEL_COLORS[m]
            sym = ["diamond" if y == yt + 1 else "circle" for y in g["year"]]
            fig.add_trace(go.Scatter(
                x=g["year"] + OFFSET[m], y=g["pred"], mode="lines+markers", name=m, legendgroup=m,
                line=dict(color=col, width=1.2, dash="dashdot" if m == NAIVE else "dot"),
                marker=dict(color=col, size=7, symbol=sym),
                error_y=dict(type="data", symmetric=False, array=(g["hi"] - g["pred"]).to_numpy(),
                             arrayminus=(g["pred"] - g["lo"]).to_numpy(), color=col, thickness=1, width=2),
                text=[f"{m}: forecast for {y}: {a:.1f} (95% {lo:.1f} to {hi:.1f})"
                      for y, a, lo, hi in zip(g["year"], g["pred"], g["lo"], g["hi"])],
                hoverinfo="text"))
            owner.append(f)
        rm = ", ".join(f"{m} {sc.loc[f, m]:.3f}" for m in models if f in sc.index and m in sc.columns
                       and pd.notna(sc.loc[f, m]))
        titles[f] = f"<b>{ctx['names'].get(f, f)}</b>: back-test RMSE (log scale), {rm}"
    owner = np.array(owner)
    buttons = [dict(label=ctx["names"].get(f, f), method="update",
                    args=[{"visible": (owner == f).tolist()}, {"title.text": titles[f]}]) for f in basket]
    for k, f in enumerate(owner):
        fig.data[k].visible = bool(f == default)
    fig.update_layout(
        title=dict(text=titles[default], font=dict(size=13), x=0.01, xanchor="left"),
        updatemenus=[dict(type="dropdown", buttons=buttons, active=basket.index(default), x=0, y=1.18,
                          xanchor="left", yanchor="top")],
        xaxis=dict(title="Year", dtick=1), yaxis=dict(title="Rate per 100,000", rangemode="tozero"),
        height=540, width=900, margin=dict(l=60, r=20, t=110, b=40), plot_bgcolor="white",
        legend=dict(orientation="h", y=-0.12))
    return menu_header(fig)


def small_county_figure(ctx: dict, model: str | None = None) -> go.Figure:
    """One dot per county of the training pool: x = average cases a year in the scored years (log axis; a county with
    none is drawn at 0.3), y = back-test RMSE (log scale). Filled dots: the model; open dots: the naive forecast.
    # R: ggplot2::ggplot(d, aes(mean_cases, rmse, colour = model)) + geom_point() + scale_x_log10()"""
    model = model or ctx["pick"] or ctx["models"][0]
    sc = county_scores(ctx)
    a = ctx["actual"]
    a = a[(a["year"] >= ctx["bt"]["first_forecast"]) & (a["year"] <= ctx["year_t"]) & a["rate"].notna()]
    cases = a.groupby("fips")["cases"].mean().reindex(sc.index).fillna(0).clip(lower=0.3)
    fig = go.Figure()
    for m, sym, fill in ((model, "circle", MODEL_COLORS[model]), (NAIVE, "circle-open", MODEL_COLORS[NAIVE])):
        fig.add_trace(go.Scatter(
            x=cases, y=sc[m], mode="markers", name=m, marker=dict(color=fill, size=9, symbol=sym,
                                                                   line=dict(width=1.5, color=fill)),
            text=[f"<b>{ctx['names'].get(f, f)}</b><br>{m}: RMSE {sc.at[f, m]:.3f}<br>average {cases[f]:.1f} cases a "
                  f"year" for f in sc.index], hoverinfo="text"))
    fig.update_layout(xaxis=dict(title="Average HIV diagnoses a year in the scored years (log scale)", type="log"),
                      yaxis=dict(title="Back-test RMSE, log(1 + rate) scale", rangemode="tozero"), height=460,
                      width=900, margin=dict(l=60, r=20, t=30, b=50), plot_bgcolor="white",
                      legend=dict(orientation="h", y=1.08))
    return fig


def coef_explorer(ctx: dict) -> go.Figure:
    """Dropdown over the forecast year T: the standardized coefficients of Ridge, LASSO and elastic net trained on the
    years before T. A bar missing for a model means that coefficient is exactly zero or the term did not exist.
    # R: ggplot2::ggplot(coefs, aes(coef, feature, fill = model)) + geom_col(position = "dodge") + facet by year"""
    co = ctx["bt"]["coefs"]
    models = [m for m in ctx["models"] if (co["model"] == m).any()]
    years = sorted(co["year"].unique())
    last = co[co["year"] == years[-1]]
    order = last.groupby("feature")["coef"].apply(lambda s: s.abs().max()).sort_values().index.tolist()
    order += [f for f in co["feature"].unique() if f not in order]
    start = years.index(ctx["year_t"] + 1) if ctx["year_t"] + 1 in years else len(years) - 1
    fig, own = go.Figure(), []
    for T in years:
        for m in models:
            g = co[(co["year"] == T) & (co["model"] == m)].set_index("feature")["coef"].reindex(order)
            g = g.where(g.abs() > 1e-10)
            fig.add_trace(go.Bar(x=g.values, y=order, orientation="h", name=m, legendgroup=m,
                                 marker_color=MODEL_COLORS[m], visible=T == years[start],
                                 hovertemplate=f"{m}, trained before {T}<br>%{{y}}: %{{x:+.3f}}<extra></extra>"))
            own.append(T)
    own = np.array(own)
    buttons = [dict(label=f"Forecast for {T} (trained on years before {T})", method="update",
                    args=[{"visible": (own == T).tolist()}, {"title.text": f"Coefficients that make the {T} forecast"}])
               for T in years]
    fig.update_layout(
        title=dict(text=f"Coefficients that make the {years[start]} forecast", font=dict(size=13), x=0.01),
        barmode="group", updatemenus=[dict(type="dropdown", buttons=buttons, active=start, x=0, y=1.18,
                                           xanchor="left", yanchor="top")],
        xaxis=dict(title="Standardized coefficient (shrunk), per 1 SD of the input", zeroline=True),
        height=30 * len(order) + 150, width=900, margin=dict(l=190, r=20, t=100, b=50), plot_bgcolor="white",
        legend=dict(orientation="h", y=-0.1))
    return menu_header(fig)
