"""
scripts/manual_pages/fig_start.py -- figure and fact helpers for page 3 of the manual ("A primer: reading county HIV
and STI surveillance data"): a funnel plot of county rates against population and a small-numbers explorer. Both draw
California's published county rates (stif.data.state_frame("CA", "exclude")), so they show data, not a model run.

# R: ggplot2 funnel plot with geom_line() limits and plotly::ggplotly(); the limits are qpois()-style (here the
#    variance-stabilised square-root approximation).
"""
from __future__ import annotations

from .common import menu_header
import numpy as np
import pandas as pd
import plotly.graph_objects as go

from stif import data
from stif.config import LABEL

Z = 1.96                      # the 95% limits: 1.96 standard errors either side


def published(measure: str = "hiv_diagnoses") -> pd.DataFrame:
    """California county-years with a published rate (positive or zero), for one measure: county, year, cases,
    population (the measure's own denominator) and rate per 100,000. Suppressed and not-available rows are absent.
    # R: ca |> filter(disease == measure, obs_status %in% c("positive", "zero"))"""
    d = data.state_frame("CA", "exclude")
    d = d[(d["disease"] == measure) & d["obs_status"].astype(str).isin(["positive", "zero"]) & (d["population"] > 0)]
    return d[["county", "year", "cases", "population", "rate_used", "obs_status"]].rename(
        columns={"rate_used": "rate"}).reset_index(drop=True)


def limits(rate0: float, pop: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Approximate 95% limits for a county rate when every county has the state's rate `rate0` (per 100,000) and
    counts are Poisson. With mu = rate0 * pop / 1e5 expected cases, sqrt(count) is close to normal with standard
    deviation 1/2, so the count's limits are (sqrt(mu) -/+ 1.96 / 2)^2 (the lower one floored at 0), and the rate limits
    are those counts over the population.
    # R: pmax(sqrt(mu) - 1.96/2, 0)^2 / pop * 1e5, and (sqrt(mu) + 1.96/2)^2 / pop * 1e5"""
    pop = np.asarray(pop, float)
    mu = rate0 * pop / 1e5
    lo = np.maximum(np.sqrt(mu) - Z / 2, 0) ** 2
    hi = (np.sqrt(mu) + Z / 2) ** 2
    return lo / pop * 1e5, hi / pop * 1e5


def state_rate(d: pd.DataFrame) -> float:
    """The rate of all published counties pooled (total cases over total population, per 100,000).
    # R: sum(cases) / sum(pop) * 1e5"""
    return float(d["cases"].sum() / d["population"].sum() * 1e5)


def chance_outside(rate0: float, pop: np.ndarray) -> tuple[float, float]:
    """How many counties would lie outside the drawn limits by chance alone if every county had the rate `rate0` and
    counts were Poisson: (1) exactly, for these limits (not the 5% shortcut), and (2) given that a county is on the
    figure at all, i.e. conditional on publication (CDC shows an HIV count only when it is 0 or at least 5), summed over
    the published counties. Treats the pooled rate as known and ignores over-dispersion (audit A07).
    # R: sum over counties of sum(dpois(k, mu) * outside) and of sum(dpois(k, mu) * outside * shown) / sum(dpois(k, mu) * shown)"""
    from scipy.stats import poisson
    pop = np.asarray(pop, float)
    mu = rate0 * pop / 1e5
    lo, hi = limits(rate0, pop)
    exact = given_shown = 0.0
    for m, a, b in zip(mu, lo * pop / 1e5, hi * pop / 1e5):
        k = np.arange(0, int(m + 10 * np.sqrt(m) + 30))
        p = poisson.pmf(k, m)
        out, shown = (k < a - 1e-9) | (k > b + 1e-9), (k == 0) | (k >= 5)
        exact += float((p * out).sum())
        given_shown += float((p * out * shown).sum() / (p * shown).sum())
    return exact, given_shown


def funnel_facts(measure: str = "hiv_diagnoses", year: int | None = None) -> dict:
    """Numbers the page quotes about the funnel in one year: counties plotted, how many lie outside the limits, the
    pooled rate and how far the limits reach at two county sizes.
    # R: a list of summaries of the funnel data"""
    d = published(measure)
    year = int(year or d["year"].max())
    y = d[d["year"] == year]
    r0 = state_rate(y)
    lo, hi = limits(r0, y["population"].to_numpy())
    out = (y["rate"].to_numpy() < lo) | (y["rate"].to_numpy() > hi)
    small, big = 50_000, 1_000_000
    exact, given_shown = chance_outside(r0, y["population"].to_numpy())
    large = y["population"].to_numpy() >= 500_000
    return {"exp_exact": exact, "exp_shown": given_shown, "n_large": int(large.sum()),
            "n_large_out": int((out & large).sum()),"year": year, "n": len(y), "n_out": int(out.sum()), "n_above": int((y["rate"].to_numpy() > hi).sum()),
            "n_below": int((y["rate"].to_numpy() < lo).sum()), "rate0": r0,
            "n_small": int((y["population"] < small).sum()), "small": small, "big": big,
            "hi_small": float(limits(r0, np.array([small]))[1][0]), "hi_big": float(limits(r0, np.array([big]))[1][0]),
            "n_zero": int((y["rate"] == 0).sum()), "label": LABEL[measure] if measure in LABEL else measure}


def funnel_figure(measure: str = "hiv_diagnoses") -> go.Figure:
    """Funnel plot: each dot is a California county's published rate per 100,000 in the chosen year, against its
    population (log scale). The centre line is the pooled rate; the curves are approximate 95% limits if every county
    had that same rate. The Year slider changes the year. Dots outside the curves are orange.
    # R: plotly::plot_ly(frame = ~year) of a ggplot2 funnel"""
    d = published(measure)
    years = sorted(int(v) for v in d["year"].unique())
    grid = np.geomspace(max(d["population"].min() * 0.8, 500), d["population"].max() * 1.25, 120)
    fig = go.Figure()
    per_year = 5
    for yr in years:
        y = d[d["year"] == yr]
        r0 = state_rate(y)
        lo, hi = limits(r0, y["population"].to_numpy())
        out = ((y["rate"].to_numpy() < lo) | (y["rate"].to_numpy() > hi))
        vis = yr == years[-1]
        txt = [f"<b>{cn}</b><br>{yr}: {int(k)} cases among {p:,.0f} people<br>{r:,.1f} per 100,000"
               for cn, k, p, r in zip(y["county"], y["cases"], y["population"], y["rate"])]
        for flag, name, color in ((~out, "Within the limits", "#2a78d6"), (out, "Outside the limits", "#e0711b")):
            m = np.asarray(flag)
            fig.add_trace(go.Scatter(x=y["population"][m], y=y["rate"][m], mode="markers", name=name, visible=vis,
                                     text=np.asarray(txt, dtype=object)[m], hoverinfo="text",
                                     marker=dict(color=color, size=9, line=dict(color="white", width=0.5))))
        glo, ghi = limits(r0, grid)
        fig.add_trace(go.Scatter(x=grid, y=np.full_like(grid, r0), mode="lines", name=f"Pooled rate ({r0:.1f})",
                                 visible=vis, line=dict(color="#444", dash="dash"), hoverinfo="skip"))
        fig.add_trace(go.Scatter(x=grid, y=glo, mode="lines", name="Approximate 95% limits", visible=vis,
                                 line=dict(color="#888", width=1.5), hoverinfo="skip", legendgroup="lim"))
        fig.add_trace(go.Scatter(x=grid, y=ghi, mode="lines", name="Approximate 95% limits", visible=vis,
                                 line=dict(color="#888", width=1.5), hoverinfo="skip", legendgroup="lim",
                                 showlegend=False))
    n = len(fig.data)
    steps = []
    for i, yr in enumerate(years):
        v = [False] * n
        v[i * per_year:(i + 1) * per_year] = [True] * per_year
        steps.append(dict(label=str(yr), method="update",
                          args=[{"visible": v}, {"title.text": f"{LABEL.get(measure, measure)} rate per 100,000, "
                                                              f"California counties, {yr}"}]))
    fig.update_layout(
        title=dict(text=f"{LABEL.get(measure, measure)} rate per 100,000, California counties, {years[-1]}"),
        xaxis=dict(type="log", title="County population (log scale)"),
        yaxis=dict(title="Rate per 100,000", rangemode="tozero"),
        sliders=[dict(active=len(years) - 1, currentvalue=dict(prefix="Year: "), pad=dict(t=40), steps=steps)],
        height=520, margin=dict(t=60), legend=dict(orientation="h", y=-0.35))
    return fig


def small_number_figure(measure: str = "hiv_diagnoses", year: int | None = None) -> go.Figure:
    """What one more case does: for a small, a middle-sized and the largest California county (among counties with a
    published positive count), the rate after 0 to 10 extra cases. A dropdown switches between the rate itself and the
    percent change in the rate.
    # R: purrr::map_dfr(0:10, \\(k) tibble(extra = k, rate = (cases + k) / pop * 1e5)) |> plotly::plot_ly()"""
    d = published(measure)
    year = int(year or d["year"].max())
    y = d[(d["year"] == year) & (d["obs_status"].astype(str) == "positive")].sort_values("population")
    picks = [("Smallest", y.iloc[0]), ("Middle", y.iloc[len(y) // 2]), ("Largest", y.iloc[-1])]
    k = np.arange(0, 11)
    colors = ["#e0711b", "#2a78d6", "#2a9d57"]
    fig = go.Figure()
    abs_y, pct_y = [], []
    for (tag, r), col in zip(picks, colors):
        rates = (r["cases"] + k) / r["population"] * 1e5
        pct = (rates / rates[0] - 1) * 100
        abs_y.append(rates)
        pct_y.append(pct)
        label = f"{tag}: {r['county']} ({int(r['cases'])} cases, {r['population']:,.0f} people)"
        fig.add_trace(go.Scatter(
            x=k, y=rates, mode="lines+markers", name=label, line=dict(color=col), marker=dict(size=8),
            customdata=np.column_stack([rates, pct]),
            hovertemplate=f"<b>{r['county']}</b><br>%{{x}} extra cases<br>rate %{{customdata[0]:.1f}} per 100,000"
                          f"<br>%{{customdata[1]:+.0f}}% against the published rate<extra></extra>"))
    fig.update_layout(
        title=f"{LABEL.get(measure, measure)}, {year}: the rate after extra cases, three California counties",
        xaxis=dict(title="Extra cases in the year", dtick=1), yaxis=dict(title="Rate per 100,000", rangemode="tozero"),
        height=480, margin=dict(t=60), legend=dict(orientation="h", y=-0.3),
        updatemenus=[dict(type="buttons", direction="right", x=0, y=1.14, xanchor="left", showactive=True, active=0,
                          buttons=[dict(label="Rate per 100,000", method="update",
                                        args=[{"y": abs_y}, {"yaxis.title.text": "Rate per 100,000"}]),
                                   dict(label="Percent change in the rate", method="update",
                                        args=[{"y": pct_y}, {"yaxis.title.text": "Change in the rate (%)"}])])])
    return menu_header(fig)
