"""The Index OLS figure (D-50): for the app (plotly) and for the PDF (matplotlib). Archived (D-85)."""
from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
import plotly.graph_objects as go
from plotly.subplots import make_subplots

from ...config import INK, INK_SOFT, LABEL, MUTED, REGION_COLORS
from ...figures import _rgba
from ...pdf_figures import _png
from .model import figure_points, panel_title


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


# =====================================================================================================================
# Index OLS (D-50)
# =====================================================================================================================
def index_ols(ols_res: dict, family: str, hiv: str, option: str = "") -> bytes:
    """The app's Index OLS figure (figures.index_ols_fig) for the PDF: one panel per region, stacked, observed HIV
    index against the fitted X'β̂, y = x line, point diameter proportional to the region's population that year,
    year as a subscript."""
    regions = ols_res["regions"]
    pts = figure_points(ols_res, family, hiv, option)
    n = max(len(regions), 1)
    fig, axes = plt.subplots(n, 1, figsize=(5.6, 2.15 * n), squeeze=False)
    pmax = float(pts["population"].max()) if len(pts) and pts["population"].notna().any() else 1.0
    for i, r in enumerate(regions):
        ax = axes[i, 0]
        ax.set_title(panel_title(ols_res, family, hiv, option, r), loc="left", fontsize=7.5)
        d = pts[pts["region"] == r]
        if d.empty:
            ax.text(0.5, 0.5, "no estimate", transform=ax.transAxes, ha="center", va="center", color=INK_SOFT)
            ax.set_xticks([])
            ax.set_yticks([])
            continue
        lo = float(min(d["y"].min(), d["yhat"].min()))
        hi = float(max(d["y"].max(), d["yhat"].max()))
        pad = 0.06 * (hi - lo or 1.0)
        ax.plot([lo - pad, hi + pad], [lo - pad, hi + pad], color="#9a9992", lw=0.8, zorder=1)
        diam = np.clip(15 * d["population"].to_numpy(float) / pmax, 3, None)
        ax.scatter(d["yhat"], d["y"], s=diam ** 2, color=REGION_COLORS[r], alpha=0.75, edgecolors="white",
                   linewidths=0.5, zorder=2)
        for t, x, y in zip(d["year"], d["yhat"], d["y"]):
            ax.annotate(str(int(t)), (x, y), xytext=(3, -3), textcoords="offset points", fontsize=5.2,
                        color=INK_SOFT, ha="left", va="top")
        ax.set_xlim(lo - 2 * pad, hi + 2 * pad)
        ax.set_ylim(lo - 2 * pad, hi + 2 * pad)
        ax.set_ylabel(f"{LABEL[hiv]} index", fontsize=7)
    axes[-1, 0].set_xlabel("Fitted index X′β̂", fontsize=7)
    fig.tight_layout(h_pad=1.0)
    return _png(fig)
