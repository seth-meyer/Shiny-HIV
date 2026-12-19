"""Static matplotlib figures for the PDF reports (the app's interactive charts are in figures.py).

Each function returns PNG bytes. The look follows the STI Index paper's ggplot theme (theme_sti in STI_outputs_v2.r):
off-white panel, light grid, soft ink, one hue per region.

# R: ggplot2 with theme_minimal() + the paper's theme_sti(); ggsave(dpi = 200).
"""
from __future__ import annotations

import io

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.collections import PolyCollection  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, to_hex  # noqa: E402
from matplotlib.ticker import MaxNLocator  # noqa: E402

from . import data  # noqa: E402
from .config import (GRID, HIV_MEASURES, INK, INK_SOFT, LABEL, MODEL_COLORS, NAIVE, REGION_COLORS,  # noqa: E402
                     REGION_RAMPS, STATUS_COLOR, STATUS_LABEL, STIS, SURFACE, SUPPRESSED_COLOR, UNASSIGNED_COLOR)

DPI = 200
plt.rcParams.update({"font.size": 8, "axes.edgecolor": "#c3c2b7", "axes.labelcolor": INK_SOFT,
                     "xtick.color": INK_SOFT, "ytick.color": INK_SOFT, "axes.titlecolor": INK,
                     "axes.titleweight": "bold", "axes.titlesize": 8.5, "figure.facecolor": SURFACE,
                     "axes.facecolor": SURFACE, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.4,
                     "legend.frameon": False, "font.family": "DejaVu Sans"})
MEASURES5 = ("chlamydia", "gonorrhea", "syphilis", "hiv_diagnoses", "hiv_prevalence")


def _png(fig) -> bytes:
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=DPI, bbox_inches="tight", facecolor=SURFACE)
    plt.close(fig)
    return buf.getvalue()


def _caption(fig, text: str):
    fig.text(0.01, -0.01, text, ha="left", va="top", fontsize=6.5, color=INK_SOFT, wrap=True)


def _hiv_regions_line(fig, cfg):
    """The one-line HIV-regions caution across the top of a year-effects or pooled OLS figure (D-86); drawn into the
    image, so it stays with a figure that is copied out of the report.
    # R: labs(subtitle = hiv_short)"""
    from .region_suggest import hiv_short
    if hiv_short(cfg):
        fig.text(0.02, 1.0, hiv_short(cfg), ha="left", va="bottom", fontsize=7, color="#9a3412")


# =====================================================================================================================
# Maps
# =====================================================================================================================
def _draw_counties(ax, fips_colors: dict[str, str], edge="white", lw=0.3, outline: dict[str, str] | None = None):
    rings = data.county_rings()
    polys, faces, edges, lws = [], [], [], []
    for f, col in fips_colors.items():
        for x, y in rings.get(f, []):
            if np.nanmin(x) > 0:          # Aleutians across the antimeridian
                continue
            polys.append(np.column_stack([x, y]))
            faces.append(col)
            edges.append(outline.get(f, edge) if outline else edge)
            lws.append(1.0 if outline and f in outline else lw)
    pc = PolyCollection(polys, facecolors=faces, edgecolors=edges, linewidths=lws)
    ax.add_collection(pc)
    if polys:
        allxy = np.vstack(polys)
        x0, x1 = np.nanmin(allxy[:, 0]), np.nanmax(allxy[:, 0])
        y0, y1 = np.nanmin(allxy[:, 1]), np.nanmax(allxy[:, 1])
        px, py = (x1 - x0) * 0.02, (y1 - y0) * 0.02
        ax.set_xlim(x0 - px, x1 + px)
        ax.set_ylim(y0 - py, y1 + py)
        ax.set_aspect(1 / np.cos(np.radians((y0 + y1) / 2)))
    ax.set_axis_off()


def region_map(state: str, assignment: dict[str, str], names: dict[str, str], title: str = "") -> bytes:
    """Counties coloured by their region (unassigned in light grey): the regional assignment of a report."""
    fips = data.map_fips(state, "chlamydia", 2019)
    cols = {f: REGION_COLORS.get(assignment.get(f), UNASSIGNED_COLOR) for f in fips}
    fig, ax = plt.subplots(figsize=(5.2, 4.6))
    _draw_counties(ax, cols)
    handles = [plt.Rectangle((0, 0), 1, 1, color=REGION_COLORS[r]) for r in REGION_COLORS if r in set(assignment.values())]
    labels = [f"{r} {names.get(r, '')}".strip() + f" ({sum(v == r for v in assignment.values())})"
              for r in REGION_COLORS if r in set(assignment.values())]
    n_un = sum(1 for f in fips if f not in assignment)
    if n_un:
        handles.append(plt.Rectangle((0, 0), 1, 1, color=UNASSIGNED_COLOR))
        labels.append(f"not assigned ({n_un})")
    ax.legend(handles, labels, loc="lower left", fontsize=6.5, bbox_to_anchor=(0, -0.05))
    if title:
        ax.set_title(title)
    return _png(fig)


def index_map(res: dict, panels: list[tuple[str, int, str]]) -> bytes:
    """Static version of the region-hue map: shade = index relative to the region's range (lowest to 95th percentile
    across 2008-2024), grey = suppressed (Figure 4 of the paper). The STI Index report draws it twice, in the base
    year: HIV prevalence and diagnoses, then gonorrhea, chlamydia and syphilis (D-57).

    # R: one ggplot per panel (geom_polygon, fill = per-region colorRampPalette), patchwork::wrap_plots(nrow = 1)."""
    cfg, ci = res["cfg"], res["county_index"]
    fig, axes = plt.subplots(1, len(panels), figsize=(3.3 * len(panels), 3.8))
    axes = np.atleast_1d(axes)
    for ax, (j, yr, title) in zip(axes, panels):
        d = ci[(ci["disease"] == j) & (ci["year"] >= 2008)]
        cols = {}
        for r, g in d.groupby("region"):
            lo, hi = g["w"].min(), g["w"].quantile(0.95)
            cmap = LinearSegmentedColormap.from_list(r, REGION_RAMPS[r])
            gy = g[g["year"] == yr]
            for f, v in zip(gy["fips"], gy["w"]):
                cols[f] = SUPPRESSED_COLOR if pd.isna(v) else to_hex(cmap(np.clip((v - lo) / (hi - lo + 1e-12), 0, 1)))
        for f in data.map_fips(cfg.state, j, yr):
            cols.setdefault(f, UNASSIGNED_COLOR)
        _draw_counties(ax, cols)
        ax.set_title(title, fontsize=8)
    # Imputation fills suppressed HIV counts only; STI cells have no bounds and stay missing in every mode (D-04).
    mi = bool((res.get("mi") or {}).get("M")) and any(j in HIV_MEASURES for j, _, _ in panels)
    _caption(fig, "Each hue is one region; shade runs from the region's lowest value to its 95th percentile across "
                  "2008-2024, so shades compare across years but not across hues. "
                  + ("Suppressed HIV county-years show their mean imputed index. Grey: no value; " if mi else
                     "Grey: no published value; ") + "very light grey: county not in any region.")
    return _png(fig)


def status_map(state: str, disease: str, year: int, status: pd.Series) -> bytes:
    """Observation status of every county in one year (positive / zero / suppressed / not available)."""
    cols = {f: STATUS_COLOR.get(str(status.get(f, "not_available")), UNASSIGNED_COLOR)
            for f in data.map_fips(state, disease, year)}
    fig, ax = plt.subplots(figsize=(4.8, 4.2))
    _draw_counties(ax, cols)
    present = sorted(set(str(v) for v in status.values), key=list(STATUS_COLOR).index)
    ax.legend([plt.Rectangle((0, 0), 1, 1, color=STATUS_COLOR[s]) for s in present],
              [STATUS_LABEL[s] for s in present], loc="lower left", fontsize=6.5, bbox_to_anchor=(0, -0.05))
    ax.set_title(f"{LABEL[disease]}, {year}: observation status")
    return _png(fig)


def lisa_map(state: str, disease: str, year: int, clusters: pd.Series, title: str) -> bytes:
    colors = {"HH": "#d7301f", "LL": "#2a78d6", "HL": "#f4a582", "LH": "#92c5de", "n.s.": "#eeeeee",
              "no neighbours": "#ffffff"}
    cols = {f: colors.get(str(clusters.get(f, "")), "#f5f5f5") for f in data.map_fips(state, disease, year)}
    fig, ax = plt.subplots(figsize=(4.8, 4.2))
    _draw_counties(ax, cols, edge="#c3c2b7")
    present = [k for k in colors if k in set(clusters.values)]
    ax.legend([plt.Rectangle((0, 0), 1, 1, color=colors[k], ec="#c3c2b7") for k in present], present,
              loc="lower left", fontsize=6.5, bbox_to_anchor=(0, -0.05))
    ax.set_title(title)
    return _png(fig)


# =====================================================================================================================
# STI index figures
# =====================================================================================================================
def trends(res: dict) -> bytes:
    """Figure 1: all five measures, indexed to each region's own base-year level (log2 axis).

    D-42: reported years are dots joined by a solid line; years with no index, or an index of 0 (log 0 = -inf), are
    gaps that a dashed segment in the region's colour bridges, dot to dot. 2024 STI forecasts are hollow points
    reached by a dotted segment. Regions with nothing to draw are named in the panel.
    """
    from .figures import _log_ticks as log_ticks
    from .sti_forecast import bands as forecast_bands
    from .sti_index import gap_bridges, no_index_regions
    cfg, ri = res["cfg"], res["region_index"]
    bd = forecast_bands(res)
    nudge = {r: 0.16 * (k - (len(cfg.regions) - 1) / 2) for k, r in enumerate(cfg.regions)}
    ri = ri[ri["year"] >= 2008]
    years = np.arange(2008, int(ri["year"].max()) + 1 if len(ri) else 2025)
    fig, axes = plt.subplots(2, 3, figsize=(10, 6.2))
    any_gap = any_est = False
    for ax, j in zip(axes.ravel(), MEASURES5):
        ax.axvspan(2019.6, 2020.4, color=GRID, alpha=0.6, lw=0)
        ax.axhline(1, color="#c3c2b7", lw=0.6)
        for r in cfg.regions:
            g = ri[(ri["disease"] == j) & (ri["region"] == r)].set_index("year").reindex(years)
            if not (g["w_bar"] > 0).any():
                continue
            est = g["is_estimate"].fillna(False).astype(bool).to_numpy()
            w = g["w_bar"].to_numpy(dtype=float)
            obs_y, bx, by, gaps = gap_bridges(years, np.where(est, np.nan, w))     # reported years only
            c = REGION_COLORS[r]
            ax.plot(years, obs_y, color=c, lw=1.2, marker="o", ms=2.6, label=cfg.region_label(r))
            for k in range(0, len(bx), 3):
                any_gap = True
                ax.plot(bx[k:k + 2], by[k:k + 2], color=c, lw=1.0, ls=(0, (3.5, 2)))
            e = np.flatnonzero(est & np.isfinite(w) & (w > 0))
            if len(e):
                any_est = True
                prev = np.flatnonzero(np.isfinite(obs_y[:e.min()]))
                seg = ([prev[-1]] if len(prev) else []) + list(e)
                xe = years[e] + nudge.get(r, 0.0)
                xs = np.concatenate([years[seg][:-len(e)], xe]) if len(seg) > len(e) else xe
                ax.plot(xs, w[seg], color=c, lw=1.0, ls=(0, (1, 1.6)))
                q = bd[(bd["region"] == r) & (bd["disease"] == j)]
                if len(q) and np.isfinite(q["lo"].iat[0]) and np.isfinite(q["hi"].iat[0]):   # forecast band (D-45)
                    lo = max(float(q["lo"].iat[0]), w[e][0] * 0.02)                       # log axis: no 0
                    ax.vlines(xe, lo, float(q["hi"].iat[0]), color=c, lw=0.9, zorder=2)
                    ax.hlines([lo, float(q["hi"].iat[0])], xe - 0.07, xe + 0.07, color=c, lw=0.7, zorder=2)
                ax.scatter(xe, w[e], s=14, facecolor=SURFACE, edgecolor=c, lw=0.8, zorder=3)
        ax.set_yscale("log", base=2)
        v = ri.loc[(ri["disease"] == j) & (ri["w_bar"] > 0), "w_bar"]
        if len(v):                                        # readable ticks even when the range is under one doubling
            ax.set_yticks(log_ticks(float(v.min()), float(v.max())))
            # The 2024 bands may reach far past the trend; the axis follows the trend (at most 1.35 times beyond it)
            # and a band cut by the axis ends in an arrowhead, so the lines are not squashed.
            q = bd[(bd["disease"] == j) & np.isfinite(bd["lo"]) & np.isfinite(bd["hi"])]
            ylo = max(min(float(v.min()), float(q["lo"].min()) if len(q) else np.inf), float(v.min()) / 1.35) / 1.04
            yhi = min(max(float(v.max()), float(q["hi"].max()) if len(q) else 0.0), float(v.max()) * 1.35) * 1.04
            ax.set_ylim(ylo, yhi)
            for _, b_ in q.iterrows():
                xb = 2024 + nudge.get(b_["region"], 0.0)
                if b_["hi"] > yhi:
                    ax.plot(xb, yhi, marker=6, ms=4, color=REGION_COLORS[b_["region"]], clip_on=False, zorder=4)
                if b_["lo"] < ylo:
                    ax.plot(xb, ylo, marker=7, ms=4, color=REGION_COLORS[b_["region"]], clip_on=False, zorder=4)
        ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:g}"))
        ax.yaxis.set_minor_formatter(plt.NullFormatter())
        ax.set_title(LABEL[j])
        ax.set_xticks([2008, 2012, 2016, 2020, 2024])
        none = no_index_regions(ri, cfg, j)
        if none:
            ax.text(0.02, 0.03, "No index: " + ", ".join(cfg.region_label(x) for x in none), transform=ax.transAxes,
                    fontsize=6.5, color=INK_SOFT, va="bottom")
    ax = axes.ravel()[-1]
    ax.set_axis_off()
    h, l = axes.ravel()[0].get_legend_handles_labels()
    if any_gap:
        h.append(plt.Line2D([], [], color=INK_SOFT, lw=1.0, ls=(0, (3.5, 2))))
        l.append("Missing years (bridged)")
    if any_est:
        h.append(plt.Line2D([], [], color=INK_SOFT, lw=1.0, ls=(0, (1, 1.6)), marker="o", ms=4, mfc=SURFACE))
        l.append("2024 STI forecast" + (" (95% band)" if len(bd) else ""))
    ax.legend(h, l, loc="center", fontsize=8)
    fig.supylabel(f"Regional index (own region's {cfg.base_year} mean = 1), log scale", fontsize=8, color=INK_SOFT)
    fig.suptitle(f"All five measures, indexed to each region's own {cfg.base_year} level", fontweight="bold",
                 fontsize=10, x=0.02, ha="left")
    fig.tight_layout()
    _caption(fig, f"Lines meet at 1 in {cfg.base_year} by construction: they show change from each region's own "
                  "base level, not relative burden (see the statewide-base table). Solid lines join reported years. "
                  + ("Dashed segments bridge years with no regional index or an index of 0, which a log axis cannot "
                     "show. " if any_gap else "")
                  + ("Dotted segments and hollow points: 2024 STI values are forecasts, with the forecast model's "
                     "95% band (an arrowhead marks a band cut by the axis); 2024 HIV values are published. "
                     if any_est else "") + "Grey band: 2020 (COVID-19).")
    return _png(fig)


def coefficients(res: dict) -> bytes:
    """Figure 2: slope, 95% CI and leave-one-county-out range, by region (R1 at the top), STI and HIV measure.

    A design with no estimate is an empty grey circle at 0, and the caption says why.
    """
    from .sti_index import missing_note
    cfg = res["cfg"]
    m = res["results"][res["results"]["sample"] == res["main_sample"]].merge(
        res["robustness"][["hiv", "sti", "region", "loo_min", "loo_max"]], on=["hiv", "sti", "region"], how="left")
    regions = list(cfg.regions)
    fig, axes = plt.subplots(2, 3, figsize=(10, 5.4), sharey=True)
    n_missing = 0
    for i, hiv in enumerate(("hiv_diagnoses", "hiv_prevalence")):
        for k, sti in enumerate(STIS):
            ax = axes[i, k]
            d = m[(m["hiv"] == hiv) & (m["sti"] == sti)]
            ax.axvline(0, color=INK_SOFT, lw=0.6)
            for y, r in enumerate(reversed(regions)):
                q = d[d["region"] == r]
                if q.empty or pd.isna(q["slope"].iat[0]):
                    n_missing += 1
                    ax.scatter([0], [y], s=30, facecolor="none", edgecolor="#9a9890", lw=1.0, zorder=3)
                    continue
                q = q.iloc[0]
                c = REGION_COLORS[r]
                if pd.notna(q.loo_min):
                    ax.plot([q.loo_min, q.loo_max], [y, y], color=c, lw=5, alpha=0.25, solid_capstyle="butt")
                if pd.notna(q.ci_l) and np.isfinite(q.ci_l) and np.isfinite(q.ci_u):
                    ax.plot([q.ci_l, q.ci_u], [y, y], color=c, lw=1)
                ax.scatter([q.slope], [y], color=c, s=14, zorder=3)
            ax.set_yticks(range(len(regions)))
            ax.set_yticklabels([cfg.region_label(r) for r in reversed(regions)])
            ax.set_ylim(-0.6, len(regions) - 0.4)
            if i == 0:
                ax.set_title(LABEL[sti])
            if k == 2:
                ax.text(1.02, 0.5, LABEL[hiv], transform=ax.transAxes, rotation=270, va="center", fontsize=8,
                        fontweight="bold")
    fig.supxlabel("Slope: change in HIV index per 1-unit change in STI index", fontsize=8, color=INK_SOFT)
    fig.suptitle("How strongly each STI index tracks each HIV index, by region", fontweight="bold", fontsize=10,
                 x=0.02, ha="left")
    fig.tight_layout()
    note = missing_note(res)
    _caption(fig, f"OLS{' (population-weighted WLS)' if cfg.weighted else ''} with year fixed effects, "
                  f"{res['main_sample']}. Thin line: 95% CI ({res['method']}, clustered by county). Pale band: range "
                  "of slopes when any one county is dropped."
                  + (f" Empty grey circle at 0: no estimate. {note}" if n_missing else ""))
    _hiv_regions_line(fig, cfg)
    return _png(fig)


def scatter_regions(res: dict, hiv: str) -> list[str]:
    from .sti_index import scatter_regions as sr
    return sr(res, hiv)


def scatter(res: dict, hiv: str) -> bytes:
    """Figure 3: county-years behind each slope; both axes demeaned within region-year, so each line is the slope.

    Regions with no data for this HIV measure get no column (the remaining columns share the width); the caption names
    them and says why.
    """
    from .sti_index import scatter_points, unavailable_note
    cfg = res["cfg"]
    m = res["results"][res["results"]["sample"] == res["main_sample"]]
    regions = scatter_regions(res, hiv)
    dropped = [r for r in cfg.regions if r not in regions]
    if not regions:
        fig, ax = plt.subplots(figsize=(7, 1.2))
        ax.text(0.5, 0.5, f"No region has county-years with both {LABEL[hiv]} and an STI index.", ha="center")
        ax.set_axis_off()
        return _png(fig)
    size = {1: (6.0, 6.0), 2: (7.0, 6.0), 3: (8.4, 6.6)}.get(len(regions), (10.0, 6.6))   # fill the page width
    fig, axes = plt.subplots(3, len(regions), figsize=size, squeeze=False)
    for k, sti in enumerate(STIS):
        for c, r in enumerate(regions):
            ax = axes[k, c]
            d = scatter_points(res, hiv, sti, r)
            if d.empty:
                ax.text(0.5, 0.5, "no county-years", transform=ax.transAxes, ha="center", fontsize=7, color=INK_SOFT)
                ax.set_xticks([]); ax.set_yticks([])
                if k == 0:
                    ax.set_title(cfg.region_label(r))
                continue
            size = (3 + 40 * d["w"] / d["w"].max()) if cfg.weighted else pd.Series(4.0, index=d.index)
            pre = d["year"] < 2024
            ax.scatter(d.loc[pre, "x"], d.loc[pre, "y"], s=size[pre], alpha=0.45, color=REGION_COLORS[r], lw=0)
            ax.scatter(d.loc[~pre, "x"], d.loc[~pre, "y"], s=size[~pre] + 3, facecolor=SURFACE,
                       edgecolor=REGION_COLORS[r], lw=0.5)
            im = d["imputed"].astype(bool) if "imputed" in d else pd.Series(False, index=d.index)
            if im.any():                       # suppressed county-years at their mean imputed value (D-44)
                ax.scatter(d.loc[im, "x"], d.loc[im, "y"], s=size[im] + 6, facecolor="none",
                           edgecolor=INK, lw=0.6)      # dark ring: every region colour (R4 is pink) shows it
            q = m[(m["hiv"] == hiv) & (m["sti"] == sti) & (m["region"] == r)]
            if len(q):
                s = q["slope"].iat[0]
                xs = np.array([d["x"].min(), d["x"].max()])
                ax.plot(xs, s * xs, color=INK, lw=0.8)
                ax.text(0.03, 0.95, f"slope {s:.2f}", transform=ax.transAxes, fontsize=6, va="top", color=INK_SOFT)
            ext = d.loc[(d["x"].abs() + d["y"].abs()).idxmax()]
            ax.annotate(str(ext["county"]).replace(" County", ""), (ext["x"], ext["y"]), fontsize=5.5, color=INK,
                        xytext=(3, 3), textcoords="offset points")
            if k == 0:
                ax.set_title(cfg.region_label(r))
            if c == 0:
                ax.set_ylabel(LABEL[sti], fontsize=7)
    fig.suptitle(f"{LABEL[hiv]} against each STI, by county-year", fontweight="bold", fontsize=10, x=0.02, ha="left")
    fig.supxlabel("STI index, difference from the region's mean that year", fontsize=8, color=INK_SOFT)
    fig.supylabel(f"{LABEL[hiv]} index, difference from the region's mean that year", fontsize=8, color=INK_SOFT)
    fig.tight_layout()
    extra = (" " + unavailable_note(res, hiv, dropped)) if dropped else ""
    _caption(fig, "Each point is a county in one year; the most extreme county in each panel is named. Hollow points: "
                  "2024 (STI value forecast). The line is the regression slope"
                  + (" (population-weighted; point size is the county's weight)." if cfg.weighted else ".") + extra)
    _hiv_regions_line(fig, cfg)
    return _png(fig)


def pooled_scatter(pres: dict, hiv: str, fmt: str = "png", caption: bool = False) -> bytes:
    """The app's pooled OLS scatter (figures.pooled_scatter_fig) for the PDF and the exports (D-54): rows gonorrhea,
    chlamydia, P&S syphilis, one column per region with an estimate, county-years on the index scale and the pooled
    fit α + βx. `fmt`: png (200 dpi), svg or pdf (vector); `caption` draws the caption into the figure (the
    exports, which stand alone; the PDF report prints it below the figure instead)."""
    from .pooled_ols import STI_ORDER, STI_SHORT_LABEL, figure_caption, figure_regions, line
    cfg = pres["index_cfg"]
    regions = figure_regions(pres, hiv)
    a, b = pres["cfg"].years
    if not regions:
        fig, ax = plt.subplots(figsize=(7, 1.2))
        ax.text(0.5, 0.5, f"No pooled estimate for {LABEL[hiv]} in {a}-{b}.", ha="center")
        ax.set_axis_off()
        return _save(fig, fmt)
    P = pres["points"]
    size = {1: (6.0, 6.0), 2: (7.0, 6.0), 3: (8.4, 6.6)}.get(len(regions), (10.0, 6.6))
    fig, axes = plt.subplots(3, len(regions), figsize=size, squeeze=False)
    for k, sti in enumerate(STI_ORDER):
        for c, r in enumerate(regions):
            ax = axes[k, c]
            if k == 0:
                ax.set_title(cfg.region_label(r))
            if c == 0:
                ax.set_ylabel(STI_SHORT_LABEL[sti], fontsize=7)
            d = P[(P["hiv"] == hiv) & (P["sti"] == sti) & (P["region"] == r)]
            if d.empty:
                ax.text(0.5, 0.5, "no estimate", transform=ax.transAxes, ha="center", fontsize=7, color=INK_SOFT)
                ax.set_xticks([])
                ax.set_yticks([])
                continue
            sz = (3 + 40 * d["w"] / d["w"].max()) if cfg.weighted else pd.Series(4.0, index=d.index)
            pre = d["year"] < 2024
            ax.scatter(d.loc[pre, "x"], d.loc[pre, "y"], s=sz[pre], alpha=0.45, color=REGION_COLORS[r], lw=0)
            ax.scatter(d.loc[~pre, "x"], d.loc[~pre, "y"], s=sz[~pre] + 3, facecolor=SURFACE,
                       edgecolor=REGION_COLORS[r], lw=0.5)
            im = d["imputed"].astype(bool)
            if im.any():
                ax.scatter(d.loc[im, "x"], d.loc[im, "y"], s=sz[im] + 6, facecolor="none", edgecolor=INK, lw=0.6)
            ln = line(pres, hiv, sti, r)
            if ln is not None:
                xs = np.array([d["x"].min(), d["x"].max()])
                ax.plot(xs, ln["alpha"] + ln["beta"] * xs, color=INK, lw=0.8)
                se = f" ({ln['se']:.2f})" if np.isfinite(ln["se"]) else ""
                ax.text(0.03, 0.95, f"β {ln['beta']:.2f}{se}, n {ln['n']}", transform=ax.transAxes, fontsize=6,
                        va="top", color=INK_SOFT)
    fig.suptitle(f"{LABEL[hiv]}: pooled OLS by region, county-years {a}-{b}", fontweight="bold", fontsize=10, x=0.02,
                 ha="left")
    fig.supxlabel("STI index (region base = 1)", fontsize=8, color=INK_SOFT)
    fig.supylabel(f"{LABEL[hiv]} index (region base = 1)", fontsize=8, color=INK_SOFT)
    fig.tight_layout()
    if caption:
        _caption(fig, figure_caption(pres, hiv))
    _hiv_regions_line(fig, cfg)
    return _save(fig, fmt)


def _save(fig, fmt: str = "png") -> bytes:
    """PNG at DPI, or vector SVG / PDF.
    # R: ggsave(file, plot, device = "png" | "svg" | "pdf", dpi = 200)"""
    if fmt == "png":
        return _png(fig)
    buf = io.BytesIO()
    fig.savefig(buf, format=fmt, bbox_inches="tight", facecolor=SURFACE)
    plt.close(fig)
    return buf.getvalue()


def predictive(pc: pd.DataFrame, cfg) -> bytes:
    """Skill of the lagged STI index over persistence, unweighted vs population-weighted, by design."""
    if pc.empty:
        fig, ax = plt.subplots(figsize=(6, 1))
        ax.text(0.5, 0.5, "No designs had enough data for the predictive check.", ha="center")
        ax.set_axis_off()
        return _png(fig)
    from .sti_index import performance_rows
    p = performance_rows(pc, cfg)                     # R1 to R4; diagnoses then prevalence; chl, gon, syph
    p["label"] = [f"{cfg.region_label(r)}  {LABEL[h].replace('HIV ', '').capitalize()} ~ {LABEL[s].split(' ')[0]}"
                  for r, h, s in zip(p["region"], p["hiv"], p["sti"])]
    fig, ax = plt.subplots(figsize=(7, 0.2 * len(p) + 1.1))
    y = np.arange(len(p))[::-1]                        # first row at the top
    u, w = p["unweighted"].to_numpy(float), p["population-weighted"].to_numpy(float)
    cols = [REGION_COLORS[r] for r in p["region"]]
    for yy, a, b, c in zip(y, u, w, cols):             # the bar joining the two skills, in the region's colour
        if np.isfinite(a) and np.isfinite(b):
            ax.plot([a, b], [yy, yy], color=c, lw=3, alpha=0.5, solid_capstyle="round", zorder=1)
    ok = np.isfinite(u)
    ax.scatter(u[ok], y[ok], s=18, facecolor=SURFACE, edgecolor=np.array(cols)[ok], lw=1.1, zorder=3)
    ok = np.isfinite(w)
    ax.scatter(w[ok], y[ok], s=18, color=np.array(cols)[ok], zorder=4)
    none = ~np.isfinite(u) & ~np.isfinite(w)
    if none.any():
        ax.scatter(np.zeros(none.sum()), y[none], s=22, facecolor="none", edgecolor="#9a9890", lw=0.9, zorder=3)
    keys = [plt.Line2D([], [], ls="", marker="o", mfc=SURFACE, mec=INK_SOFT, label="unweighted"),
            plt.Line2D([], [], ls="", marker="o", color=INK_SOFT, label="population-weighted")]
    if none.any():
        keys.append(plt.Line2D([], [], ls="", marker="o", mfc="none", mec="#9a9890", label="no estimate"))
    for k in range(1, len(cfg.regions)):
        ax.axhline(len(p) - 6 * k - 0.5, color=GRID, lw=0.6)
    ax.axvline(0, color=INK_SOFT, lw=0.6)
    ax.set_yticks(y)
    ax.set_yticklabels(p["label"], fontsize=6)
    ax.set_xlabel("Skill = 1 - RMSE(model) / RMSE(naive), rate scale")
    ax.legend(handles=keys, loc="lower left", bbox_to_anchor=(0, 1.0), ncol=len(keys), fontsize=7,
              frameon=False, borderaxespad=0.2)                 # above the axis, clear of the data
    ax.set_title(f"Index performance, {cfg.eval_years[0]}-{cfg.eval_years[1]}: does the lagged STI index beat "
                 "persistence?", loc="left", pad=20)
    return _png(fig)


# =====================================================================================================================
# Forecast (ML) figures
# =====================================================================================================================
def forecast_panels(preds: pd.DataFrame, actual: pd.DataFrame, fips: list[str], names: dict[str, str],
                    models: list[str], year_t: int, title: str) -> bytes:
    """Small multiples: actual rates and rolling one-year-ahead forecasts with 95% bands, one panel per county.

    D-42: published years are dots joined by a solid grey line; suppressed or unpublished years are gaps bridged by a
    dashed grey segment; models are dotted, the naive forecast dash-dot.
    """
    from .sti_index import gap_bridges
    n = len(fips)
    any_gap = False
    cols = min(3, max(n, 1))
    rows = int(np.ceil(n / cols)) or 1
    fig, axes = plt.subplots(rows, cols, figsize=(3.3 * cols, 2.3 * rows), squeeze=False)
    for ax, f in zip(axes.ravel(), fips):
        a = actual[(actual["fips"] == f) & (actual["year"] <= year_t + 1)].sort_values("year")
        for m in models:
            p = preds[(preds["fips"] == f) & (preds["model"] == m) & (preds["year"] <= year_t + 1)].sort_values("year")
            c = MODEL_COLORS.get(m, "#898781")
            ax.fill_between(p["year"], p["lo"], p["hi"], color=c, alpha=0.12, lw=0)
            ax.plot(p["year"], p["pred"], color=c, lw=1, ls=":" if m != NAIVE else "-.", label=m)
        ya = a.set_index("year")["rate"]
        yrs = np.arange(int(ya.index.min()), int(ya.index.max()) + 1) if len(ya) else np.array([], dtype=int)
        yv, bx, by, _ = gap_bridges(yrs, ya.reindex(yrs), positive=False)
        ax.plot(yrs, yv, color="#77756f", lw=1.2, marker="o", ms=2.5, label="Actual (published)")
        for k in range(0, len(bx), 3):
            any_gap = True
            ax.plot(bx[k:k + 2], by[k:k + 2], color="#77756f", lw=1.0, ls=(0, (3.5, 2)))
        b = a[a["is_bound"]] if "is_bound" in a else a.iloc[0:0]
        if len(b):
            ax.scatter(b["year"], b["rate_used"], marker="x", s=10, color="#e87ba4", label="Bound (suppressed)")
        ax.axvline(year_t + 0.5, color="#c3c2b7", lw=0.6, ls=":")
        ax.set_title(names.get(f, f), fontsize=7.5)
        ax.set_ylim(bottom=0)
        ax.xaxis.set_major_locator(MaxNLocator(nbins=5, integer=True))          # whole years, not 2007.5
    for ax in axes.ravel()[n:]:
        ax.set_axis_off()
    h, l = axes.ravel()[0].get_legend_handles_labels()
    if any_gap:
        h.append(plt.Line2D([], [], color="#77756f", lw=1.0, ls=(0, (3.5, 2))))
        l.append("Not published (bridged)")
    h, l = list(dict(zip(l, h)).values()), list(dict(zip(l, h)).keys())     # one entry per label
    fig.legend(h, l, loc="lower center", ncol=min(len(l), 6), fontsize=6.5, bbox_to_anchor=(0.5, -0.04))
    fig.suptitle(title, fontweight="bold", fontsize=10, x=0.02, ha="left")
    fig.tight_layout()
    return _png(fig)


def basket_total(total: pd.DataFrame, models: list[str], year_t: int, title: str) -> bytes:
    fig, ax = plt.subplots(figsize=(7, 3))
    for m in models:
        d = total[(total["model"] == m) & (total["year"] <= year_t + 1)].sort_values("year")
        c = MODEL_COLORS.get(m, "#898781")
        ax.fill_between(d["year"], d["lo"], d["hi"], color=c, alpha=0.1, lw=0)
        ax.plot(d["year"], d["pred"], color=c, lw=1.2, ls=":", label=m)
    a = total.drop_duplicates("year").sort_values("year")
    a = a[a["year"] <= year_t + 1]
    ax.plot(a["year"], a["actual"], color="#77756f", marker="o", ms=3, lw=1.4, label="Actual")
    ax.set_ylim(bottom=0)
    ax.set_ylabel("Rate per 100,000")
    ax.legend(fontsize=7, ncol=4)
    ax.set_title(title, loc="left")
    return _png(fig)


def moran_chart(rates: pd.DataFrame, resid: pd.DataFrame | None, title: str) -> bytes:
    fig, ax = plt.subplots(figsize=(7, 2.8))
    if len(rates):
        ax.plot(rates["year"], rates["I"], color="#2a78d6", marker="o", ms=3, label="Log rates")
        sig = rates[rates["p_sim"] < 0.05]
        ax.scatter(sig["year"], sig["I"], s=40, facecolor="none", edgecolor="#2a78d6", lw=0.8)
    if resid is not None and len(resid):
        ax.plot(resid["year"], resid["I"], color="#eb6834", marker="s", ms=3, label="Forecast errors")
        sig = resid[resid["p_sim"] < 0.05]
        ax.scatter(sig["year"], sig["I"], s=40, facecolor="none", edgecolor="#eb6834", lw=0.8)
    ax.axhline(0, color=INK_SOFT, lw=0.6)
    ax.set_ylabel("Moran's I")
    if ax.get_legend_handles_labels()[0]:          # a three-county state can have no testable year
        ax.legend(fontsize=7)
    ax.set_title(title + "  (circled: permutation p < 0.05)", loc="left")
    return _png(fig)


def coef_bars(coefs: pd.DataFrame, title: str, top: int = 18) -> bytes:
    c = coefs.copy()
    c["abs"] = c["coef"].abs()
    c = c[c["abs"] > 1e-10].sort_values("abs", ascending=True).tail(top)
    fig, ax = plt.subplots(figsize=(7, 0.22 * max(len(c), 3) + 0.8))
    ax.barh(c["feature"], c["coef"], color=np.where(c["coef"] > 0, "#2a78d6", "#eb6834"))
    ax.axvline(0, color=INK_SOFT, lw=0.6)
    ax.tick_params(axis="y", labelsize=6.5)
    ax.set_xlabel("Standardized coefficient")
    ax.set_title(title, loc="left")
    return _png(fig)


def spec_bars(tab: pd.DataFrame, title: str) -> bytes:
    fig, ax = plt.subplots(figsize=(7, 0.32 * len(tab) + 0.8))
    t = tab.iloc[::-1]
    ax.barh(t["Specification"], t["RMSE (log)"], color=["#77756f" if s.startswith("Naive") else "#2a78d6"
                                                         for s in t["Specification"]])
    for y, v in enumerate(t["RMSE (log)"]):
        ax.text(v, y, f" {v:.3f}", va="center", fontsize=6.5)
    ax.set_xlabel("Back-test RMSE, log scale (lower is better)")
    ax.set_title(title, loc="left")
    return _png(fig)


# =====================================================================================================================
# Index LASSO (D-85)
# =====================================================================================================================
def acf_pacf(lres: dict, measure: str) -> bytes:
    """ACF (left) and PACF (right) of one regional index series, a row per region R1-R4: bars by lag, the ±1.96/√n band
    shaded. A region that was not run, or has too few years, says so in its row.
    # R: par(mfrow = c(4, 2)); for (r in regions) { acf(w[[r]]); pacf(w[[r]]) }"""
    from .config import REGIONS
    from .index_lasso import acf_note, region_label
    A = lres["section1"]["acf"]
    fig, axes = plt.subplots(len(REGIONS), 2, figsize=(6.4, 1.45 * len(REGIONS)), sharex=True, sharey=True)
    for i, r in enumerate(REGIONS):
        d = A[(A["measure"] == measure) & (A["region"] == r)]
        for ax, col in zip(axes[i], ("acf", "pacf")):
            ax.set_title(f"{region_label(lres, r)}: {col.upper()}" + (f", {acf_note(lres, measure, r)}" if col == "acf"
                                                                      else ""), loc="left", fontsize=7)
            ax.set_ylim(-1.08, 1.08)
            ax.set_xlim(0.3, 10.7)
            ax.axhline(0, color=INK_SOFT, lw=0.6)
            if len(d):
                ax.axhspan(-d["band"].iat[0], d["band"].iat[0], color=REGION_COLORS[r], alpha=0.13, lw=0)
                ax.vlines(d["lag"], 0, d[col], color=REGION_COLORS[r], lw=2.2)
                ax.plot(d["lag"], d[col], "o", color=REGION_COLORS[r], ms=3.2)
            ax.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=10))
    for ax in axes[-1]:
        ax.set_xlabel("Lag (years)", fontsize=7)
    fig.tight_layout(h_pad=0.7)
    return _png(fig)
