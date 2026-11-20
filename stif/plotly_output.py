"""Plotly output for Shiny (vendored from HW5's cs715-db-shiny.py, unchanged in behaviour, made module-aware).

Every update goes through Plotly.react on the same plot, so only what changed is redrawn and pan/zoom survive (with
`uirevision`). A plot whose output carries data-click-input sends each click to that Shiny input as
{location, customdata, n} (an event, so clicking the same county twice counts twice). plotly.js is served from the
plotly Python package, so the JS always matches the figure schema plotly.py writes; maps are `choroplethmap` traces on
a tile-free "white-bg" style, so nothing is fetched from the network. Maps open at the view that fits the state
in the window, zoom out no further than that, zoom in at most 3x, and pan only within a margin around the state.

# R: plotly::plotlyOutput() + renderPlotly() with plotlyProxy() for in-place updates and event_data("plotly_click").
"""
from __future__ import annotations

from pathlib import Path

import plotly
import plotly.io as pio
from htmltools import HTMLDependency, Tag
from plotly.offline import get_plotlyjs_version
from shiny import module, ui
from shiny.render.renderer import Jsonifiable, Renderer

PLOTLY_BINDING_JS = r"""
(function () {
  "use strict";
  let clicks = 0;
  function shown(el) { return el.offsetParent !== null && el.clientWidth > 0; }
  function showMessage(el, text) {
    clearMessage(el);
    const m = document.createElement("div");
    m.className = "stif-plotly-message";
    m.textContent = text;
    el.appendChild(m);
  }
  function clearMessage(el) {
    el.querySelectorAll(":scope > .stif-plotly-message").forEach((n) => n.remove());
  }
  function attachClick(el) {
    const id = el.dataset.clickInput;
    if (!id || el.__stifClick || typeof el.on !== "function") return;
    el.__stifClick = true;
    el.on("plotly_click", (ev) => {
      const pt = ev && ev.points && ev.points[0];
      if (!pt) return;
      const cd = pt.customdata;
      const loc = pt.location !== undefined ? pt.location : (Array.isArray(cd) ? cd[0] : cd);
      Shiny.setInputValue(id, {
        location: loc === undefined || loc === null ? null : String(loc),
        customdata: Array.isArray(cd) ? cd : (cd === undefined ? null : [cd]),
        n: ++clicks,
      }, { priority: "event" });
    });
  }
  // Maps (D-39): zoom out no further than the view that fits the state in the window (1:1), zoom in at most 3x past
  // it, and pan only within a margin around the state. The figure carries the state's box in layout.meta.stif_map
  // ({fit: [w, e, s, n], pan: optional wider box}); the limits are computed from the window's real size, a new view
  // (another state or figure) opens at that 1:1 frame, and the limits are recomputed when the window is resized.
  const MAX_ZOOM_IN = Math.log2(3);
  const PAN_MARGIN = 0.25;              // the view may move this share of the window past the 1:1 frame, each side
  const D2R = Math.PI / 180;
  const mercY = (lat) => Math.log(Math.tan(Math.PI / 4 + lat * D2R / 2));
  const latOf = (y) => (2 * Math.atan(Math.exp(y)) - Math.PI / 2) / D2R;
  function viewLimits(map, fit, pan) {
    const box = map.getContainer();
    const W = box.clientWidth, H = box.clientHeight;
    if (!W || !H) return null;
    const dx = Math.max(fit[1] - fit[0], 0.05) * D2R;
    const dy = Math.max(mercY(fit[3]) - mercY(fit[2]), 0.001);
    const zFit = Math.log2(2 * Math.PI * Math.min(W / dx, H / dy) / 512) - 0.12;   // MapLibre: 512-px world at z 0
    const px = 512 * Math.pow(2, zFit) / (2 * Math.PI);                            // pixels per radian at zFit
    const cx = (fit[0] + fit[1]) / 2 * D2R, cy = (mercY(fit[2]) + mercY(fit[3])) / 2;
    const hx = (W / 2 / px) * (1 + 2 * PAN_MARGIN), hy = (H / 2 / px) * (1 + 2 * PAN_MARGIN);
    let w = (cx - hx) / D2R, e = (cx + hx) / D2R, s = latOf(cy - hy), n = latOf(cy + hy);
    if (pan) { w = Math.min(w, pan[0]); e = Math.max(e, pan[1]); s = Math.min(s, pan[2]); n = Math.max(n, pan[3]); }
    return {zFit: zFit, center: [cx / D2R, latOf(cy)],
            bounds: [[Math.max(w, -180), Math.max(s, -85)], [Math.min(e, 180), Math.min(n, 85)]]};
  }
  function applyLimits(map, spec, reframe) {
    const lim = viewLimits(map, spec.fit, spec.pan);
    if (!lim) return;
    map.setMaxBounds(null);
    map.setMinZoom(-2);
    map.setMaxZoom(24);
    if (reframe) map.jumpTo({center: lim.center, zoom: lim.zFit});
    map.setMinZoom(lim.zFit);
    map.setMaxZoom(lim.zFit + MAX_ZOOM_IN);
    map.setMaxBounds(lim.bounds);
  }
  function limitView(el) {
    const fl = el._fullLayout;
    const lay = el._stif && el._stif.layout;
    const spec = lay && lay.meta && lay.meta.stif_map;
    if (!fl || !spec || !spec.fit) return;
    for (const k of Object.keys(fl)) {
      if (!/^map\d*$/.test(k) || !fl[k] || !fl[k]._subplot) continue;
      const m = fl[k]._subplot.map;
      if (!m || typeof m.setMaxZoom !== "function") continue;
      const rev = JSON.stringify([lay.uirevision, spec.fit]);
      const fresh = m.__stifRev !== rev;                   // a new view: open it at the 1:1 frame
      m.__stifRev = rev;
      m.__stifSpec = spec;
      if (fresh) m.__stifTouched = false;
      applyLimits(m, spec, fresh);
      if (!m.__stifResize) {
        m.__stifResize = true;
        // until the user moves the map, a resize (the window settling, a sidebar opening) re-fits it at 1:1
        m.on("movestart", (e) => { if (e && e.originalEvent) m.__stifTouched = true; });
        m.on("resize", () => applyLimits(m, m.__stifSpec, !m.__stifTouched));
      }
    }
  }
  async function draw(el) {
    const s = el._stif;
    if (!s) return;
    try {
      await Plotly.react(el, s.data, s.layout, s.config);
      clearMessage(el);
      attachClick(el);
      limitView(el);
    } catch (err) {
      console.error(err);
      showMessage(el, "Could not draw this chart: " + String((err && err.message) || err));
    }
  }
  const resizer = new ResizeObserver((entries) => {
    for (const { target } of entries) {
      if (!target._stif || !shown(target)) continue;
      if (!target._fullLayout) draw(target);
      else Plotly.Plots.resize(target);
    }
  });
  class PlotlyOutputBinding extends Shiny.OutputBinding {
    find(scope) { return $(scope).find(".stif-plotly"); }
    async renderValue(el, payload) {
      if (!payload) {
        el._stif = null;
        Plotly.purge(el);
        el.__stifClick = false;
        return;
      }
      const fig = JSON.parse(payload.fig);
      el._stif = { data: fig.data || [], layout: fig.layout || {},
                   config: Object.assign({ displaylogo: false }, payload.config || {}) };
      if (!el.__stifObserved) { resizer.observe(el); el.__stifObserved = true; }
      if (shown(el)) await draw(el);
    }
    renderError(el, err) {
      el._stif = null;
      Plotly.purge(el);
      el.__stifClick = false;
      clearMessage(el);
      if (err && err.message) showMessage(el, err.message);
    }
    clearError(el) { clearMessage(el); }
  }
  Shiny.outputBindings.register(new PlotlyOutputBinding(), "stif.plotlyOutput");
})();
"""

_PLOTLY_JS = HTMLDependency(
    "plotly-js", get_plotlyjs_version(),
    source={"subdir": str(Path(plotly.__file__).parent / "package_data")},
    script={"src": "plotly.min.js"}, all_files=False,
)
MAP_CONFIG = {"displaylogo": False, "scrollZoom": True, "doubleClick": "reset"}
CHART_CONFIG = {"displaylogo": False}


def output_plotly(id: str, *, click_input: str | None = None) -> Tag:
    """Placeholder for a render_plotly output (module-aware: ids are resolved in the calling module's namespace)."""
    attrs = {"data-click-input": module.resolve_id(click_input)} if click_input else {}
    return ui.div(_PLOTLY_JS, id=module.resolve_id(id), class_="stif-plotly", **attrs)


class render_plotly(Renderer[tuple]):
    """Decorate a function returning (figure, config), a figure, or None for no plot."""

    def auto_output_ui(self) -> Tag:
        return output_plotly(self.output_id)

    async def transform(self, value) -> Jsonifiable:
        fig, config = value if isinstance(value, tuple) else (value, CHART_CONFIG)
        return {"fig": pio.to_json(fig, validate=False), "config": config}
