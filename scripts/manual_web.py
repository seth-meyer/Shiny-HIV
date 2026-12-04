"""
scripts/manual_web.py -- the web copy of the user manual (D-72): docs/USER_MANUAL.ipynb split into one page per
chapter, with every Plotly figure also saved as HTML, so a static rendering (nbconvert, then Posit Connect Cloud) draws
the figures, dropdowns and sliders.

    uv run python scripts/manual_web.py        # writes docs/manual_cache/web/site/*.ipynb (git-ignored)

Pages (Seth, 2026-12-04: "one page for each chapter, instead of one huge page"): index (the title, how to use the
manual and the contents, everything before chapter 1) and one notebook per numbered chapter, NN-<slug>.ipynb, each with
a bar at the top and the bottom (previous chapter, contents, next chapter). A link to an anchor on another page becomes
a link to that page and anchor, so the contents and the cross-references keep working.

The notebook itself keeps only the Plotly JSON (VS Code and JupyterLab draw it; nbconvert does not). The HTML added
here draws the same JSON with plotly.js from the Plotly CDN, at the version the plotly package bundles, with the
notebook's renderer config (no scroll zoom: maps zoom only by their Base view / Zoom in 2x buttons, D-70). plotly.js
is loaded once per page, with the page's AMD loader (require.js, which nbconvert's template includes) set aside while
it loads, so plotly.js defines window.Plotly instead of registering an anonymous AMD module. A note on the index page
says the web copy is read-only and where the runnable notebook is.

Deploy with scripts/deploy_manual_connect_cloud.sh (it runs this, nbconvert and rsconnect).

# R: the counterpart is bookdown (one HTML page per chapter) of .Rmd files whose plotly widgets carry their own JS.
"""
from __future__ import annotations

import copy
import json
import re
import shutil
from pathlib import Path

import plotly.offline

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "docs" / "USER_MANUAL.ipynb"
SITE = ROOT / "docs" / "manual_cache" / "web" / "site"
TITLE = "Shiny-HIV user manual"
PLOTLY_JS = f"https://cdn.plot.ly/plotly-{plotly.offline.get_plotlyjs_version()}.min.js"
CONFIG = {"scrollZoom": False, "displaylogo": False, "responsive": False}
KEY = "application/vnd.plotly.v1+json"
CHAPTER = re.compile(r"^## (\d+)\. (.*)$", re.M)
ANCHOR = re.compile(r'<a id="([^"]+)"')

LOADER = """<script>
(function () {
  if (window.__manualPlotly) return;
  window.__manualPlotly = {queue: [], ready: false};
  var amd = window.define;                     // set aside require.js while plotly.js loads (see module docstring)
  window.define = undefined;
  var s = document.createElement("script");
  s.src = "%s";
  s.onload = function () {
    window.define = amd;
    window.__manualPlotly.ready = true;
    window.__manualPlotly.queue.forEach(function (f) { f(); });
  };
  document.head.appendChild(s);
})();
</script>""" % PLOTLY_JS

NOTE = """> **Web copy.** This is the read-only web version of the Shiny-HIV user manual, one page per chapter (the contents
> below link to each). Every figure is live: hover over it, use its dropdowns, sliders and zoom buttons. The *Try it*
> cells show their code and the output it gave; to change a setting and run a cell yourself, open the notebook in the
> project: clone [github.com/seth-meyer/Shiny-HIV](https://github.com/seth-meyer/Shiny-HIV) (branch `user-manual`),
> then run `uv sync`, `uv run python scripts/build_manual.py --refresh` and open `docs/USER_MANUAL.ipynb`."""


def figure_html(fig: dict, k: int) -> str:
    """One figure as a div and a script that draws it once plotly.js has loaded (the loader runs once per page).
    # R: htmlwidgets::saveWidget(plotly::as_widget(fig), selfcontained = FALSE)"""
    payload = json.dumps({"data": fig.get("data", []), "layout": fig.get("layout", {}), "config": CONFIG},
                         separators=(",", ":")).replace("</", "<\\/")
    return (f'{LOADER}\n<div id="manual-fig-{k}"></div>\n<script>\n(function () {{\n'
            f'  var f = {payload};\n'
            f'  function draw() {{ Plotly.newPlot("manual-fig-{k}", f.data, f.layout, f.config); }}\n'
            f'  if (window.__manualPlotly.ready) draw(); else window.__manualPlotly.queue.push(draw);\n'
            f'}})();\n</script>')


def md_cell(text: str, cid: str) -> dict:
    return {"cell_type": "markdown", "id": cid, "metadata": {}, "source": text.splitlines(keepends=True)}


def split(cells: list[dict]) -> list[dict]:
    """[{n, title, stem, cells}] : the index (everything before chapter 1), then one entry per '## N. Title' cell.
    # R: split(cells, cumsum(grepl("^## [0-9]+\\\\. ", headings)))"""
    pages = [{"n": 0, "title": "Contents", "stem": "index", "cells": []}]
    for c in cells:
        m = CHAPTER.search("".join(c["source"])) if c["cell_type"] == "markdown" else None
        if m:
            n, title = int(m.group(1)), m.group(2).strip()
            words = re.sub(r"[^a-z0-9 ]", "", title.lower()).split()
            slug = "-".join(words)[:48].rstrip("-").rsplit("-", 1)[0] if len("-".join(words)) > 48 else "-".join(words)
            pages.append({"n": n, "title": title, "stem": f"{n:02d}-{slug}", "cells": []})
        pages[-1]["cells"].append(c)
    return pages


def main() -> int:
    nb = json.loads(SRC.read_text(encoding="utf-8"))
    cells = copy.deepcopy(nb["cells"])
    k = 0
    for cell in cells:                                   # every figure also as HTML
        for out in cell.get("outputs", []):
            fig = (out.get("data") or {}).get(KEY)
            if fig is not None:
                k += 1
                out["data"] = {"text/html": figure_html(fig, k).splitlines(keepends=True),
                               "text/plain": out["data"].get("text/plain", "")}
    first_md = next(i for i, c in enumerate(cells) if c["cell_type"] == "markdown")
    cells.insert(first_md + 1, md_cell(NOTE, "web-copy-note"))
    pages = split(cells)
    home = {}                                            # anchor -> page file
    for p in pages:
        for c in p["cells"]:
            if c["cell_type"] == "markdown":
                for a in ANCHOR.findall("".join(c["source"])):
                    home[a] = p["stem"] + ".html"
    n_links = 0
    for p in pages:                                      # links to anchors on other pages
        here = p["stem"] + ".html"

        def relink(m):
            nonlocal n_links
            target = home.get(m.group(1))
            if target and target != here:
                n_links += 1
                return f"]({target}#{m.group(1)})"
            return m.group(0)
        for c in p["cells"]:
            if c["cell_type"] == "markdown":
                c["source"] = re.sub(r"\]\(#([^)]+)\)", relink, "".join(c["source"])).splitlines(keepends=True)
    if SITE.exists():
        shutil.rmtree(SITE)
    SITE.mkdir(parents=True)
    for i, p in enumerate(pages):
        if i:                                            # navigation bars on chapter pages
            prev, nxt = pages[i - 1], pages[i + 1] if i + 1 < len(pages) else None
            left = f"[← {prev['n']}. {prev['title']}]({prev['stem']}.html)" if prev["n"] else "[← Front page](index.html)"
            right = f" · [{nxt['n']}. {nxt['title']} →]({nxt['stem']}.html)" if nxt else ""
            bar = f"{left} · [Contents](index.html){right}"
            p["cells"].insert(0, md_cell(f"*{TITLE}* · {bar}", f"nav-top-{i}"))
            p["cells"].append(md_cell(f"---\n\n{bar}", f"nav-bottom-{i}"))
        page = {**nb, "cells": p["cells"], "metadata": {**nb["metadata"],
                "title": TITLE if not p["n"] else f"{p['n']}. {p['title']} · {TITLE}"}}
        (SITE / f"{p['stem']}.ipynb").write_text(json.dumps(page, indent=1, ensure_ascii=False) + "\n",
                                                 encoding="utf-8")
    print(f"wrote {SITE}: {len(pages)} pages, {k} figures as HTML (plotly.js "
          f"{PLOTLY_JS.rsplit('-', 1)[1][:-7]}), {n_links} links to other pages")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
