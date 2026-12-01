"""Methods tab: the same mathematical report that every PDF carries as its appendix (methods.py), rendered as HTML
with locally rendered SVG equations (no MathJax, no network).

# R: withMathJax(includeMarkdown("methods.md")) would be the Shiny-for-R analogue.
"""
from __future__ import annotations

import base64
import html
import re

from shiny import module, ui

from .. import methods

# One type size for all mathematics on the page (2026-12-01, D-68): display equations and inline $...$ math are drawn
# at the same point size and shown at their natural size, so a symbol reads the same in a paragraph as in an equation.
EQ_PT = 15


def _eq(tex: str):
    svg = methods.render_equation(tex, "svg", EQ_PT)
    uri = "data:image/svg+xml;base64," + base64.b64encode(svg).decode()
    return ui.div(ui.tags.img(src=uri, alt=tex), class_="stif-eq")


def _inline(tex: str) -> str:
    """Inline math as an <img> at the display size, its baseline on the text baseline.
    # R: katex::katex_html(tex, displayMode = FALSE)"""
    svg, base = methods.render_inline(tex, EQ_PT)
    uri = "data:image/svg+xml;base64," + base64.b64encode(svg).decode()
    return (f'<img class="stif-math" src="{uri}" alt="{html.escape(tex)}" '
            f'style="vertical-align:-{base:.2f}pt"/>')


def _md(text: str):
    # Inline $...$ math becomes SVGs at the display equations' size.
    parts = re.split(r"(\$[^$]+\$)", text)
    return ui.markdown("".join(_inline(p) if p.startswith("$") and p.endswith("$") and len(p) > 2 else p
                               for p in parts))


def content():
    blocks = [ui.h3("Methods: models, assumptions, weightings and formulas", class_="mt-2"),
              ui.markdown("This page and the mathematical appendix of every PDF report are generated from one source "
                          "(`stif/methods.py`), so they always agree. Each report states which of these methods and "
                          "settings it used, in its configuration record.")]
    toc = []
    for key, sec in methods.sections().items():
        toc.append(ui.tags.li(ui.tags.a(sec["title"], href=f"#m-{key}")))
        blocks.append(ui.h4(sec["title"], id=f"m-{key}"))
        for kind, b in sec["blocks"]:
            if kind == "p":
                blocks.append(_md(b))
            elif kind == "eq":
                blocks.append(_eq(b))
            elif kind == "ul":
                blocks.append(_md("\n".join(f"- {x}" for x in b)))
            elif kind == "h":
                blocks.append(ui.h6(b, class_="mt-3"))
    blocks.insert(2, ui.tags.ul(*toc))
    return ui.div(*blocks, class_="stif-methods")


@module.ui
def panel_ui():
    return content()
