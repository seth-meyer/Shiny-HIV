"""Methods tab: the same mathematical report that every PDF carries as its appendix (methods.py), rendered as HTML
with locally rendered SVG equations (no MathJax, no network).

# R: withMathJax(includeMarkdown("methods.md")) would be the Shiny-for-R analogue.
"""
from __future__ import annotations

import base64

from shiny import module, ui

from .. import methods


def _eq(tex: str):
    svg = methods.render_equation(tex, "svg", 15)
    uri = "data:image/svg+xml;base64," + base64.b64encode(svg).decode()
    return ui.div(ui.tags.img(src=uri, alt=tex), class_="stif-eq")


def _md(text: str):
    # Inline $...$ math becomes small SVGs too.
    import re
    parts = re.split(r"(\$[^$]+\$)", text)
    out = []
    for p in parts:
        if p.startswith("$") and p.endswith("$") and len(p) > 2:
            svg = methods.render_equation(p, "svg", 12)
            uri = "data:image/svg+xml;base64," + base64.b64encode(svg).decode()
            out.append(f'<img src="{uri}" alt="{p}" style="height:1.15em;vertical-align:-0.25em"/>')
        else:
            out.append(p)
    return ui.markdown("".join(out))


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
