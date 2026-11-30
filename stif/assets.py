"""Report Assets: everything needed to rebuild a report by hand, from its results, in Quarto (Typst).

A report's Builder (reports.py) logs every element it places: headings, paragraphs, bullet lists, equations, figures
(the same PNG bytes that go into the PDF) and tables (the numbers behind each table plus its display rule,
tables.NumTable / LongTable). This module turns that log into a folder:

    report.qmd               the report as Quarto Markdown (format: typst), citing every figure and table
    figures/figNN-*.png      every graph and map in the PDF, at print resolution
    tables/tabNN-*.csv       the numbers behind each table, full precision, one column per quantity
    tables/_stif_tables.R    the display rules in R (stif_ci, stif_count, ...): each table's chunk in report.qmd reads
                             its CSV, builds the printed table with them and draws it with tinytable::tt()
    tables/tabNN-*.md        the printed table as a Markdown pipe table: a fallback for rendering without R
    record.json              the configuration record (same hash as the PDF)
    README.md                what is where and how to render

Typst compiles without a LaTeX installation; tinytable draws the same tables in Typst, HTML or Word, so
`quarto render report.qmd --to html` works too. Nothing is recomputed: the folder is the report's results, not its
analysis (the reproduction code in codegen.py is the analysis).

# R: quarto::quarto_render("report.qmd"); tinytable::save_tt(tt(out), "table.tex") gives LaTeX if ever needed.
"""
from __future__ import annotations

import io
import json
import re
import zipfile

import pandas as pd

from .config import APP_VERSION
from .tables import R_HELPERS



def _slug(text: str, words: int = 5) -> str:
    w = re.sub(r"[^a-z0-9 ]+", " ", re.sub(r"\$[^$]*\$", " ", text.lower())).split()
    return "-".join(w[:words]) or "item"


def _cell(v) -> str:
    from .reports import _fmt_cell                         # the PDF's own formatting, so the numbers match
    return _fmt_cell(v).replace("\n", " ")


# ---- Markdown -------------------------------------------------------------------------------------------------------
def md_table(df: pd.DataFrame) -> str:
    """A pipe table (Pandoc/Quarto); '|' in cells is escaped."""
    esc = lambda s: str(s).replace("|", r"\|")          # noqa: E731
    head = "| " + " | ".join(esc(c) for c in df.columns) + " |"
    rule = "|" + "|".join("---" for _ in df.columns) + "|"
    body = ["| " + " | ".join(esc(_cell(v)) for v in row) + " |" for row in df.itertuples(index=False)]
    return "\n".join([head, rule, *body]) + "\n"


# ---- Quarto ---------------------------------------------------------------------------------------------------------
def _yaml_str(s: str) -> str:
    return json.dumps(s, ensure_ascii=False)            # a JSON string is a valid YAML double-quoted scalar


def _equation(tex: str) -> str:
    t = tex.strip()
    if t.startswith("$") and t.endswith("$") and t.count("$") == 2:
        return f"$$\n{t[1:-1]}\n$$"
    return t                                               # mixed text and math: keep as a paragraph


SETUP = """```{r}
#| include: false
library(tinytable)
source("tables/_stif_tables.R")
```

"""


def _tt_call(df: pd.DataFrame) -> str:
    """tt() sized like the PDF: wide or wordy tables get the full width (cells wrap) and a smaller font."""
    width = max((sum(min(len(str(v)), 60) for v in r) for r in df.astype(str).itertuples(index=False)), default=0)
    wide = df.shape[1] > 6 or width + sum(len(str(c)) for c in df.columns) / 2 > 90
    return 'tt(out, width = 1) |> style_tt(fontsize = 0.8)' if wide else "tt(out)"


def build(capture: dict, rec: dict, kind: str) -> tuple[bytes, str]:
    """Zip bytes and file name of the Report Assets for one report (capture = the Builder's log and title block)."""
    log, meta = capture["log"], capture.get("meta", {})
    tag = {"sti_index": "index", "sti_index_ols": "index_ols"}.get(kind, "forecast")
    top = f"report_assets_{tag}_{rec['state']}_{rec['config_hash']}"
    files: dict[str, bytes] = {}
    body = []
    fig_ids, tab_ids = {}, {}
    nx = 0                                                  # unnumbered (configuration-record) tables
    for el in log:
        k = el["kind"]
        if k == "h1":
            body.append(f"# {el['text']}\n")
        elif k == "h2":
            body.append(f"## {el['text']}\n")
        elif k == "p":
            text = el["text"]
            body.append(f"::: {{.small}}\n{text}\n:::\n" if el.get("style") == "note" else f"{text}\n")
        elif k == "ul":
            body.append("\n".join(f"- {it}" for it in el["items"]) + "\n")
        elif k == "eq":
            body.append(_equation(el["tex"]) + "\n")
        elif k == "pagebreak":
            body.append("{{< pagebreak >}}\n")
        elif k == "figure":
            stem = f"fig{el['n']:02d}-{_slug(el['caption'])}"
            fid = f"fig-{el['n']:02d}"
            fig_ids[el["n"]] = fid
            files[f"figures/{stem}.png"] = el["png"]
            width = f"{round(100 * el.get('width', 1.0))}%"
            body.append(f"![{el['caption']}](figures/{stem}.png){{#{fid} width=\"{width}\"}}\n")
        elif k == "table":
            df, num, n = el["df"], el["num"], el.get("n")
            if not n:
                nx += 1
            stem = f"tab{n:02d}-{_slug(el['caption'])}" if n else f"tabx{nx:02d}-{_slug(el['caption'] or 'record')}"
            tid = f"tbl-{n:02d}" if n else None
            if n:
                tab_ids[n] = tid
            files[f"tables/{stem}.csv"] = num.data.to_csv(index=False).encode()
            files[f"tables/{stem}.md"] = md_table(df).encode()
            opts = ([f"#| label: {tid}", f"#| tbl-cap: {_yaml_str(el['caption'])}"] if tid else [])
            chunk = "\n".join(["```{r}", *opts, num.r_code(f"tables/{stem}.csv"), _tt_call(df), "```"])
            if not tid and el["caption"]:
                body.append(f"**{el['caption']}**\n")
            body.append(chunk + "\n")
            body += [f"::: {{.small}}\n{note}\n:::\n" for note in el["notes"]]
    text = "\n".join(body)
    # "Figure 3" / "Table 2" in the prose become Quarto cross-references
    text = re.sub(r"\b[Ff]igure (\d+)\b", lambda m: f"@{fig_ids[int(m.group(1))]}" if int(m.group(1)) in fig_ids
                  else m.group(0), text)
    text = re.sub(r"\b[Tt]able (\d+)\b", lambda m: f"@{tab_ids[int(m.group(1))]}" if int(m.group(1)) in tab_ids
                  else m.group(0), text)
    subtitle = " · ".join(meta.get("subtitles", []))
    head = "\n".join([
        "---",
        f"title: {_yaml_str(meta.get('title', 'Shiny-HIV report'))}",
        *([f"subtitle: {_yaml_str(subtitle)}"] if subtitle else []),
        *([f"author: {_yaml_str(meta['author'])}"] if meta.get("author") else []),
        f"date: {_yaml_str(str(rec.get('generated', ''))[:10])}",
        "format:",
        "  typst:",
        "    papersize: us-letter",
        "    margin:",
        "      x: 1in",
        "      y: 1in",
        "    fontsize: 10pt",
        "    include-in-header:",
        "      text: |",
        "        #show figure: set block(breakable: true)",
        "execute:",
        "  echo: false",
        "  warning: false",
        "  message: false",
        "crossref:",
        "  fig-prefix: Figure",
        "  tbl-prefix: Table",
        "---",
        "",
        f"<!-- Rebuilt from Shiny-HIV {APP_VERSION} report {rec['report_type']} {rec['state']}, configuration "
        f"{rec['config_hash']} ({rec.get('generated', '')}). Every figure and table is a file under figures/ and "
        "tables/; edit freely. Render: quarto render report.qmd (Typst; --to html also works) -->",
        "",
        f"Configuration `{rec['config_hash']}`.",
        "",
        "",
    ])
    files["report.qmd"] = (head + SETUP + text).encode()
    files["tables/_stif_tables.R"] = R_HELPERS.encode()
    files["record.json"] = json.dumps(rec, indent=1, default=str).encode()
    n_fig = sum(1 for f in files if f.startswith("figures/"))
    n_tab = sum(1 for f in files if f.startswith("tables/") and f.endswith(".md"))
    files["README.md"] = README.format(title=meta.get("title", ""), hash=rec["config_hash"], n_fig=n_fig,
                                       n_tab=n_tab, top=top).encode()
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        for name, b in files.items():
            z.writestr(f"{top}/{name}", b)
    return buf.getvalue(), f"{top}.zip"


README = """# Report assets: {title}

Configuration `{hash}` (the hash in the PDF's footer and in `record.json`).

- `report.qmd`: the report as Quarto Markdown, rendered with Typst. Headings, text, equations and captions are the
  PDF's own; figures and tables are cited with Quarto cross-references (`@fig-01`, `@tbl-02`).
- `figures/`: {n_fig} PNG figures, the graphs and maps exactly as printed in the PDF.
- `tables/`: {n_tab} tables. Each `.csv` holds the numbers behind a table at full precision, one column per quantity
  (a slope and its interval are three columns, not one string). Each table's R chunk in `report.qmd` reads its CSV,
  builds the printed cells with the rules in `tables/_stif_tables.R` (the same rules the PDF used, so the digits
  match) and draws the table with `tinytable::tt()`. Change the look there: `style_tt()`, `group_tt()`,
  `format_tt()`. The `.md` files are the printed tables as Markdown, for rendering without R (replace a chunk with
  `{{{{< include tables/tabNN-....md >}}}}`). The `tabx` files are the configuration-record tables, unnumbered in the PDF.

Render: `quarto render report.qmd` (Typst, built into Quarto: no LaTeX needed) or `quarto render report.qmd --to
html`. Needs R with the knitr, rmarkdown and tinytable packages (`install.packages(c("knitr", "rmarkdown",
"tinytable"))`). Nothing is recomputed: these are the report's results. To recompute them, use the reproduction code
and parquet_data.zip from the same Report tab.
"""
