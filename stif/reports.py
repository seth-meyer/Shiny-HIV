"""PDF reports: the STI Index workup for any state and the forecasting (ML) report with selectable sections.

Every report, of either kind:
  * opens with a configuration summary and closes with the complete configuration record (state, counties, regional
    assignments, index base year, weighting configuration, model specifications, evaluation period, suppression mode,
    data-file versions), identified by a hash of the record;
  * carries the mathematical appendix (methods.py) for the models, assumptions, weightings and formulas it used,
    unless the Report tab's toggle leaves it out (recorded as math_appendix; not part of the hash);
  * can be exported as Report Assets: a Quarto source (report.qmd, Typst) plus every figure (PNG) and the numbers
    behind every table (CSV, printed by tinytable with the PDF's own rules), from the Builder's log (stif/assets.py);
  * is archived with its record: reports/<stamp>_<kind>_<state>_<hash>.pdf and .json, plus one line in
    reports/report_log.jsonl. The record's hash is also written into the PDF's metadata (Subject).

Built with reportlab (pure Python); equations and inline math are matplotlib mathtext images, so no LaTeX is needed.

# R: the equivalent is a parameterised Quarto report (quarto::quarto_render(execute_params = list(...))) whose params
#    are written to a sidecar JSON next to the PDF.
"""
from __future__ import annotations

import hashlib
import io
import json
import re
import tempfile
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
from reportlab.lib import colors
from reportlab.lib.enums import TA_LEFT
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import inch
from reportlab.lib.utils import ImageReader
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import (Image, KeepTogether, PageBreak, Paragraph, SimpleDocTemplate, Spacer, Table,
                                TableStyle)

from . import data, methods, watchdog
from . import pdf_figures as pf
from .tables import NumTable
from .tables import clean as tables_clean
from .config import (APP_VERSION, HASH_VERSION, LABEL, REPORT_ARCHIVE, REPORT_LOG, REPORTS_DIR, SHORT, STATE_NAMES, STIS,
                     SUPPRESSION_MODES)

# ---------------------------------------------------------------------------------------------------------------------
# Fonts and styles (DejaVu ships with matplotlib, so the glyphs ≥ × ² − render on every machine)
# ---------------------------------------------------------------------------------------------------------------------
_FONTS_DONE = False


def _fonts():
    global _FONTS_DONE
    if _FONTS_DONE:
        return
    import matplotlib
    ttf = Path(matplotlib.get_data_path()) / "fonts" / "ttf"
    for name, file in (("Serif", "DejaVuSerif.ttf"), ("Serif-Bold", "DejaVuSerif-Bold.ttf"),
                       ("Serif-Italic", "DejaVuSerif-Italic.ttf"), ("Serif-BoldItalic", "DejaVuSerif-BoldItalic.ttf"),
                       ("Sans", "DejaVuSans.ttf"), ("Sans-Bold", "DejaVuSans-Bold.ttf"),
                       ("Mono", "DejaVuSansMono.ttf")):
        pdfmetrics.registerFont(TTFont(name, str(ttf / file)))
    from reportlab.pdfbase.pdfmetrics import registerFontFamily
    registerFontFamily("Serif", normal="Serif", bold="Serif-Bold", italic="Serif-Italic", boldItalic="Serif-BoldItalic")
    registerFontFamily("Sans", normal="Sans", bold="Sans-Bold", italic="Sans", boldItalic="Sans-Bold")
    _FONTS_DONE = True


def _styles():
    _fonts()
    s = {
        "title": ParagraphStyle("title", fontName="Serif", fontSize=17, leading=21, alignment=1, spaceAfter=4),
        "subtitle": ParagraphStyle("subtitle", fontName="Serif", fontSize=11, leading=14, alignment=1, spaceAfter=2),
        "author": ParagraphStyle("author", fontName="Serif", fontSize=11, leading=14, alignment=1, spaceAfter=14),
        "h1": ParagraphStyle("h1", fontName="Serif-Bold", fontSize=13.5, leading=17, spaceBefore=12, spaceAfter=6, keepWithNext=1),
        "h2": ParagraphStyle("h2", fontName="Serif-Bold", fontSize=11, leading=14, spaceBefore=8, spaceAfter=4, keepWithNext=1),
        "body": ParagraphStyle("body", fontName="Serif", fontSize=10, leading=13.4, spaceAfter=6, alignment=TA_LEFT),
        "bullet": ParagraphStyle("bullet", fontName="Serif", fontSize=10, leading=13.2, leftIndent=14,
                                 bulletIndent=4, spaceAfter=2.5),
        "caption": ParagraphStyle("caption", fontName="Serif", fontSize=9, leading=11.5, spaceBefore=3, spaceAfter=9),
        "note": ParagraphStyle("note", fontName="Serif", fontSize=8, leading=10, spaceAfter=2),
        "cell": ParagraphStyle("cell", fontName="Sans", fontSize=7.2, leading=8.6),
        "cellb": ParagraphStyle("cellb", fontName="Sans-Bold", fontSize=7.2, leading=8.6),
        "mono": ParagraphStyle("mono", fontName="Mono", fontSize=7, leading=8.6),
    }
    return s


# ---------------------------------------------------------------------------------------------------------------------
# Markdown-ish text with inline math -> reportlab markup
# ---------------------------------------------------------------------------------------------------------------------
class Builder:
    """Collects flowables; turns markdown-ish strings (**bold**, *italic*, `code`, $math$) into Paragraphs."""

    def __init__(self):
        self.st = _styles()
        self.story = []
        self.log = []          # what was placed, in order, for the Report Assets export (stif/assets.py)
        self.meta = {}
        self.tmp = tempfile.TemporaryDirectory(prefix="stif_report_")
        self._n = 0
        self.fig_n = 0
        self.tab_n = 0

    def _math_img(self, tex: str, size: float = 10) -> str:
        png = methods.render_equation(f"${tex}$", "png", int(size * 1.15), 300)
        self._n += 1
        p = Path(self.tmp.name) / f"m{self._n}.png"
        p.write_bytes(png)
        w, h = methods.equation_size(f"${tex}$", int(size * 1.15))
        return f'<img src="{p}" width="{w:.1f}" height="{h:.1f}" valign="{-h * 0.28:.1f}"/>'

    def md(self, text: str) -> str:
        parts = re.split(r"(\$[^$]+\$)", text)
        out = []
        for p in parts:
            if p.startswith("$") and p.endswith("$") and len(p) > 2:
                out.append(self._math_img(p[1:-1]))
                continue
            p = p.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
            p = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", p)
            p = re.sub(r"(?<![\w*])\*(?!\s)(.+?)(?<!\s)\*(?![\w*])", r"<i>\1</i>", p)
            p = re.sub(r"`(.+?)`", r'<font face="Mono" size="8.5">\1</font>', p)
            out.append(p)
        return "".join(out)

    def title_block(self, title: str, subtitles: list[str], author: str):
        self.meta = {"title": title, "subtitles": list(subtitles), "author": author}
        self.story += ([Paragraph(title, self.st["title"])] + [Paragraph(s, self.st["subtitle"]) for s in subtitles]
                       + ([Paragraph(author, self.st["author"])] if author else []))   # no author line when blank

    def h1(self, t):
        watchdog.beat(f"report: {t}")                    # progress for the hang watchdog (D-48)
        self.log.append({"kind": "h1", "text": t})
        self.story.append(Paragraph(self.md(t), self.st["h1"]))

    def h2(self, t):
        self.log.append({"kind": "h2", "text": t})
        self.story.append(Paragraph(self.md(t), self.st["h2"]))

    def p(self, t, style="body"):
        self.log.append({"kind": "p", "text": t, "style": style})
        self.story.append(Paragraph(self.md(t), self.st[style]))

    def bullets(self, items):
        self.log.append({"kind": "ul", "items": list(items)})
        for it in items:
            self.story.append(Paragraph(self.md(it), self.st["bullet"], bulletText="•"))
        self.story.append(Spacer(1, 4))

    def equation(self, tex: str):
        self.log.append({"kind": "eq", "tex": tex})
        png = methods.render_equation(tex, "png", 12, 300)
        w, h = methods.equation_size(tex, 12)
        scale = min(1.0, 6.4 * inch / w)
        img = Image(io.BytesIO(png), width=w * scale, height=h * scale)
        img.hAlign = "CENTER"
        self.story += [Spacer(1, 2), img, Spacer(1, 5)]

    def figure(self, png: bytes, caption: str, width: float = 6.5 * inch):
        ir = ImageReader(io.BytesIO(png))
        iw, ih = ir.getSize()
        # A heading straight before a figure travels with it. keepWithNext alone cannot do this for a figure taller
        # than the space left, because KeepTogether splits anything that would not fit on a fresh page either.
        head = []
        if self.story and isinstance(self.story[-1], Paragraph) and self.story[-1].style.name in ("h1", "h2"):
            head = [self.story.pop()]
        watchdog.beat()
        cap = (7.8 if head else 8.3) * inch          # 9 in frame minus heading and caption
        h = width * ih / iw
        if h > cap:
            width, h = width * cap / h, cap
        self.fig_n += 1
        self.log.append({"kind": "figure", "n": self.fig_n, "png": png, "caption": caption,
                         "width": min(1.0, width / (6.5 * inch))})
        img = Image(io.BytesIO(png), width=width, height=h)
        self.story.append(KeepTogether(head + [img, Paragraph(self.md(f"Figure {self.fig_n}: {caption}"),
                                                              self.st["caption"])]))
        return self.fig_n

    def table(self, df: pd.DataFrame, caption: str, notes: list[str] | None = None, col_widths=None,
              font_size: float | None = None, numbered: bool = True, num=None):
        """`num` (tables.NumTable or LongTable) is the table as numbers plus its display rule, for Report Assets;
        when it is given, df must be num.display(). Without it the table is taken as already numbers and text."""
        if df is None or df.empty:
            self.p("*(No rows for this table under the current configuration.)*", "note")
            return None
        df = tables_clean(df)                   # 15 significant digits, as the table's numbers (D-51)
        entry = {"kind": "table", "df": df.copy(), "caption": caption, "notes": list(notes or []),
                 "numbered": numbered, "num": num if num is not None else NumTable.auto(df)}
        self.log.append(entry)
        cell = ParagraphStyle("c", parent=self.st["cell"], fontSize=font_size or 7.2, leading=(font_size or 7.2) + 1.6)
        cellb = ParagraphStyle("cb", parent=self.st["cellb"], fontSize=font_size or 7.2,
                               leading=(font_size or 7.2) + 1.6)
        rows = [[Paragraph(self.md(str(c)), cellb) for c in df.columns]]
        for r in df.itertuples(index=False):
            rows.append([Paragraph(self.md(_fmt_cell(v)), cell) for v in r])
        avail = 6.5 * inch
        if col_widths is None:
            lens = np.array([max([len(str(df.columns[i]))] + [len(_fmt_cell(v)) for v in df.iloc[:, i]])
                             for i in range(df.shape[1])], dtype=float)
            heads = np.array([max(len(w) for w in str(c).split()) for c in df.columns], dtype=float)
            lens = np.clip(np.maximum(lens, heads + 1), 6, 38)
            col_widths = list(avail * lens / lens.sum())
        t = Table(rows, colWidths=col_widths, repeatRows=1)
        t.setStyle(TableStyle([
            ("LINEABOVE", (0, 0), (-1, 0), 0.9, colors.black), ("LINEBELOW", (0, 0), (-1, 0), 0.5, colors.black),
            ("LINEBELOW", (0, -1), (-1, -1), 0.9, colors.black), ("VALIGN", (0, 0), (-1, -1), "TOP"),
            ("TOPPADDING", (0, 0), (-1, -1), 2.2), ("BOTTOMPADDING", (0, 0), (-1, -1), 2.2),
            ("LEFTPADDING", (0, 0), (-1, -1), 3), ("RIGHTPADDING", (0, 0), (-1, -1), 3)]))
        n = None
        head = []
        if numbered:
            self.tab_n += 1
            n = self.tab_n
            entry["n"] = n
            head = [Paragraph(self.md(f"Table {n}: {caption}"), self.st["caption"])]
        elif caption:
            head = [Paragraph(self.md(caption), self.st["caption"])]
        foot = [Paragraph(self.md(x), self.st["note"]) for x in (notes or [])]
        self.story.append(KeepTogether(head + [t] + foot + [Spacer(1, 8)]) if len(df) < 28 else t)
        if len(df) >= 28:
            self.story[-1:] = head + [t] + foot + [Spacer(1, 8)]
        return n

    def page_break(self):
        self.log.append({"kind": "pagebreak"})
        self.story.append(PageBreak())

    def build(self, title: str, author: str, record: dict) -> bytes:
        buf = io.BytesIO()

        def footer(canvas, doc):
            watchdog.beat(f"report: laying out page {doc.page}")
            canvas.saveState()
            canvas.setFont("Serif", 8)
            canvas.setFillColor(colors.HexColor("#52514e"))
            canvas.drawCentredString(letter[0] / 2, 0.55 * inch, str(doc.page))
            canvas.drawString(inch, 0.55 * inch, f"config {record['config_hash']}")
            canvas.restoreState()

        doc = SimpleDocTemplate(buf, pagesize=letter, leftMargin=inch, rightMargin=inch, topMargin=inch,
                                bottomMargin=inch, title=title, author=author,
                                subject=f"Shiny-HIV report; configuration hash {record['config_hash']}",
                                creator=f"Shiny-HIV {APP_VERSION}",
                                keywords=json.dumps({k: record.get(k) for k in ("report_type", "state",
                                                                                 "index_base_year",
                                                                                 "config_hash")}))
        doc.build(self.story, onFirstPage=footer, onLaterPages=footer)
        self.tmp.cleanup()
        return buf.getvalue()


def _finish(b: Builder, title: str, author: str, rec: dict, capture: dict | None) -> bytes:
    """Build the PDF, and hand the Builder's log to `capture` (Report Assets); capture={'pdf': False} skips the PDF."""
    if capture is not None:
        capture.update(log=b.log, meta=b.meta)
        if capture.get("pdf") is False:
            b.tmp.cleanup()
            return b""
    return b.build(title, author, rec)


def _fmt_cell(v) -> str:
    if v is None or (isinstance(v, float) and np.isnan(v)):
        return "—"
    if isinstance(v, (float, np.floating)):
        return f"{v:,.3f}" if abs(v) < 10 else f"{v:,.1f}"
    if isinstance(v, (bool, np.bool_)):
        return "yes" if v else "no"
    return str(v)


# =====================================================================================================================
# Configuration record
# =====================================================================================================================
# Presentation, not configuration (D-33, D-46): the appendix toggle and the a-la-carte section choice change what is
# printed, never a number, so a PDF, its Report Assets and its reproduction code keep one hash whichever is chosen.
# The release (app_version) is recorded but replaced inside the hash by the frozen stamp hash_version (D-56). The data
# release (D-62) is a label for where the bytes came from; the bytes themselves are hashed through data_versions.
NOT_HASHED = ("generated", "config_hash", "pdf", "math_appendix", "report_sections", "hash_version", "data_release")


def record_hash(rec: dict) -> str:
    """The 12-character configuration hash of a record: SHA-256 of its JSON (sorted keys) without the NOT_HASHED keys,
    with app_version replaced by the record's hash_version (D-56). A record from before D-56 has no hash_version and
    is hashed with its own app_version, so every archived record still verifies: record_hash(rec) == rec["config_hash"].
    # R: core <- rec[setdiff(names(rec), NOT_HASHED)]; core$app_version <- rec$hash_version %||% rec$app_version
    #    substr(digest::digest(json_py, algo = "sha256", serialize = FALSE), 1, 12)
    #    (json_py: the bytes of Python's json.dumps(core, sort_keys=True), which jsonlite does not reproduce exactly)
    """
    core = {k: v for k, v in rec.items() if k not in NOT_HASHED}
    core["app_version"] = rec.get("hash_version", rec["app_version"])
    return hashlib.sha256(json.dumps(core, sort_keys=True, default=str).encode()).hexdigest()[:12]


def finalize_record(rec: dict) -> dict:
    """Add the timestamp, app version (the release, and the frozen stamp the hash uses, D-56), data versions, the data
    release they came from (D-62, not hashed) and the hash of the configuration (timestamp excluded)."""
    rec = dict(rec)
    rec["app_version"] = APP_VERSION
    rec["hash_version"] = HASH_VERSION
    rec["data_versions"] = data.data_versions()
    rec["data_release"] = data.STORE.describe()          # D-62: local folder or remote release
    rec["config_hash"] = record_hash(rec)
    rec["generated"] = datetime.now().isoformat(timespec="seconds")
    return rec


def archive(pdf: bytes, record: dict) -> Path | None:
    """Write the PDF and its JSON record to reports/ and append the record to reports/report_log.jsonl. Nothing is kept
    when the archive is off (SHINY_HIV_REPORT_ARCHIVE=off on a shared public server, config.REPORT_ARCHIVE)."""
    if not REPORT_ARCHIVE:
        return None
    REPORTS_DIR.mkdir(parents=True, exist_ok=True)
    stamp = datetime.now().strftime("%Y%m%d-%H%M%S")
    stem = f"{stamp}_{record['report_type']}_{record['state']}_{record['config_hash']}"
    path = REPORTS_DIR / f"{stem}.pdf"
    path.write_bytes(pdf)
    rec = dict(record, pdf=path.name)
    (REPORTS_DIR / f"{stem}.json").write_text(json.dumps(rec, indent=1, default=str))
    with open(REPORT_LOG, "a", encoding="utf-8") as fh:
        fh.write(json.dumps(rec, default=str) + "\n")
    return path


def archive_extra(bundle: bytes, record: dict, what: str) -> Path | None:
    """Keep a zip that belongs to a report (reproduction code, report assets) in reports/ beside the PDFs (not when the
    archive is off)."""
    if not REPORT_ARCHIVE:
        return None
    REPORTS_DIR.mkdir(parents=True, exist_ok=True)
    stamp = datetime.now().strftime("%Y%m%d-%H%M%S")
    path = REPORTS_DIR / f"{stamp}_{record['report_type']}_{record['state']}_{record['config_hash']}_{what}.zip"
    path.write_bytes(bundle)
    return path


def archive_code(bundle: bytes, record: dict) -> Path | None:
    """Keep a reproduction-code bundle in reports/ beside the PDFs (same configuration hash in the name)."""
    return archive_extra(bundle, record, "code")


def report_log() -> pd.DataFrame:
    if not REPORT_LOG.exists():
        return pd.DataFrame()
    rows = [json.loads(line) for line in REPORT_LOG.read_text(encoding="utf-8").splitlines() if line.strip()]
    return pd.DataFrame(rows)


def _record_summary_rows(rec: dict) -> list[tuple[str, str]]:
    w = rec.get("weighting", {})
    ev = rec.get("evaluation_period", {})
    regions = rec.get("regional_assignments", {})
    reg = "; ".join(f"{r} {v.get('name', '')} ({len(v.get('counties', []))})".replace("  ", " ")
                    for r, v in regions.items()) or "—"
    spec = rec.get("model_specifications", {})
    return [
        ("Report", f"{rec['report_type']} · generated {rec['generated']} · configuration {rec['config_hash']}"),
        ("State", f"{STATE_NAMES.get(rec['state'], rec['state'])} ({rec['state']})"),
        ("Counties", rec.get("counties_summary", "—")),
        ("Regional assignments", reg),
        ("Index base year", str(rec.get("index_base_year", "—"))),
        ("Weighting", ("population-weighted: " + w.get("source_label", "") + f", {w.get('pop_year', '')}")
         if w.get("enabled") else "unweighted (every county counts equally)"),
        ("Suppression", SUPPRESSION_MODES.get(rec.get("suppression_mode", ""), rec.get("suppression_mode", ""))),
        ("Model specification", spec.get("summary", "—")),
        ("Evaluation period", ev.get("summary", "—")),
    ] + ([("Mathematical appendix", "included" if rec["math_appendix"] else "left out (Report tab option)")]
         if "math_appendix" in rec else [])


def _record_section(b: Builder, rec: dict, full: bool):
    rows = _record_summary_rows(rec)
    df = pd.DataFrame(rows, columns=["Item", "Setting"])
    if not full:
        b.table(df, "", numbered=False, col_widths=[1.5 * inch, 5.0 * inch], font_size=7.4)
        return
    b.h1("Appendix: configuration record")
    b.p(f"Everything needed to regenerate this report. The same record is saved as JSON beside the archived PDF "
        f"(`reports/…_{rec['config_hash']}.json`) and appended to `reports/report_log.jsonl`.")
    b.table(df, "Configuration summary", col_widths=[1.5 * inch, 5.0 * inch], font_size=7.4)
    regions = rec.get("regional_assignments", {})
    if regions:
        rows = []
        for r, v in regions.items():
            names = ", ".join(f"{c['county']} ({c['fips']})" for c in v.get("counties", []))
            rows.append((f"{r} {v.get('name', '')}".strip(), len(v.get("counties", [])), names))
        excl = rec.get("excluded_counties", [])
        if excl:
            rows.append(("Not assigned (excluded)", len(excl), ", ".join(f"{c['county']} ({c['fips']})" for c in excl)))
        if not rec.get("regional_assignments_used", True):
            rows.append(("Note", "", "Recorded for completeness; this report does not use the regional assignment."))
        b.table(pd.DataFrame(_chunk_rows(rows, 2), columns=["Region", "Counties", "Assignment (county, FIPS)"]),
                "Regional assignments", col_widths=[1.2 * inch, 0.6 * inch, 4.7 * inch], font_size=6.6)
    for key, title in (("counties", "Counties"), ("weighting", "Weighting configuration"),
                       ("model_specifications", "Model specifications"), ("evaluation_period", "Evaluation period"),
                       ("data_versions", "Data files (SHA-256 of contents; before D-59, modification time)"),
                       ("data_release", "Data release (local folder or public release, D-62)")):
        val = rec.get(key)
        if not val:
            continue
        flat = _chunk_rows(_flatten(val), 1)
        b.table(pd.DataFrame(flat, columns=["Field", "Value"]), title, col_widths=[2.1 * inch, 4.4 * inch],
                font_size=6.6, numbered=False)


def _chunk_rows(rows, value_col: int, limit: int = 1500):
    """Split over-long cells (a 254-county list) into continuation rows: a table cell cannot span pages."""
    out = []
    for row in rows:
        v = str(row[value_col])
        if len(v) <= limit:
            out.append(tuple(row))
            continue
        pieces, cur = [], ""
        for tok in re.split(r"(?<=[,;]) ", v):
            if cur and len(cur) + len(tok) + 1 > limit:
                pieces.append(cur)
                cur = tok
            else:
                cur = f"{cur} {tok}" if cur else tok
        pieces.append(cur)
        for i, piece in enumerate(pieces):
            r = list(row) if i == 0 else [f"{row[0]} (cont.)"] + [""] * (len(row) - 1)
            r[value_col] = piece
            out.append(tuple(r))
    return out


def _flatten(d, prefix="") -> list[tuple[str, str]]:
    out = []
    if isinstance(d, dict):
        for k, v in d.items():
            out += _flatten(v, f"{prefix}{k}." if not isinstance(v, (dict,)) else f"{prefix}{k}.")
        return [(k.rstrip("."), v) for k, v in out]
    if isinstance(d, (list, tuple)):
        if d and isinstance(d[0], dict):
            if all(set(x) == {"fips", "county"} for x in d):          # county lists: "Dane County (55025)"
                return [(prefix.rstrip("."), ", ".join(f"{x['county']} ({x['fips']})" for x in d))]
            return [(prefix.rstrip("."), "; ".join(", ".join(f"{a}={b}" for a, b in x.items()) for x in d))]
        return [(prefix.rstrip("."), ", ".join(map(str, d)) if d else "—")]
    return [(prefix.rstrip("."), str(d))]


def _methods_appendix(b: Builder, keys, rec: dict):
    b.page_break()
    b.h1("Mathematical appendix: models, assumptions, weightings and formulas")
    w = rec.get("weighting", {})
    b.p(f"This appendix documents the methods used in this report (configuration {rec['config_hash']}). Settings in "
        f"force: suppression mode *{SUPPRESSION_MODES.get(rec.get('suppression_mode'), '')}*; weighting "
        f"*{'population-weighted (' + w.get('source_label', '') + ', ' + str(w.get('pop_year', '')) + ')' if w.get('enabled') else 'unweighted'}*"
        f"; {rec.get('model_specifications', {}).get('summary', '')}.")
    S = methods.sections()
    for k in keys:
        sec = S[k]
        b.h2(sec["title"])
        for kind, blk in sec["blocks"]:
            if kind == "p":
                b.p(blk)
            elif kind == "eq":
                b.equation(blk)
            elif kind == "ul":
                b.bullets(blk)
            elif kind == "h":
                b.p(f"**{blk}**")


# =====================================================================================================================
# STI Index report
# =====================================================================================================================
INDEX_SECTION_LABELS = {
    "summary": "Summary",
    "definitions": "Data and index definitions (region map, base rates)",
    "forecast": "2024 STI forecasts (models by region, bands)",
    "trends": "Trends in the regional index",
    "regressions": "Regressions (inference, slopes, Table 2)",
    "scatter": "County scatter (HIV prevalence and diagnoses)",
    "pooled_ols": "Pooled OLS by region (county-years, one STI at a time; off by default)",
    "index_ols": "Index OLS (regional time-series regressions; off by default)",
    "levels": "Levels: statewide-base index",
    "cross_section": "2024 cross-section",
    "performance": "Index performance (predictive check)",
    "suppression": "Observation status and suppression",
    "limits": "Limits and next steps",
    "map": "Index maps, base year (HIV; STIs)",
    "appendix_tables": "Appendix tables (placebo, back-test, robustness)",
}


# The Index OLS (D-50) and pooled OLS (D-54) sections are the sections whose settings are configuration (their year
# windows and models change their numbers), so their blocks enter the record, and the hash, only when they are built.
# They are off by default so that a default report, and every configuration hash cited so far, is unchanged.
INDEX_OPT_IN_SECTIONS = ("pooled_ols", "index_ols")
INDEX_DEFAULT_SECTIONS = [k for k in INDEX_SECTION_LABELS if k not in INDEX_OPT_IN_SECTIONS]


def index_sections(sections) -> list[str]:
    """The sections to build, in report order (None: the default set, every section but the opt-in ones, Index OLS
    and pooled OLS). Unknown keys are ignored."""
    if sections is None:
        return list(INDEX_DEFAULT_SECTIONS)
    chosen = set(sections)
    return [k for k in INDEX_SECTION_LABELS if k in chosen]


def _fmt(v, d=2):
    return "—" if v is None or (isinstance(v, float) and not np.isfinite(v)) else f"{v:.{d}f}"


def index_report(res: dict, pc: pd.DataFrame, backtest: pd.DataFrame, rec: dict, author: str = "",
                 appendix: bool = True, capture: dict | None = None, sections: list[str] | None = None,
                 ols_res: dict | None = None, pooled_res: dict | None = None) -> bytes:
    """The full workup for one state, mirroring Paper STI Index (STI_Index_v2.qmd) section by section.

    `sections` builds only the chosen sections (a la carte, D-46; keys of INDEX_SECTION_LABELS, None = all): a
    section left out is neither computed nor drawn. The configuration summary, the configuration record and (unless
    `appendix` is False) the mathematical appendix are always included."""
    from . import sti_forecast as sf
    from . import sti_index as si
    sections = index_sections(sections)
    cfg = res["cfg"]
    sname = STATE_NAMES.get(cfg.state, cfg.state)
    b = Builder()
    b.title_block(f"{sname} STI and HIV Indexes by Region", [f"Analysis summary, {datetime.now():%B %-d, %Y}"],
                  author)
    _record_section(b, rec, full=False)

    facts = si.summary_facts(res)
    ri, ci = res["region_index"], res["county_index"]
    regions = cfg.regions
    n_regions = len(regions)
    mm = res["results"][res["results"]["sample"] == res["main_sample"]]
    nbound = int(ci["is_bound"].sum())
    sfi = res.get("sti_forecast") or {}

    # ---- Summary ------------------------------------------------------------------------------------------------
    if "summary" in sections:
        b.h1("Summary")
        lead = (f"Across {sname} counties in the same year, this report asks whether counties with higher STI indexes "
                f"have higher HIV indexes. The state's counties were split by hand into {n_regions} regions "
                f"({', '.join(cfg.region_label(r) + f' ({len(v)})' for r, v in regions.items())}); each measure was "
                f"indexed to its region's {cfg.base_year} "
                f"{'population-weighted' if cfg.weighted else 'unweighted county'} mean, and "
                f"{facts['n_designs']} regressions of an HIV index on an STI index were run with year fixed effects and "
                f"county-clustered inference ({res['method']}).")
        b.p(lead)
        bl = [f"**Direction:** {facts['n_positive']} of {facts['n_designs']} slopes are positive.",
              f"**Strength:** the 95% interval excludes zero in {facts['n_sig']} of {facts['n_designs']}: "
              f"{facts['n_sig_hiv_diagnoses']} of {facts['n_hiv_diagnoses']} for HIV diagnoses and "
              f"{facts['n_sig_hiv_prevalence']} of {facts['n_hiv_prevalence']} for HIV prevalence."]
        for sti, d in facts["by_sti"].items():
            dx, pv = d["hiv_diagnoses"], d["hiv_prevalence"]
            bl.append(f"**{LABEL[sti]}:** excludes zero for diagnoses in "
                      f"{', '.join(dx) if dx else 'no region'} and for prevalence in {', '.join(pv) if pv else 'no region'}.")
        for hiv in ("hiv_diagnoses", "hiv_prevalence"):
            lo, hi = facts[f"r2_range_{hiv}"]
            if np.isfinite(lo):
                bl.append(f"**Explanatory power ({LABEL[hiv]}):** partial R² ranges from {lo:.2f} to {hi:.2f} across "
                          "regions and STIs.")
        if facts.get("fe_n"):
            bl.append(f"**County fixed effects:** with county fixed effects in place of year fixed effects "
                      f"the slope shrinks in {facts['fe_n_shrink']} of {facts['fe_n']} regressions (median ratio "
                      f"{facts['fe_median_ratio']:.2f}) and {facts['fe_n_negative']} turn negative. That is consistent "
                      "with differences between counties; it does not establish that there is no association within "
                      "counties (compare the two-way intervals below).")
        ff = si.twfe_facts(res)
        if ff:
            bl.append(f"**Two-way fixed effects (county and year):** the 95% interval excludes zero in {ff['n_sig']} of "
                      f"{ff['n']} regressions ({ff['n_sig_year']} with year effects only); {ff['same_sign']} keep their "
                      f"sign; the median slope ratio is {ff['median_ratio']:.2f}.")
        if facts.get("influential"):
            top = ", ".join(f"{k} ({v})" for k, v in facts["influential"].items() if k)
            bl.append(f"**Influential counties:** the county whose removal moves a slope most is, most often, {top}.")
        mi = res.get("mi") or {}
        if mi.get("M"):
            bl.append(f"**Inference:** CR2 with Satterthwaite degrees of freedom on each of {mi['M']} imputed panels, "
                      "pooled by Rubin's rules (Barnard-Rubin degrees of freedom). The wild bootstrap and the placebo test "
                      "have no standard pooling rule for multiple imputation; they are used in exclude mode.")
        else:
          bl.append(f"**Inference:** {res['method']}" + (
            f" was chosen by the placebo test (false-positive rate closer to 5%: WCB {100 * res['choice']['rej_wcb_mean']:.1f}%, "
            f"CR2 {100 * res['choice']['rej_cr2_mean']:.1f}% on average)." if res.get("choice") else
            " was selected in the configuration (the placebo test was not run for this report)."))
        if sfi.get("method") == "ml":
            ch = sfi["winners"]["model"].value_counts()
            bl.append("**2024 STI values:** forecast region by region before the index was computed; the chosen "
                      "models: " + ", ".join(f"{m} in {n}" for m, n in ch.items()) + f" of {int(ch.sum())} "
                      "region-STI designs (models by region in the forecast section).")
        if "slope_change_2024_median" in facts:
            bl.append(f"**2024:** with forecast 2024 STI values included the median slope moves by "
                      f"{facts['slope_change_2024_median']:.3f} (largest change {facts['slope_change_2024_max']:.3f}).")
        if pc is not None and len(pc):
            sk = pc.groupby("weighting")["skill"].median()
            better = (pc.pivot_table(index=["hiv", "sti", "region"], columns="weighting", values="skill")
                      .dropna())
            nb = int((better.get("population-weighted", 0) > better.get("unweighted", 0)).sum()) if len(better) else 0
            bl.append(f"**Index performance:** over {cfg.eval_years[0]}-{cfg.eval_years[1]} the lagged STI index changes "
                      f"one-year-ahead county HIV error relative to persistence by a median skill of "
                      f"{sk.get('unweighted', np.nan):+.3f} unweighted and {sk.get('population-weighted', np.nan):+.3f} "
                      f"population-weighted; weighting improves skill in {nb} of {len(better)} designs.")
        if mi.get("M"):
            nimp = int(mi["diagnostics"]["n_suppressed"].sum())
            lam = mm.dropna(subset=["mi_lambda"])
            worst = lam.loc[lam["mi_lambda"].idxmax()] if len(lam) else None
            bl.append(f"**Suppression:** multiply imputed. The {nimp} suppressed HIV county-years (each known to hold 1-4 "
                      f"cases) were drawn {mi['M']} times from a negative binomial with county, year and STI terms; every "
                      "estimate was computed on each completed panel and pooled."
                      + (f" The imputation accounts for at most {worst.mi_lambda:.0%} of a slope's variance "
                         f"({worst.region}, {LABEL[worst.hiv]} on {LABEL[worst.sti]})." if worst is not None else "")
                      + "".join(f" **Warning:** {w}" for w in si.mi_warnings(res))
                      + (" Model adjustments (D-82): " + " ".join(si.mi_adjustments(res)) if si.mi_adjustments(res)
                         else ""))
        else:
          bl.append(f"**Suppression:** {SUPPRESSION_MODES[cfg.mode].lower()}"
                  + (f"; {nbound} suppressed HIV county-years enter at the bound." if cfg.mode != "exclude" else
                     "; suppressed rates are left out of every mean and regression, not treated as zero."))
        b.bullets(bl)
        b.p("None of this is causal: these are descriptive associations between county STI and HIV indexes.")

    # ---- Data and definitions --------------------------------------------------------------------------------------
    if "definitions" in sections:
        b.h1("Data and index definitions")
        b.p(f"Rates come from the CDC AtlasPlus county panel for {sname}. \"Syphilis\" throughout means primary and "
            "secondary syphilis. With $y_{ijt}$ as the rate per 100,000 in county *i* of region *R* for measure *j* in "
            "year *t*, and $n_{jtR}$ as the number of counties in *R* with an observed rate:")
        if cfg.weighted:
            b.equation(r"$\bar{y}_{jR,b}=\frac{\sum_{i}P_{i}\,y_{ijb}}{\sum_{i}P_{i}},\qquad w_{ijtR}=\frac{y_{ijt}}"
                       r"{\bar{y}_{jR,b}},\qquad \bar{w}_{jtR}=\frac{\sum_{i}P_{i}\,w_{ijtR}}{\sum_{i}P_{i}}$")
            b.p(f"The base and the regional means are **population-weighted**: $P_i$ is the county's population in "
                f"{cfg.pop_year_used} from {rec['weighting'].get('source_label', '')}, held fixed across years, so the "
                "base approximates the region's pooled rate and large counties count in proportion to their size. "
                + " ".join(res["weight_notes"]))
        else:
            b.equation(r"$\bar{y}_{jR,b}=\frac{1}{n_{jR,b}}\sum_{i\in R}y_{ij,b},\qquad w_{ijtR}=\frac{y_{ijt}}"
                       r"{\bar{y}_{jR,b}},\qquad \bar{w}_{jtR}=\frac{1}{n_{jtR}}\sum_{i\in R}w_{ijtR}$")
            b.p("The base is an **unweighted** county mean, so small counties count as much as large ones. Turn on "
                "population weighting in the app to weight by county population (the predictive check below compares "
                "the two).")
        b.p(f"Base year *b* = {cfg.base_year}. A statewide-base version divides by the {cfg.base_year} mean across all of "
            f"{sname}'s counties instead, which makes levels comparable across regions.")
        if res.get("zero_base_note"):
            b.p("**Undefined index.** " + res["zero_base_note"])
        b.p("**Regions.** " + "; ".join(f"{cfg.region_label(r)} ({len(v)} counties)" for r, v in regions.items())
            + ". The full county lists are in the configuration record at the end. "
            + (f"{len(rec.get('excluded_counties', []))} counties are not assigned to any region and are left out."
               if rec.get("excluded_counties") else "Every county of the state is assigned."))
        single = [r for r in regions if len(regions[r]) == 1]
        if single:
            b.p(f"{', '.join(single)} has one county, so it has no between-county variation, cannot take year fixed "
                "effects and cannot be clustered; its R² is the plain R², and it should not be ranked with the others.")
        pair = [cfg.region_label(r) for r in regions if len(regions[r]) == 2]
        if pair:
            b.p(f"{', '.join(pair)} {'has' if len(pair) == 1 else 'have'} two counties. With two clusters and year "
                "effects one county's demeaned data mirror the other's, so their scores are equal, and they sum to zero, so "
                "both are zero and the cluster-robust variance is exactly zero; "
                "cluster-robust standard errors, intervals and p-values (CR2 and the wild bootstrap) need at least three "
                "counties and are left blank there. The slope and R² are reported.")
        b.figure(pf.region_map(cfg.state, dict(cfg.assignment), cfg.names, f"{sname}: regional assignment"),
                 "Regional assignment used in this report.", width=3.9 * inch)
        t1 = si.table1_num(res)
        b.table(t1.display(), f"{cfg.base_year} base rates per 100,000 "
                f"({'population-weighted' if cfg.weighted else 'unweighted county'} mean)",
                notes=["Parentheses show the counties with a published rate where some are suppressed. Syphilis means "
                       "primary and secondary syphilis. Counts after region names are the counties assigned."]
                + (["Under multiple imputation the HIV bases include the imputed base-year values (mean over "
                    "imputations)."] if (res.get("mi") or {}).get("M") else []), num=t1)

    # ---- 2024 forecast ----------------------------------------------------------------------------------------------
    if "forecast" in sections:
        if cfg.forecast_2024 and sfi.get("method") == "ml":
            b.h1("2024 STI forecasts by region")
            b.p("No STI data exist yet for 2024. Before the index was computed, the county forecaster was run for each "
                "region and STI: Ridge, LASSO and elastic net on log(1 + rate), with the county's own rates at *t*-1 to "
                "*t*-5 and the other two STIs at *t*-1, trained on the region's counties and back-tested by rolling "
                "origin on published county-years through 2023. HIV is not a covariate, so a forecast STI value carries "
                "no HIV information into the HIV-on-STI regressions. In each region the model with the lowest back-test "
                "error (log scale; within 2% the one with fewer non-zero coefficients) gives every county's 2024 value "
                "and its 95% interval (out-of-fold residual quantiles within county-size quartiles).")
            tn = sf.table_num(res)
            if tn is not None:
                b.table(tn.display(), "2024 STI forecast models by region: back-test RMSE of each model (log scale), the "
                        "chosen model's interval coverage in the back-test, and the 2024 regional index with its band",
                        notes=["RMSE on log(1 + rate per 100,000); naive = last published value. Coverage: share of "
                               "back-test county-years inside the chosen model's 95% interval.",
                               "Band: the county 95% bounds averaged over the region with the index's own weights, so "
                               "it puts every county at its bound at once (conservative). The regressions' standard "
                               "errors do not include this forecast error."], font_size=6.0, num=tn,
                        col_widths=[x * inch for x in (0.72, 0.68, 0.62, 0.46, 0.46, 0.5, 0.46, 0.55, 0.64, 0.52,
                                                       0.89)])
            w = sfi["winners"]
            fb = w[w["fallback"].astype(bool)]
            if len(fb):
                b.p("**Fallback to the pooled OLS:** " + "; ".join(
                    f"{cfg.region_label(r)} {LABEL[j]} ({why})" for r, j, why in zip(fb["region"], fb["disease"],
                                                                                     fb["fallback"])) + ".")
            beat = w[w["model"].isin(["Ridge", "LASSO", "Elastic net"])]
            chosen_rmse = np.array([q[f"rmse {m}"] for m, (_, q) in zip(beat["model"], beat.iterrows())], float)
            nb_ = int((chosen_rmse < beat["rmse Naive (last value)"].to_numpy(float)).sum()) if len(beat) else 0
            b.p(f"The chosen model beats the naive last-value forecast in {nb_} of {len(beat)} region-STI designs. "
                "2024 STI values remain forecasts, not data: they add no independent information, and the 2024 "
                "cross-section below should be replaced when 2024 STI data are released.")
        elif cfg.forecast_2024:
            b.h1("Note: 2024 STI forecast")
            b.p("No STI data exist yet for 2024, so county values were forecast with one OLS per disease, pooled across "
                "the state's counties, of the rate on the county's prior-year rate, fitted on 2015 to 2023 and floored "
                "at zero.")
            if backtest is not None and len(backtest):
                bt = backtest.set_index("Disease")
                beats = [d for d in bt.index if bt.at[d, "Prior-year model (used)"] < bt.at[d, "County linear trend"]]
                rep = [d for d in bt.index if bt.at[d, "Prior-year model (used)"] < bt.at[d, "Repeat last year"]]
                b.p(f"Back-testing the last three STI years from earlier years only (Table A), the model beats county "
                    f"linear trends for {', '.join(beats) if beats else 'no STI'} and beats simply repeating the prior "
                    f"year for {', '.join(rep) if rep else 'no STI'}. **The forecast is therefore close to a "
                    "restatement of 2023.**")

    # ---- Trends -----------------------------------------------------------------------------------------------------
    if "trends" in sections:
        b.h1("Trends in the regional index")
        no_idx = [f"{LABEL[j]} in {', '.join(cfg.region_label(r) for r in si.no_index_regions(res['region_index'], cfg, j))}"
                  for j in ("chlamydia", "gonorrhea", "syphilis", "hiv_diagnoses", "hiv_prevalence")
                  if si.no_index_regions(res["region_index"], cfg, j)]
        b.figure(pf.trends(res), f"Regional index by year, 2008 to 2024, base {cfg.base_year}. 2024 STI values are "
                 "forecasts (dotted, hollow points, with the forecast model's 95% band); 2024 HIV values are published; solid lines join reported years "
                 "and dashed segments bridge years with no index."
                 + (f" No index at all for {'; '.join(no_idx)} (see Definitions)." if no_idx else ""))
        b.p(f"The figure shows change from each region's own {cfg.base_year} level. All lines meet at 1 in "
            f"{cfg.base_year} by construction, so the figure says nothing about which region has more disease.")
        tb = []
        last_sti = 2023
        for j in ("chlamydia", "gonorrhea", "syphilis", "hiv_diagnoses", "hiv_prevalence"):
            d = ri[(ri["disease"] == j) & (ri["year"] == (last_sti if j in STIS else 2024)) & ri["w_bar"].notna()]
            e = ri[(ri["disease"] == j) & (ri["year"] == 2008) & ri["w_bar"].notna()]
            if d.empty:
                continue
            lo, hi = d.loc[d["w_bar"].idxmin()], d.loc[d["w_bar"].idxmax()]
            txt = (f"**{LABEL[j]}:** in {int(lo.year)} the index ranged from {lo.w_bar:.2f} ({lo.region}) to "
                   f"{hi.w_bar:.2f} ({hi.region})")
            if len(e):
                e0, e1 = e.loc[e["w_bar"].idxmin()], e.loc[e["w_bar"].idxmax()]
                txt += f"; in 2008 it ranged from {e0.w_bar:.2f} ({e0.region}) to {e1.w_bar:.2f} ({e1.region})"
            nobs = ri[(ri["disease"] == j) & (ri["year"] >= 2008)]
            thin = nobs[nobs["n_obs"] < nobs["n_counties"]]
            if len(thin):
                worst = thin.loc[(thin["n_obs"] / thin["n_counties"]).idxmin()]
                txt += (f". Coverage is thinnest in {worst.region}, where only {int(worst.n_obs)} of "
                        f"{int(worst.n_counties)} counties are observed in {int(worst.year)}")
            tb.append(txt + ".")
        b.bullets(tb)
        ehe = data.ehe_counties()
        ehe = ehe[(ehe["state_abbr"] == cfg.state) & (ehe["ehe"] == 1)]
        if len(ehe):
            where = {f: r for f, r in cfg.assignment}
            lst = "; ".join(f"{n} ({where.get(f, 'not assigned')})" for f, n in zip(ehe["GEOID"], ehe["county_name"]))
            b.p(f"{sname} has {len(ehe)} county EHE jurisdiction{'s' if len(ehe) > 1 else ''} (Phase 1): {lst}. "
                "Regions holding EHE counties carry a large share of the state's HIV burden, so they can dominate a "
                "population-weighted regional index while counting as one county each in the unweighted index.")
        cbo = data.ehe_cbos()
        cbo = cbo[cbo["state_abbr"] == cfg.state]
        if len(cbo):
            where = {f: r for f, r in cfg.assignment}
            b.p(f"PS21-2102 funded {len(cbo)} community-based organization{'s' if len(cbo) > 1 else ''} in {sname}: "
                + "; ".join(f"{n} ({c}, {where.get(g, 'not assigned')})" for n, c, g in
                            zip(cbo["cbo_name"], cbo["county"], cbo["GEOID"])) + ".")

    # ---- Regressions ------------------------------------------------------------------------------------------------
    if "regressions" in sections:
        b.h1("Regressions")
        b.h2("Specification")
        b.p("Each regression is OLS of a county's HIV index on its STI index, with year fixed effects and standard "
            "errors clustered by county within the region" + (" (weighted least squares with the population weights)"
                                                            if cfg.weighted else "") + ":")
        b.equation(r"$w^{HIV}_{itR}=\alpha_{tR}+\beta_R\,w^{STI}_{itR}+\varepsilon_{itR}$")
        b.p("Year fixed effects mean each county is compared with others in its region in the same year. A slope of 0.6 "
            "means a county one full base-year regional mean higher on the STI index has an HIV index 0.6 regional "
            "means higher. Both indexes are unit-free, so slopes compare across regions.")
        b.h2("CR2 or wild cluster bootstrap")
        if (res.get("mi") or {}).get("M"):
            b.p(f"Suppressed HIV counts are multiply imputed ({res['mi']['M']} imputations), so inference is CR2 with "
                "Satterthwaite degrees of freedom on each completed panel, pooled by Rubin's rules: the pooled slope is "
                "the mean over imputations, its variance adds the between-imputation variance to the mean CR2 variance, "
                "and the degrees of freedom fall with λ, the between-imputation share of that variance "
                "(Barnard-Rubin). A design with nothing imputed keeps its published-data interval exactly. The wild "
                "bootstrap and the placebo test have no standard pooling rule for multiple imputation and are used in "
                "exclude mode.")
        elif res.get("choice"):
            c = res["choice"]
            b.p(f"Both methods start from the same OLS slopes and R², so the choice was made on false positives. Whole "
                f"county HIV series were shuffled across counties within each region ({cfg.placebo_reps} times per "
                f"design, {cfg.placebo_draws} bootstrap draws each). **{res['method']} was closer to 5%**: WCB averaged "
                f"{100 * c['rej_wcb_mean']:.1f}% (max {100 * c['rej_wcb_max']:.1f}%), CR2 {100 * c['rej_cr2_mean']:.1f}% "
                f"(max {100 * c['rej_cr2_max']:.1f}%).")
        else:
            b.p(f"Intervals use {'the wild cluster restricted bootstrap (WCB, Webb weights, ' + format(cfg.wcb_draws, ',') + ' draws, test inversion)' if res['method'] == 'WCB' else 'CR2 with Satterthwaite degrees of freedom'}, "
                "as set in the configuration; the placebo test that chooses between the methods was not run for this "
                "report. Both methods share the OLS slopes, fitted values and R²; they differ only in standard errors, "
                "intervals and p-values.")
        both = res["results_cr2"].merge(res["results_wcb"], on=["sample", "hiv", "sti", "region"], suffixes=("_c", "_w"))
        both = both[both["sample"] == res["main_sample"]]
        if len(both):
            dis = int((((both["p_c"] < 0.05) != (both["p_w"] < 0.05)) & both["p_c"].notna()).sum())
            b.p(f"The two methods disagree at the 5% level in {dis} of {len(both)} regressions "
                f"(WCB finds {int((both['p_w'] < 0.05).sum())} significant, CR2 {int((both['p_c'] < 0.05).sum())}).")
        b.h2("Results")
        miss_all = si.missing_note(res)
        b.figure(pf.coefficients(res), f"HIV index on STI index, by region. 95% intervals ({res['method']}); pale "
                      "band: leave-one-county-out range." + (f" Empty grey circles: no estimate. {miss_all}" if miss_all
                                                            else ""))
        t2 = si.table2_num(res)
        n_main = b.table(t2.display() if t2 is not None else None,
                         f"HIV index on STI index, by region: slope, {res['method']} "
                     "95% interval, and "
                     "partial R²", notes=[f"OLS{' (WLS)' if cfg.weighted else ''} with year fixed effects, "
                                          f"{res['main_sample']}, standard errors clustered by county. R² is partial: the "
                                          "share of within-year HIV variation explained by the STI index.",
                                          "Single-county regions get OLS without year fixed effects and no interval."]
                     + ([miss_all] if miss_all else []),
                     font_size=6.6, num=t2)
        t2df = si.table2_df_num(res)
        if t2df is not None:
            b.table(t2df.display(), "Degrees of freedom and between-imputation variance share (λ) of each interval in the table above",
                    notes=["CR2 Satterthwaite degrees of freedom; below about 4 the interval rests on little "
                           "information, often one dominant county (Methods M6).",
                           "λ = (1 + 1/M)B / T: the between-imputation share of the slope's total variance (multiple "
                           "imputation only). It is not the share of county-years imputed: many imputed county-years "
                           "give a small λ when the imputations agree on the slope."],
                    font_size=6.6, num=t2df)
        rb = []
        for hiv in ("hiv_diagnoses", "hiv_prevalence"):
            q = mm[(mm["hiv"] == hiv) & (mm["counties"] > 1) & mm["r2_partial"].notna()]
            if q.empty:
                continue
            best = q.loc[q["r2_partial"].idxmax()]
            rb.append(f"**{LABEL[hiv]}:** the highest partial R² is {best.r2_partial:.2f} ({best.region}, "
                      f"{LABEL[best.sti]}, slope {best.slope:.2f}).")
        rob = res["robustness"]
        if len(rob):
            rob = rob.assign(span=rob["loo_max"] - rob["loo_min"])
            w = rob.loc[rob["span"].idxmax()] if rob["span"].notna().any() else None
            if w is not None:
                rb.append(f"**Most fragile design:** {w.region}, {LABEL[w.hiv]} on {LABEL[w.sti]}: dropping one county "
                          f"moves the slope between {w.loo_min:.2f} and {w.loo_max:.2f}; the most influential county is "
                          f"{w.loo_county}.")
        b.bullets(rb)
        # D-60: the two-way model, a default output of every run
        fe = res.get("results_twfe")
        if fe is not None:
            fe_method = fe["method"].iat[0] if len(fe) else res["method"]
            b.h2("Two-way fixed effects: county and year")
            b.p("The same regressions with a fixed effect for every county added to the year effects. Each slope then "
                "uses only how a county's two indexes move together over time, relative to the county's own average "
                "and to its region's year: differences between counties that persist across years no longer count. "
                + ("Weighted least squares with the same population weights. " if cfg.weighted else "")
                + f"Standard errors are clustered by county; inference {fe_method}"
                + (" pooled by Rubin's rules" if (res.get("mi") or {}).get("M") else "") + ".")
            b.equation(r"$w^{HIV}_{itR}=\gamma_{iR}+\alpha_{tR}+\beta^{FE}_R\,w^{STI}_{itR}+\varepsilon_{itR}$")
            t2fe = si.table2_num(res, "results_twfe")
            b.table(t2fe.display() if t2fe is not None else None,
                    f"HIV index on STI index with county and year fixed effects, by region: slope, {fe_method} 95% "
                    "interval, and within R²",
                    notes=[f"OLS{' (WLS)' if cfg.weighted else ''} with county and year fixed effects, "
                           f"{res['main_sample']}, standard errors clustered by county. R² is the share of the HIV "
                           "variation left after both sets of fixed effects that the STI index explains.",
                           "Single-county regions get OLS without fixed effects and no interval. A design with no "
                           "county-year left over after the county and year effects, or whose STI index does not vary "
                           "within counties, has no two-way estimate."],
                    font_size=6.6, num=t2fe)
            ff = si.twfe_facts(res)
            if ff:
                b.p(f"Against the year-effects model" + (f" (Table {n_main})" if n_main else "") + f": "
                    f"{ff['same_sign']} of {ff['n']} slopes keep their "
                    f"sign, the median ratio of the two-way slope to the year-effects slope is "
                    f"{ff['median_ratio']:.2f}, and the 95% interval excludes zero in {ff['n_sig']} of {ff['n']} "
                    f"regressions ({ff['n_sig_year']} with year effects only).")

    # ---- County scatter ----------------------------------------------------------------------------------------
    if "scatter" in sections:
        for hiv, cap in (("hiv_prevalence", "County-years behind each slope, HIV prevalence. Both axes are differences "
                                            "from the region's mean in that year, so each line is the regression slope."),
                         ("hiv_diagnoses", "County-years behind each slope, HIV diagnoses.")):
            gone = [r for r in cfg.regions if r not in pf.scatter_regions(res, hiv)]
            if gone:
                cap += " " + si.unavailable_note(res, hiv, gone) + " Those columns are left out."
            if cfg.forecast_2024:
                cap += (" Open circles are 2024 county-years, whose STI index uses the forecast 2024 STI value; "
                        "2024 HIV values are published.")
            if (res.get("mi") or {}).get("M"):
                cap += (" Dark-ringed points are suppressed county-years at their mean imputed value; the line is the "
                        "pooled slope.")
            b.figure(pf.scatter(res, hiv), cap)

    # ---- Pooled OLS by region (D-53, D-54) --------------------------------------------------------------------------
    if "pooled_ols" in sections and pooled_res is not None:
        pooled_ols_section(b, pooled_res)

    # ---- Index OLS (D-50) ------------------------------------------------------------------------------------------
    if "index_ols" in sections and ols_res is not None:
        index_ols_section(b, ols_res)

    # ---- Levels ----------------------------------------------------------------------------------------------------
    if "levels" in sections:
        b.h1("Levels: statewide-base index")
        b.p(f"The statewide-base index puts every region on one base: the {cfg.base_year} mean across all of "
            f"{sname}'s counties.")
        lv = []
        for hiv in ("hiv_prevalence", "hiv_diagnoses"):
            q = ri[(ri["disease"] == hiv) & (ri["year"] == cfg.base_year) & ri["w_state_bar"].notna()]
            if len(q):
                top = q.loc[q["w_state_bar"].idxmax()]
                low = q.loc[q["w_state_bar"].idxmin()]
                lv.append(f"**{LABEL[hiv]}, {cfg.base_year}:** highest in {top.region} ({top.w_state_bar:.2f} times the "
                          f"average county), lowest in {low.region} ({low.w_state_bar:.2f}).")
        b.bullets(lv)
        t3n = si.table3_num(res)
        b.table(t3n.display(), f"Statewide-base index by region ({cfg.base_year} mean across the state's counties = 1)",
                notes=["2024 STI columns are forecasts; HIV columns are published."], font_size=6.8, num=t3n)

    # ---- 2024 cross-section ---------------------------------------------------------------------------------------
    if "cross_section" in sections:
        xs = res["cross_section"]
        if cfg.forecast_2024 and len(xs):
            b.h1("Forecasted 2024 STIs against actual 2024 HIV")
            if "slope_change_2024_median" in facts:
                b.p(f"Including 2024 changes the pooled results little: the median slope moves by "
                    f"{facts['slope_change_2024_median']:.3f} and the largest change is "
                    f"{facts['slope_change_2024_max']:.3f}, as expected when each county's 2024 STI value is close to "
                    "its 2023 value. The single-year correlations below compare 2023 (published STIs) with 2024 "
                    "(forecast STIs); they are not independent evidence and should be replaced when 2024 STI data are "
                    "released.")
            x = xs.pivot_table(index=["hiv", "sti"], columns=["region", "year"], values="r")
            rows = []
            for (hiv, sti), r in x.iterrows():
                row = {"HIV": LABEL[hiv].replace("HIV ", "").capitalize(), "STI": LABEL[sti]}
                for reg in regions:
                    row[f"{reg} 2023"] = float(r.get((reg, 2023), np.nan))
                    row[f"{reg} 2024"] = float(r.get((reg, 2024), np.nan))
                rows.append(row)
            t4 = NumTable(pd.DataFrame(rows), [("HIV", "text", "HIV"), ("STI", "text", "STI")]
                          + [(reg, "pair", f"{reg} 2023", f"{reg} 2024", 2) for reg in regions])
            b.table(t4.display(), "Single-year county correlation of STI and HIV indexes: 2023 (published STI) / "
                    "2024 (forecast STI)", font_size=6.8, num=t4)

    # ---- Index performance ---------------------------------------------------------------------------------------
    if "performance" in sections:
        b.h1("Index performance: does the STI index improve prediction?")
        b.p(f"For each region, HIV measure and STI, each county's HIV rate in year *t* "
            f"({cfg.eval_years[0]}-{cfg.eval_years[1]}) was predicted from its HIV and STI indexes in *t*-1 with "
            "coefficients fitted on earlier years only, and compared with simple persistence (the *t*-1 index). Errors "
            "are on the rate scale, so the unweighted and population-weighted configurations can be compared directly; "
            "skill = 1 - RMSE(model) / RMSE(persistence).")
        if pc is not None and len(pc):
            b.figure(pf.predictive(pc, cfg), "Skill of the lagged STI index over persistence, by region (R1 at the top) "
                     "and design: hollow dot unweighted, filled dot population-weighted, joined by a bar in the region's "
                     "colour; an empty grey circle at 0 marks a design with no estimate.")
            t = pc.pivot_table(index=["hiv", "sti", "region"], columns="weighting",
                               values=["rmse_model", "rmse_naive", "skill"]).reset_index()
            t.columns = [" ".join(c).strip() for c in t.columns]
            order = si.performance_rows(pc, cfg)[["region", "hiv", "sti"]]          # the figure's reading order
            t = order.merge(t, on=["region", "hiv", "sti"], how="inner")
            t["hiv"] = t["hiv"].map(LABEL)
            t["sti"] = t["sti"].map(LABEL)
            keep = ["region", "hiv", "sti"] + [c for c in ("rmse_naive unweighted", "rmse_model unweighted",
                                                           "skill unweighted", "rmse_naive population-weighted",
                                                           "rmse_model population-weighted",
                                                           "skill population-weighted") if c in t.columns]
            tt = t[keep].rename(columns={"hiv": "HIV", "sti": "STI", "region": "Region"})
            if "skill unweighted" in tt and "skill population-weighted" in tt:
                tt["Δ skill (weighted - unweighted)"] = tt["skill population-weighted"] - tt["skill unweighted"]
            tt.columns = [c.replace("rmse_model ", "RMSE model, ").replace("rmse_naive ", "RMSE naive, ")
                          .replace("skill ", "Skill, ").replace("population-weighted", "weighted") for c in tt.columns]
            b.table(tt, "Predictive check by design (RMSE per 100,000; skill vs persistence)", font_size=6.4)
            sk = pc.groupby("weighting")["skill"].median()
            b.p(f"Median skill: {sk.get('unweighted', np.nan):+.3f} unweighted, "
                f"{sk.get('population-weighted', np.nan):+.3f} population-weighted. "
                + ("Population weighting improves the index's predictive performance on balance."
                   if sk.get("population-weighted", -9) > sk.get("unweighted", -9) else
                   "Population weighting does not improve the index's predictive performance on balance."))

    # ---- Suppression -------------------------------------------------------------------------------------------------
    if "suppression" in sections:
        b.h1("Observation status and suppression")
        st = ci.assign(status=ci["obs_status"].astype(str))
        tab = st[st["disease"].isin(["hiv_diagnoses", "hiv_prevalence"])].groupby(["region", "disease"])["status"] \
            .value_counts().unstack(fill_value=0).reset_index()
        tab["disease"] = tab["disease"].map(LABEL)
        b.p("Suppression is recorded as a unit-level status for every county-year (positive, zero, suppressed, not "
            "available). The table counts HIV county-years by status and region, 2008-2024.")
        b.table(tab.rename(columns={"region": "Region", "disease": "Measure"}), "HIV county-years by observation status",
                font_size=6.8)
        if (res.get("mi") or {}).get("M"):
            mt = si.mi_table_num(res)
            b.p(f"Mode used: **{SUPPRESSION_MODES[cfg.mode]}**. A suppressed HIV count is interval-censored: AtlasPlus "
                "publishes HIV counts only as 0 or at least 5, so a suppressed county-year holds 1-4 cases. Excluding it "
                "drops exactly the county-years with a few cases while keeping the zeros, so small counties enter only "
                "in their zero years. Here each suppressed count is drawn from a negative binomial fitted to the region's "
                "county-years (county effects, year effects and the three STI indexes, so the imputation model holds "
                "every variable of the regressions), truncated to 1-4, and every estimate is pooled over the "
                f"{res['mi']['M']} completed panels (Methods M2). The imputation matters most in small counties; in "
                "large counties counts are rarely suppressed.")
            if mt is not None:
                b.table(mt.display(), "Imputation model by region and HIV measure",
                        notes=["Imputed: suppressed county-years drawn; mean count: mean imputed count (1-4); dispersion: "
                               "negative binomial alpha (0 = Poisson); g: change in log HIV rate per index unit of each "
                               "STI, within county and year (median and 95% of draws); max lambda: the largest share of a "
                               "slope's variance due to the imputation over the three STIs (main sample); unconverged: "
                               "final model fits (of one per iteration) that did not converge, after the Newton fallback; zeros left "
                               "out: published zeros that only a rate of zero fits (separation), left out of the fit "
                               "(D-81, D-82)."]
                        + [f"Adjusted: {a}" for a in si.mi_adjustments(res)]
                        + [f"Warning: {w}" for w in si.mi_warnings(res)],
                        font_size=6.4, num=mt,                     # widths so no header breaks mid-word (6.5 in)
                        col_widths=[w * inch for w in (0.55, 0.58, 0.6, 0.42, 0.7, 1.09, 1.09, 1.09, 0.36)])
        else:
          b.p(f"Mode used: **{SUPPRESSION_MODES[cfg.mode]}**." + (
            " Suppressed rates are excluded, not treated as zero, so estimates lean on counties with enough cases to "
            "report." if cfg.mode == "exclude" else
            f" {nbound} suppressed HIV county-years enter at the bound; rerun with the other bounds for the "
            "other scenarios (the true counts lie between 1 and 4). They bracket a rate or a mean of rates, not a "
            "slope or an index (audit A03)."))

    # ---- Limits ---------------------------------------------------------------------------------------------------
    if "limits" in sections:
        b.h1("Limits and next steps")
        sizes = [len(v) for v in regions.values()]
        b.bullets([
            f"**Few clusters.** Regions have {min(sizes)} to {max(sizes)} counties; intervals are imprecise and sensitive "
            "to single counties (see the leave-one-out bands).",
            "**Weighting.** " + ("The base and means are population-weighted with fixed base-period weights."
                                 if cfg.weighted else "The base is unweighted: small counties count as much as large ones."),
            "**Suppression.** HIV diagnoses are missing for many small counties; " + (
                "they are multiply imputed within 1-4 cases; the imputation model assumes a level for each county fixed over "
                "time, common year effects and a common STI association within the region." if cfg.mode == "impute" else
                "they are excluded, not treated as zero." if cfg.mode == "exclude" else
                "they enter at an imputed bound in this report."),
            "**Small counts.** A few cases can produce large index values in small counties.",
            ("**2024 is estimated** for the STIs (" + ("by region with the chosen Ridge, LASSO or elastic-net model; "
                                                        "its 95% bands are in the trends figure and the forecast "
                                                        "section" if sfi.get("method") == "ml" else
                                                        "pooled OLS on the prior year")
             + "); standard errors do not account for forecast error.") if cfg.forecast_2024
            else "**2024 STI forecasts were not used** in this report.",
            "**Association only.** No controls for population, testing or other county differences.",
        ])

    # ---- Map --------------------------------------------------------------------------------------------------------
    # D-57: both maps show the base year, HIV in one figure and the three STIs in the next. The base year is within
    # 2008-2023 (the tab's input), so every panel is reported data, never a 2024 forecast.
    if "map" in sections:
        by = cfg.base_year
        rule = "Static map using the dashboard's colour rule (region hue; shade within the region's range)."
        b.figure(pf.index_map(res, [(j, by, f"{LABEL[j]}, {by} (base year)")
                                    for j in ("hiv_prevalence", "hiv_diagnoses")]),
                 f"HIV index by county in the base year ({by}): prevalence and diagnoses. {rule}")
        b.figure(pf.index_map(res, [(j, by, f"{LABEL[j]}, {by} (base year)")
                                    for j in ("gonorrhea", "chlamydia", "syphilis")]),
                 f"STI index by county in the base year ({by}): gonorrhea, chlamydia and P&S syphilis. {rule}")

    # ---- Appendix ---------------------------------------------------------------------------------------------------
    if "appendix_tables" in sections:
        b.page_break()
        b.h1("Appendix: supporting tables")
        if res.get("placebo") is not None and len(res["placebo"]):
            pl = res["placebo"].groupby("region")[["rej_cr2", "rej_wcb"]].agg(["mean", "min", "max"]) * 100
            pl.columns = [f"{'CR2' if a == 'rej_cr2' else 'WCB'} {b_}" for a, b_ in pl.columns]
            b.table(pl.reset_index().rename(columns={"region": "Region"}), "Placebo test: share of shuffled datasets "
                    "rejected at the 5% level (percent)", notes=["The target is 5.0."])
        if backtest is not None and len(backtest) and sfi.get("method") != "ml":     # ML: the forecast section's table
            b.table(backtest, "Forecast back-test (Table A): mean absolute error per 100,000, predicting the last three STI "
                    "years from earlier years", notes=["Bias is the mean of predicted minus actual for the prior-year "
                                                       "model."])
        rr = res["robustness"].copy()
        if len(rr):
            rr["hiv"], rr["sti"] = rr["hiv"].map(LABEL), rr["sti"].map(LABEL)
            b.table(rr.rename(columns={"hiv": "HIV", "sti": "STI", "region": "Region", "slope": "Slope (year FE)",
                                       "slope_no_fe": "No FE", "slope_county_fe": "County FE", "loo_min": "LOO min",
                                       "loo_max": "LOO max", "loo_county": "Most influential"}),
                    "Robustness: slope under other specifications and leave-one-county-out range", font_size=6.2)

    _record_section(b, rec, full=True)
    if appendix:
        keys = methods.INDEX_SECTIONS
        if "index_ols" in sections and ols_res is not None:
            keys = (*keys[:-1], "index_ols", keys[-1])
        _methods_appendix(b, keys, rec)
    return _finish(b, f"{sname} STI and HIV Indexes by Region", author, rec, capture)


# =====================================================================================================================
# Index OLS (D-50): a section of the STI Index report, and a report of its own
# =====================================================================================================================
def index_ols_section(b: Builder, ols_res: dict):
    """The Index OLS results: primary (own-index) models, the ad hoc cross-region tests and the supplemental dynamic
    models that were chosen, each as stacked region figures (primary and ad hoc) and a table per HIV measure."""
    from . import index_ols as io
    from .config import HIV_MEASURES, POP_SOURCES
    o, cfg = ols_res["cfg"], ols_res["index_cfg"]
    a, z = o.years
    M = ols_res.get("imputations") or 0
    b.h1("Index OLS: regional time-series regressions")
    b.p(f"Each model below is fitted by OLS to the regional index series, one observation per year from {a} to {z}: "
        f"the region's {'population-weighted' if cfg.weighted else 'unweighted'} mean of its county indexes "
        f"(base {cfg.base_year}). The primary model regresses a region's HIV index on its own gonorrhea, chlamydia "
        "and P&S syphilis indexes, with the region's intercept (its fixed effect; each region has its own "
        "regression). These are associations over a handful of years: serial correlation is likely (Durbin-Watson "
        "in the tables) and the three STI indexes trend together (largest VIF). "
        + (f"Suppressed HIV counts are multiply imputed: every model is fitted on each of the {M} completed panels "
           "and pooled by Rubin's rules, the F-test by the D1 statistic (Methods M9)." if M else
           "Inference is classical OLS (Methods M9)."))
    b.equation(r"$\bar{w}^{HIV}_{R,t}=\beta_{0,R}+\beta_{G}\,\bar{w}^{G}_{R,t}+\beta_{C}\,\bar{w}^{C}_{R,t}+"
               r"\beta_{S}\,\bar{w}^{S}_{R,t}+\varepsilon_{R,t}$")
    cap = ("Observed index against the fitted X′β̂, one panel per region. Grey line: y = x (a point's vertical "
           "distance from it is that year's residual). Point diameter ∝ the region's population that year "
           f"({POP_SOURCES.get(cfg.pop_source, cfg.pop_source).split(' (')[0]}; one scale); labels are years.")

    def block(family, hiv, option="", figure=True):
        nt = io.table_num(ols_res, family, hiv, option)
        title = io.table_title(ols_res, family, hiv, option)
        if nt is None:
            b.p(f"*{title}: no region has enough years for this model.*", "note")
            return
        if figure:
            b.figure(pf.index_ols(ols_res, family, hiv, option), f"{title}. {cap}", width=4.4 * inch)
        b.table(nt.display(), title, notes=io.table_notes(ols_res, family, hiv, option), num=nt, font_size=6.2,
                col_widths=[w * inch for w in io.pdf_col_widths(nt)])

    b.h2("Primary: each region's HIV index on its own STI indexes")
    if o.diag_prev_lag:
        b.p("The HIV diagnoses model also takes the region's HIV prevalence index a year earlier (δ), read from the "
            "full series, so a window starting in 2008 loses its first year. Prevalence in t is not put on diagnoses "
            "in t−1: prevalence is a stock that holds every diagnosis through its year, so that association is "
            "mechanical, while prevalence in t−1 holds none of year t's diagnoses (Methods M9). The prevalence model "
            "is unchanged.")
        b.equation(r"$\bar{w}^{D}_{R,t}=\beta_{0,R}+\beta_{G}\,\bar{w}^{G}_{R,t}+\beta_{C}\,\bar{w}^{C}_{R,t}+"
                   r"\beta_{S}\,\bar{w}^{S}_{R,t}+\delta\,\bar{w}^{P}_{R,t-1}+\varepsilon_{R,t}$")
    for hiv in HIV_MEASURES:
        block("own", hiv)
    if o.cross:
        b.h2("Ad hoc: each region's HIV index on every region's index of one STI")
        b.p("Does a region's HIV index move with the other regions' STI indexes, holding its own fixed? One STI at a "
            "time, every assigned region's index of it on the right-hand side, one regression per dependent region"
            + ("." if o.cross_intercept else "; fitted without an intercept, as asked, so R² is uncentred and F "
               "tests that every coefficient is 0."))
        b.equation(r"$\bar{w}^{HIV}_{k,t}=" + (r"\beta_{0}+" if o.cross_intercept else "")
                   + r"\sum_{R}\beta_{R}\,\bar{w}^{j}_{R,t}+\varepsilon_{k,t},\quad j\in\{G,C,S\}$")
        for sti in o.cross:
            for hiv in HIV_MEASURES:
                block("cross", hiv, sti)
    if o.dynamic:
        b.h2("Supplemental equations: AR(1) behaviour of the HIV index and interactions")
        b.p("The primary model plus the region's HIV index a year earlier (ρ, its AR(1) coefficient), alone or with "
            "one cross interaction: the lagged HIV index times one STI index. Both factors of the interaction are "
            "centred at the sample means, so ρ is the persistence at the mean STI index and each STI coefficient the "
            "effect at the mean lagged HIV index. The lag is read from the full series; HIV data begin in 2008, so a "
            "window starting in 2008 loses its first year.")
        b.equation(r"$\bar{w}^{HIV}_{R,t}=\beta_{0,R}+\sum_{j}\beta_{j}\,\bar{w}^{j}_{R,t}+\rho\,"
                   r"\bar{w}^{HIV}_{R,t-1}+\gamma\,(\bar{w}^{HIV}_{R,t-1}-\bar{h})(\bar{w}^{j}_{R,t}-\bar{z}_{j})+"
                   r"\varepsilon_{R,t}$")
        for opt in o.dynamic:
            for hiv in HIV_MEASURES:
                block("dynamic", hiv, opt, figure=False)


def pooled_ols_section(b: Builder, pres: dict):
    """Pooled OLS by region (D-53, D-54): per HIV measure, the scatter with each pooled fit, the slopes summary in the
    Index OLS column order, then one full table per STI (intercept, slope, df, N, counties, R²)."""
    from . import pooled_ols as po
    from .config import HIV_MEASURES
    cfg = pres["index_cfg"]
    a, z = pres["cfg"].years
    M = pres.get("imputations") or 0
    b.h1("Pooled OLS by region: county-years, one STI index at a time")
    b.p(f"Each region's county HIV index is regressed on one STI index at a time, with the region's county-years "
        f"{a}-{z} pooled: the county-years of the main regression in that window, "
        + ("WLS with the fixed base-year population weights" if cfg.weighted else "OLS with counties unweighted")
        + ", the region's intercept α (its fixed effect) and no year effects. The year effects of the main regression "
        "compare counties within a year; without them the slope also follows the regional means over time, so the "
        "pooled slope is a weighted mix of the two (Methods M10) and differs from the county scatter's line. Standard "
        "errors are CR2, clustered by county, with Satterthwaite df"
        + (f"; coefficients are pooled over the {M} imputations by Rubin's rules." if M else ".")
        + " The slopes summary puts the three single-STI slopes in the Index OLS column order for comparison; they are "
        "not held at the other STI indexes, as the Index OLS coefficients are.")
    b.equation(r"$w^{HIV}_{i,t}=\alpha_{R}+\beta_{R,j}\,w^{j}_{i,t}+\varepsilon_{i,t},\qquad i\in R,\ "
               rf"t\in[{a},{z}],\ j\in\{{G,C,S\}}$")
    for hiv in HIV_MEASURES:
        b.h2(f"{LABEL[hiv]}")
        if po.figure_regions(pres, hiv):
            b.figure(pf.pooled_scatter(pres, hiv), po.figure_caption(pres, hiv))
        for kind, h, sti in po.tables_in(pres):
            if h != hiv:
                continue
            nt = po.table_num(pres, kind, h, sti)
            title = po.table_title(pres, kind, h, sti)
            if nt is None:
                b.p(f"*{title}: no region has enough county-years.*", "note")
                continue
            b.table(nt.display(), title, notes=po.table_notes(pres, kind, h, sti), num=nt, font_size=6.6)


def index_ols_report(res: dict, ols_res: dict, rec: dict, author: str = "", appendix: bool = True,
                     capture: dict | None = None) -> bytes:
    """The Index OLS tab's own report: configuration summary, region map, the Index OLS section, the configuration
    record and (optionally) the mathematical appendix."""
    cfg = res["cfg"]
    sname = STATE_NAMES.get(cfg.state, cfg.state)
    o = ols_res["cfg"]
    b = Builder()
    b.title_block(f"{sname} Index OLS by Region",
                  [f"Regional time-series regressions, {o.years[0]}-{o.years[1]} · {datetime.now():%B %-d, %Y}"],
                  author)
    _record_section(b, rec, full=False)
    b.figure(pf.region_map(cfg.state, dict(cfg.assignment), cfg.names, f"{sname}: regional assignment"),
             "Regions R1-R4 as assigned for this run; every model below uses the regional index series.")
    index_ols_section(b, ols_res)
    _record_section(b, rec, full=True)
    if appendix:
        _methods_appendix(b, methods.INDEX_OLS_SECTIONS, rec)
    return _finish(b, f"{sname} Index OLS by Region", author, rec, capture)


# =====================================================================================================================
# Forecasting (ML) report
# =====================================================================================================================
ML_SECTION_LABELS = {
    "summary": "Summary of the run",
    "charts": "Forecast charts for the selected counties",
    "basket": "Basket total (population-weighted)",
    "comparison": "Model comparison table (selected county)",
    "fits": "Fit statistics by model",
    "coefficients": "Coefficients (standardized), including interactions and neighbour lags",
    "ablation": "Specification comparison (own lags → + STIs → + interactions → + neighbours)",
    "spatial": "Spatial diagnostics (Moran's I by year, residual Moran's I, LISA map)",
    "status": "Observation status (suppression) of the target",
    "county_errors": "Back-test errors by county",
}
ML_REQUIRED = ("record",)                 # the mathematical appendix is optional (appendix=False)


def _ml_subtitle(spec) -> str:
    """Subtitle that says what the model actually used (not a fixed blurb)."""
    covs = [c for c in spec.covariates]
    parts = []
    if covs:
        parts.append("infection covariates (" + ", ".join(SHORT[c] for c in covs) + ")")
    if spec.interactions:
        parts.append("interactions")
    if spec.spatial:
        parts.append("neighbouring-county lags")
    tail = (" with " + ", ".join(parts[:-1]) + (" and " if len(parts) > 1 else "") + parts[-1]) if parts else \
        " on own lags only"
    return "Penalized-regression forecasts" + tail


def ml_report(ctx: dict, rec: dict, sections: list[str], author: str = "", appendix: bool = True,
              capture: dict | None = None) -> bytes:
    """ctx holds the finished run: state, spec, models, pool, basket, names, year_t, bt, actual, table, pick,
    reason, ablation (DataFrame or None), moran (rates, residuals), lisa (DataFrame), county (selected fips)."""
    from . import forecast as fc
    sname = STATE_NAMES.get(ctx["state"], ctx["state"])
    spec = ctx["spec"]
    b = Builder()
    tgt = LABEL[spec.target]
    b.title_block(f"{sname}: {tgt} forecasts", [_ml_subtitle(spec), f"{datetime.now():%B %-d, %Y}"], author)
    _record_section(b, rec, full=False)
    bt, actual, yt = ctx["bt"], ctx["actual"], ctx["year_t"]
    preds = bt["preds"]
    err = fc.backtest_errors(preds[preds["year"] <= yt], actual)
    models = ctx["models"]

    if "summary" in sections:
        b.h1("Summary")
        r = fc.rmse(err)
        n_c = err["fips"].nunique()
        lines = [f"**Target:** {tgt}, one year ahead; data through {yt}, so the latest forecast is for {yt + 1}.",
                 f"**Specification:** {spec.label()}.",
                 f"**Training pool:** {ctx['pool_label']} ({len(ctx['pool'])} counties); reported for "
                 f"{len(ctx['basket'])} selected counties.",
                 f"**Back-test:** {bt['first_forecast']}-{yt}, {len(err) // max(err['model'].nunique(), 1)} "
                 f"county-years across {n_c} counties, scored on published values only."]
        for m in [*models, fc.NAIVE]:
            if m in r:
                cov = err[err["model"] == m]["covered"].mean()
                lines.append(f"**{m}:** RMSE {r[m]:.3f} (log scale), 95% coverage {cov:.0%}.")
        if ctx.get("pick"):
            lines.append(f"**Preferred model for {ctx['names'].get(ctx['county'], ctx['county'])}:** "
                         + ctx["reason"].replace("**", ""))
        b.bullets(lines)

    if "charts" in sections:
        b.h1("Forecast charts")
        show = list(ctx["basket"])[:12]
        b.figure(pf.forecast_panels(preds, actual, show, ctx["names"], [*models, fc.NAIVE], yt,
                                    f"{tgt}: rolling one-year-ahead forecasts"),
                 "Actual (grey) and rolling one-year-ahead forecasts with 95% bands; each point uses only earlier "
                 "years. Solid grey joins published years; dashed grey bridges suppressed or unpublished years; "
                 "dash-dot grey is the naive forecast. Crosses mark suppressed years entered at a bound (include "
                 "modes)."
                 + (" Showing the first 12 selected counties." if len(ctx["basket"]) > 12 else ""))

    if "basket" in sections and len(ctx["basket"]) > 1:
        b.h1("Basket total")
        tot = fc.basket_total(preds, actual, list(ctx["basket"]))
        b.figure(pf.basket_total(tot, models, yt, f"{len(ctx['basket'])} selected counties: population-weighted "
                                 "total"), "Basket forecast = population-weighted mean of the county forecasts; the "
                 "band adds the county bands with the same weights (conservative).")
        te = tot[tot["actual"].notna() & (tot["year"] <= yt)]
        if len(te):
            g = te.assign(e=np.log1p(te["pred"]) - np.log1p(te["actual"])).groupby("model")["e"]
            b.table(g.apply(lambda s: np.sqrt(np.mean(s ** 2))).rename("RMSE (log)").reset_index().rename(
                columns={"model": "Model"}), "Back-test RMSE of the basket total")

    if "comparison" in sections and ctx.get("table") is not None:
        b.h1(f"Model comparison: {ctx['names'].get(ctx['county'], ctx['county'])}")
        b.table(ctx["table"], f"Forecasts, back-test errors, fit statistics and coefficients, data through {yt}",
                font_size=6.2, num=ctx["table"].attrs.get("long"))
        if ctx.get("reason"):
            b.p("**Preferred model.** " + ctx["reason"])

    if "fits" in sections:
        b.h1("Fit statistics")
        f = bt["fits"]
        f = f[f["year"] == yt + 1] if (f["year"] == yt + 1).any() else f[f["year"] == f["year"].max()]
        b.table(f.rename(columns={"model": "Model", "year": "Forecast year", "alpha": "α", "l1_ratio": "L1 ratio",
                                  "n_train": "Training rows", "n_nonzero": "Non-zero coef.",
                                  "cv_rmse": "CV RMSE", "r2": "In-sample R²"}), "Fit of the models that make the "
                f"{yt + 1} forecast (trained through {yt})")

    if "coefficients" in sections and len(bt["coefs"]):
        b.h1("Coefficients")
        c = bt["coefs"]
        cy = yt + 1 if (c["year"] == yt + 1).any() else c["year"].max()
        for m in models:
            cm = c[(c["model"] == m) & (c["year"] == cy)]
            if len(cm):
                b.figure(pf.coef_bars(cm, f"{m}: standardized coefficients, forecast year {cy}"),
                         f"{m} coefficients on standardized regressors (the largest 18 by magnitude). Interaction "
                         "terms are products of centred log rates; W· terms are neighbour (space-time) lags.",
                         width=5.8 * inch)

    if "ablation" in sections and ctx.get("ablation") is not None and len(ctx["ablation"]):
        b.h1("Specification comparison")
        ab = ctx["ablation"]
        b.p(f"Nested specifications fitted with {ctx.get('ablation_model', models[0])} on the same pool and scored on "
            "the same county-years. Lower RMSE is better; skill is relative to the naive last-value forecast.")
        b.figure(pf.spec_bars(ab, "Back-test RMSE by specification"), "Does each added block of covariates help?",
                 width=5.8 * inch)
        b.table(ab, "Specification comparison", font_size=6.8)

    if "spatial" in sections and ctx.get("moran") is not None:
        b.h1("Spatial diagnostics")
        mr, mres = ctx["moran"]
        b.p("Global Moran's I of log rates measures how much neighbouring counties resemble each other; Moran's I of "
            "the out-of-sample forecast errors shows whether spatial structure is left in the errors (which "
            "neighbour lags are meant to absorb).")
        b.figure(pf.moran_chart(mr, mres, f"{tgt}: Moran's I by year"), "Global Moran's I with permutation tests.")
        if ctx.get("lisa") is not None and len(ctx["lisa"]):
            li = ctx["lisa"]
            b.figure(pf.lisa_map(ctx["state"], spec.target, yt, li.set_index("fips")["cluster"],
                                 f"Local Moran clusters, {tgt}, {yt}"),
                     "HH/LL: counties similar to their neighbours (hot and cold spots); HL/LH: spatial outliers; "
                     "shown where the conditional-permutation p < 0.05.", width=4.8 * inch)

    if "status" in sections:
        b.h1("Observation status")
        a = actual[actual["year"] == yt]
        b.figure(pf.status_map(ctx["state"], spec.target, yt, a.set_index("fips")["obs_status"]),
                 f"Observation status of {tgt} in {yt}.", width=4.8 * inch)
        s = actual.groupby("year")["obs_status"].value_counts().unstack(fill_value=0).reset_index()
        b.table(s.rename(columns={"year": "Year"}), "County-years by observation status", font_size=6.8)

    if "county_errors" in sections and len(err):
        b.h1("Back-test errors by county")
        e = err.groupby(["fips", "model"]).agg(rmse=("err_log", lambda s: float(np.sqrt(np.mean(s ** 2)))),
                                               years=("year", "nunique")).reset_index()
        e = e.pivot_table(index="fips", columns="model", values="rmse").reset_index()
        e.insert(1, "County", e["fips"].map(ctx["names"]))
        b.table(e.rename(columns={"fips": "FIPS"}), "Back-test RMSE (log scale) by county and model", font_size=6.2)

    _record_section(b, rec, full=True)
    if appendix:
        _methods_appendix(b, methods.ML_SECTIONS, rec)
    return _finish(b, f"{sname}: {tgt} forecasts", author, rec, capture)
