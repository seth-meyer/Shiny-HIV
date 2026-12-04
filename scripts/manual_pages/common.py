"""
scripts/manual_pages/common.py -- the notebook-building API every page of docs/USER_MANUAL.ipynb uses (D-69, D-70).

A page module (scripts/manual_pages/p_*.py) has one function, build(M, F, c), that appends cells to M (a Manual):
  M.page(n, title, intro)        a page heading, listed in the table of contents
  M.md(text) / M.code(src)       a Markdown cell / a code cell (run once at build time; its output is saved)
  M.callout(label, text)         a highlighted note, e.g. M.callout("Base year: 2010", "...")
  M.panel(...)                   one app panel in the manual's fixed layout (see Manual.panel)
  M.practice(intro, code)        a "Try it" cell: a code cell whose first lines are settings the reader edits
  M.check(items)                 "Check your understanding": questions with answers hidden behind a click
F is the dict of facts build_manual.facts() computes from the cached California runs; c is the cache itself.
Every number in prose comes from F or c, never typed in.

# R: the same pattern is an R function that appends chunks to a list and writes an .Rmd with knitr.
"""
from __future__ import annotations

import re

STATE = "CA"
K_SMALL = 5            # small-region threshold of the fragility rule (Seth, 2026-12-03; D-69)


def low(s: str) -> str:
    """A label mid-sentence: 'Gonorrhea' -> 'gonorrhea'; 'HIV diagnoses', 'P&S syphilis', 'LASSO' unchanged."""
    return s[:1].lower() + s[1:] if s[1:2].islower() else s


def and_list(items) -> str:
    """['a', 'b', 'c'] -> 'a, b and c'."""
    items = list(items)
    return items[0] if len(items) == 1 else ", ".join(items[:-1]) + " and " + items[-1] if items else ""


def pfmt(p: float) -> str:
    """A p-value after 'p ': '< 0.001' or '= 0.012'."""
    return "< 0.001" if p < 0.001 else f"= {p:.3f}"


def slug(title: str) -> str:
    """GitHub-style heading anchor (what VS Code and GitHub link to): '3. Reading an index' -> '3-reading-an-index'."""
    s = re.sub(r"[^\w\- ]", "", title.lower()).strip()
    return re.sub(r" ", "-", s)


def _c(text) -> str:
    """A Markdown table cell: pipes escaped, one line."""
    return str(text).replace("|", "\\|").replace("\n", " ").strip()


RULE_HEAD = ("| rule_id | condition (computed field or function in stif/) | sentence template | source |\n"
             "|---|---|---|---|")
QA_HEAD = ("| q_id | question, as a user would type it | answer (built only from rules and fixed text) | rule_ids used |\n"
           "|---|---|---|---|")


def rule_table(rules) -> str:
    return RULE_HEAD + "\n" + "\n".join(f"| {_c(a)} | {_c(b)} | {_c(t)} | {_c(s)} |" for a, b, t, s in rules)


def qa_table(qa) -> str:
    return QA_HEAD + "\n" + "\n".join(f"| {_c(a)} | {_c(q)} | {_c(t)} | {_c(r)} |" for a, q, t, r in qa)


def bullets(items) -> str:
    return "\n".join(f"- {x}" for x in items)


def numbered(items) -> str:
    return "\n".join(f"{i}. {x}" for i, x in enumerate(items, 1))


WRAP = 100             # characters per line of printed output (VS Code and JupyterLab do not wrap text output)


def wrap_line(line: str, width: int = WRAP) -> str:
    """One line of printed output wrapped at `width`. Continuation lines line up under the text, after a label such as
    '  reading            : ' or '[IDX-REG-01] ', or under the line's own indentation.
    # R: strwrap(line, width = width, exdent = nchar(label))"""
    import textwrap
    if len(line) <= width:
        return line
    m = re.match(r"(\s*)(\[[^\]]{1,20}\] |\S[^:]{0,24}\s: )?", line)    # a padded label ('reading    : ') or a rule id
    hang = " " * (m.end() if m.group(2) and m.end() <= 30 else len(m.group(1)))
    return textwrap.fill(line, width=width, subsequent_indent=hang, break_long_words=False,
                         break_on_hyphens=False)


def wrapped_print(*args, sep=" ", end="\n", **kw):
    """print(), with every line longer than WRAP characters wrapped (wrap_line); the notebook's setup cell makes it the
    notebook's print, so text output wraps however the cells are re-run.
    # R: cat(strwrap(paste(...), width = 100), sep = "\\n")"""
    text = sep.join(map(str, args))
    print("\n".join(wrap_line(ln) for ln in text.split("\n")), end=end, **kw)


def menu_header(fig):
    """A figure's dropdown or buttons above its title, not on top of it: the title sits just above the plot, the menu
    above the title, and the figure grows by the extra top margin so the plot keeps its size. For figures whose menu
    is at the top left (y > 1); others are returned unchanged.
    # R: plotly::layout(p, title = list(y = 1, yref = "paper", yanchor = "bottom"), updatemenus = list(list(y = ...)),
    #    margin = list(t = ...))"""
    title = fig.layout.title.text or ""
    menus = [m for m in fig.layout.updatemenus if (m.y or 0) > 1 and (m.x or 0) <= 0.05]
    if not title or not menus:
        return fig
    lines = title.count("<br>") + 1
    title_px = 22 * lines + 6                       # title lines plus the gap above the plot
    menu_px = 34                                    # one dropdown or one row of buttons
    old_t = fig.layout.margin.t if fig.layout.margin.t is not None else 80
    b = fig.layout.margin.b if fig.layout.margin.b is not None else 80
    new_t = title_px + menu_px + 14
    height = (fig.layout.height or 450) + max(0, new_t - old_t)
    plot_h = height - new_t - b
    fig.update_layout(height=height, margin=dict(t=new_t),
                      title=dict(y=1, yref="paper", yanchor="bottom", pad=dict(b=6)))
    for m in menus:
        m.update(y=1 + (title_px + 4) / plot_h, yanchor="bottom", pad=dict(t=0, b=0))
    return fig


def html_inline(s: str) -> str:
    """Bold, italics and code spans as HTML tags, for text inside an HTML tag (a <summary> line), where Jupyter and
    VS Code do not render Markdown: '**State**' -> '<b>State</b>'.
    # R: gsub("\\*\\*(.+?)\\*\\*", "<b>\\1</b>", s, perl = TRUE)"""
    s = re.sub(r"`([^`]+)`", r"<code>\1</code>", s)
    s = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", s)
    return re.sub(r"(?<![\w*])\*(?!\s)(.+?)(?<!\s)\*(?!\w)", r"<i>\1</i>", s)


def details(summary: str, body: str) -> str:
    """A block the reader opens with a click (HTML <details>; Markdown inside it needs the blank lines; the summary
    line is HTML, so its Markdown is converted).
    # R: sprintf("<details>\\n<summary>%s</summary>\\n\\n%s\\n\\n</details>", summary, body)"""
    return f"<details>\n<summary>{html_inline(summary)}</summary>\n\n{body}\n\n</details>"


class Manual:
    """Cells in reading order, the table of contents, and every interpretation rule and question-answer pair (they are
    collected again in the manual's last sections)."""

    def __init__(self):
        self.cells: list[dict] = []
        self.rules: list[tuple] = []          # (section, rule row)
        self.qa: list[tuple] = []             # (section, question row)
        self.toc: list[tuple] = []            # (level, title, anchor)
        self.section = ""                     # names the section in the collected rules and questions
        self.source = ""                      # appended to California text that names no configuration hash
        self._anchors: dict[str, int] = {}

    def anchor(self, title: str) -> str:
        """The heading's anchor, made unique as GitHub and VS Code do ('report', 'report-1', ...)."""
        a = slug(title)
        n = self._anchors.get(a, 0)
        self._anchors[a] = n + 1
        return a if n == 0 else f"{a}-{n}"

    # ---- cells -------------------------------------------------------------------------------------------------------
    def md(self, text: str):
        self.cells.append({"cell_type": "markdown", "metadata": {}, "source": text.strip("\n")})

    def code(self, src: str):
        self.cells.append({"cell_type": "code", "metadata": {}, "source": src.strip("\n"), "outputs": [],
                           "execution_count": None})

    def page(self, number, title: str, intro: str = "", section: str | None = None, source: str | None = None):
        """'## {number}. {title}', listed in the table of contents. `section` (default '{number}. {title}') groups the
        page's rules and questions; `source` is the provenance line added to its California text."""
        head = f"{number}. {title}"
        self.section = section or head
        if source is not None:
            self.source = source
        a = self.anchor(head)
        self.toc.append((2, head, a))
        self.md(f'<a id="{a}"></a>\n\n## {head}' + (f"\n\n{intro.strip()}" if intro else ""))

    def sub(self, title: str, text: str = ""):
        """'### {title}' with optional text, listed under its page in the table of contents."""
        a = self.anchor(title)
        self.toc.append((3, title, a))
        self.md(f'<a id="{a}"></a>\n\n### {title}' + (f"\n\n{text.strip()}" if text else ""))

    def callout(self, label: str, text: str):
        """A highlighted note: a quoted block that starts with a bold label."""
        body = "\n".join(f"> {line}" if line else ">" for line in text.strip().split("\n"))
        self.md(f"> **{label}.** " + body[2:])

    def practice(self, intro: str, code: str):
        """'Try it': what to change and what to look for, then a code cell whose first lines are the settings."""
        self.md(f"**Try it.** {intro.strip()}")
        self.code(code)

    def check(self, items: list[tuple[str, str]], title: str = "Check your understanding"):
        """Questions whose answers open with a click. Answers use F's numbers, never typed-in ones."""
        self.md(f"**{title}.**\n\n" + "\n\n".join(details(f"{i}. {q}", a) for i, (q, a) in enumerate(items, 1)))

    def panel(self, title: str, what: str, code: list[str] | str, read: str, means: str, controls: list[str],
              rules: list[tuple], qa: list[tuple], tech: str, *, steps: list[str] | None = None,
              can: list[str] | None = None, cannot: list[str] | None = None, report: str | None = None,
              check: list[tuple[str, str]] | None = None, after: str | None = None):
        """One app panel, always in this order:
          ### title, **What you get** (what), the panel itself (code cells: the app's own figure or table),
          **How to read it** (read), **What this means for California** (means), [after: free text],
          **What it can tell you** / **What it cannot tell you** (can, cannot),
          **Step by step in the app** (steps, numbered), **Controls that change it** (controls),
          **How to write it up** (report: a model sentence for a paper, descriptive, never causal),
          **Check your understanding** (check), and, behind a click, the interpretation rules and questions (rules, qa)
          and the technical note (tech).
        """
        a = self.anchor(title)
        self.toc.append((3, title, a))
        what = what[:1].upper() + what[1:]
        self.md(f'<a id="{a}"></a>\n\n### {title}\n\n**What you get.** {what}')
        for src in ([code] if isinstance(code, str) else code):
            self.code(src)
        if self.source and not re.search(r"\b[0-9a-f]{12}\b", means):
            means = f"{means} *({self.source})*"
        body = [f"**How to read it.** {read}", f"**What this means for California.** {means}"]
        if after:
            body.append(after.strip())
        if can:
            body.append("**What it can tell you.**\n\n" + bullets(can))
        if cannot:
            body.append("**What it cannot tell you.**\n\n" + bullets(cannot))
        if steps:
            body.append("**Step by step in the app.**\n\n" + numbered(steps))
        body.append("**Controls that change it.**\n\n" + bullets(controls) if controls else
                    "**Controls that change it.** None on this panel; it follows the run.")
        if report:
            body.append(f"**How to write it up.** {report}")
        self.md(f"<!-- panel: {title} -->\n" + "\n\n".join(body))
        if check:
            self.check(check)
        ref = [f"**Technical note.** {tech}"]
        if rules:
            ref.append("**Interpretation rules.**\n\n" + rule_table(rules))
        if qa:
            ref.append("**Questions users ask.**\n\n" + qa_table(qa))
        self.md(details("Reference: interpretation rules, common questions and the technical note", "\n\n".join(ref)))
        self.rules += [(self.section, r) for r in rules]
        self.qa += [(self.section, q) for q in qa]

    def toc_markdown(self) -> str:
        """The table of contents, built from every page() and sub() and panel() heading."""
        lines = ["## Contents", ""]
        for level, title, anchor in self.toc:
            lines.append(("" if level == 2 else "    ") + f"- [{title}](#{anchor})")
        return "\n".join(lines)
