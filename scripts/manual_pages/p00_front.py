"""
scripts/manual_pages/p00_front.py -- the manual's title page: what the manual is, who it is for, how a page is laid out,
how to work the figures, the maps and the "Try it" cells, and the settings of the worked example. The table of
contents and the setup cell are inserted automatically after this module's cells (scripts/build_manual.py).

# R: the YAML header and first chunk of an .Rmd: title, version, date, and a short "how to use this document".
"""
from __future__ import annotations

import time

from .common import details

APP_URL = "https://01a2296c-ee52-0c0f-8c15-771fedda149a.share.connect.posit.cloud/"
# Zenodo concept DOI of the software: it covers every version and resolves to the latest (each version also has its
# own DOI on the record). Also on the website project page and in the technical report.
SOFTWARE_DOI = "10.5281/zenodo.25362709"


def build(M, F, c):
    """Append the title page cells to M.
    # R: a list of text chunks appended to the document, with F's numbers filled in by glue::glue()"""
    from pathlib import Path
    root = Path(__file__).resolve().parents[2]
    version = (root / "pyproject.toml").read_text().split('version = "', 1)[1].split('"', 1)[0]
    today = time.strftime("%B %-d, %Y")

    M.md(f"""
# Shiny-HIV user manual

**Shiny-HIV {version}** · manual built {today} · California examples computed {F['built']} · data: {c['data_release']}

**Live app:** {APP_URL}

**Cite the software:** Meyer, S. (2026). *Shiny HIV* (Shiny-HIV {version}) [Software]. Zenodo. [https://doi.org/{SOFTWARE_DOI}](https://doi.org/{SOFTWARE_DOI}). The DOI covers every version and resolves to the latest; Zenodo lists each version's own DOI. Cite a run by its configuration hash (*Reports and reproducibility*).

This is an interactive guide to reading what the app shows you. It is a Jupyter notebook: the figures are live (hover
over them, click them) and some cells are yours to change and run.
""")

    M.md("""
## Who this manual is for

You are a medical or public-health researcher. You know what an HIV diagnosis, a chlamydia case or a rate per 100,000
is, and you may have read a regression table, but you do not need to be a statistician or a programmer. The manual
assumes neither. Every technical term is explained the first time it appears, and the **Glossary** near the end lists
them all.

Its main aim is **interpretation**: for every panel of the app, what you are looking at, what you may conclude from it,
what you may not, and how to write it up. Its second aim is to answer the questions users ask (they are collected in
tables at the end of each panel and again in the last pages).

The app **describes** how county HIV and STI rates are distributed and how they move together. It does not estimate
causal effects, and the manual never describes one measure as producing another.

## How to use this manual

**One example, California.** Every figure uses California (58 counties). The STI Index example is the California
preset: it has a base year, an inference method and a region assignment that differ from the app's defaults.
Page 4 shows exactly how to set that run up in the app, click by click.

**The layout of each app panel.** Each panel of the app gets one section with the same parts, always in this order:

1. **What you get**: one sentence on what the panel shows.
2. **The panel itself**: the app's own figure or table for California, drawn here by the app's own code.
3. **How to read it**: what each mark, colour, line and axis means.
4. **What this means for California**: the reading, with the numbers.
5. **What it can tell you** and **What it cannot tell you**.
6. **Step by step in the app**: the clicks that produce this panel in the live app, with the control names in bold.
7. **Controls that change it**: which settings alter the panel, and how.
8. **How to write it up**: a model sentence for a paper, filled with California's numbers, descriptive only.
9. **Check your understanding**: two to four questions; click a question to open its answer.
10. A closed block, **Reference: interpretation rules, common questions and the technical note**. Click it to open it.
    It lists the rules the manual uses to turn numbers into sentences (each with an id and the field it tests), the
    questions users ask, and the matching section of `docs/METHODS.md`. The block exists because a planned
    **What does this tell me?** button in the app will build its answers from those same rules and questions.

**Working the figures.** Every figure is interactive:

- **Hover** over a point, bar, line or county to see its values.
- **Click an entry in the legend** to hide that series; click it again to bring it back. **Double-click** an entry to
  show only that series.
- **Double-click** the plot background to reset the axes. On a chart (not a map; see below), drag a box to zoom into part of it.
- Some figures have a **dropdown**, **buttons** or a **slider** above or below them: use them to change the year, the
  measure or a setting and watch the picture change.

**The maps.** Every county map has two zoom levels only, set with the buttons above it: **Base view** (the whole state)
and **Zoom in 2×**. At 2× you drag the map to move around. The mouse wheel scrolls the page, not the map, so you will
not zoom by accident while scrolling down. Hover over a county for its values. Two known quirks: with the map selected,
the keyboard **+** and **−** keys can zoom past 2× (never below the base view); and after a drag that was released
outside the map, the *Base view* button works again once a drag ends inside the map.

**"Try it" cells.** A cell headed **Try it** is a short program whose first lines are settings in UPPER_CASE (for
example `P3_COUNTY = "Alameda County"`). Edit a setting, then run the cell with **Shift+Enter**. The output is written in
sentences that say what you are seeing for your choice. Two requirements:

- Select the project's `.venv` as the notebook's kernel (the kernel picker at the top right of the notebook in
  VS Code; the entry is named like *Python 3 (Shiny-HIV .venv)*).
- Run the **setup cell** (the first code cell, just after the table of contents) once in each session, before any other
  code cell. It loads the app's own functions and the saved California runs. If a cell says a name is not defined,
  run the setup cell again.

**Check your understanding.** The questions at the end of a panel hide their answers. Click a question to open its answer.
Try to answer in your head first.

**Navigating.** The **Contents** list below links to every page and panel: click a title to jump to it. In VS Code you
can also open the **Outline** view (the *Outline* section in the Explorer sidebar, or the Outline button in the
notebook toolbar) to see and jump between the headings. Pages are numbered; the front matter has no number.
""")

    M.callout(
        f"Base year: {F['base']}",
        f"""
The STI Index examples in this manual use the California preset, not the app's defaults. Wherever an index appears
the base year is stated.

- **Base year: {F['base']}.** An index of 1 means "equal to the region's average in {F['base']}". The app's own default
  is 2019.
- **Inference: CR2** (cluster-robust standard errors with Satterthwaite degrees of freedom), designed for the few
  counties in a region; each interval's degrees of freedom are reported, and some are below 4.
- **Suppressed HIV counts: multiple imputation** ({F['M']} imputations; {F['n_imputed']} suppressed county-years filled
  in).
- **Weighting: unweighted**: every county counts equally within its region.
- **Population source: AtlasPlus-implied population aged 13+, base year {F['base']}.** (With weighting off this only
  changes the population-weighted variant of the Index-performance check and the point sizes in the Index OLS figures.)
- **Regions:** {F['regions']}, the preset's four regions with **Mono County in R4** (the app's *Preset regions* button
  gives these regions and the base years above, D-71).
- **Configuration hashes** (12 characters; each report footer and the **Report log** show them): STI Index
  **{F['h_ix']}**, Index OLS **{F['h_ols']}**, pooled OLS **{F['h_pool']}**, forecasts **{F['h_fc']}**.
- The same settings were archived on 2026-11-25 as run **3a9da21e9bdf**. Re-running them today gives **{F['h_ix']}**,
  because the record behind the hash changed after that run: data files are now fingerprinted by content (D-59) and the
  two-way model is recorded (D-60). The settings are the same; the hash labels settings plus data plus what the record
  describes, not a result.
""")
    M.md(details("Where the numbers in this manual come from", f"""
Every number in the text is read from saved California runs (built {F['built']}, data: {c['data_release']}), never
typed in. The saved runs are in `docs/manual_cache/`; `uv run python scripts/build_manual.py --refresh` re-runs them,
and a new data release changes the numbers and the hashes together. Each page says which
configuration hash its numbers belong to, or that it shows data facts that no run produced.

Cite a run by its configuration hash. The app can restore a run's settings from its hash (**Restore a run from its
configuration hash**, bottom of the left panel, then **Fill in settings**) when the run's record is in the local
`reports/` archive of the computer running the app.
"""))
