"""Run a make_report.py command and read the figures asked for out of the report it builds (D-90).

The command is run exactly as given, so the report is the one that was approved; only `--assets` is added, which writes
the report's tables (full precision) and figures beside it. The answer is read from those files. Nothing is worked out
again here, so a number shown is a number in the PDF, with the table it comes from.

Maps of several years are saved in reports/ as one image, and their reports are not kept (D-91). They come either from one
report per year, each with that year as its base, built at the same time (asyncio); or from one report with one base year
(make_report.py --map-years).

Only this project's make_report.py is ever run, from a list of arguments and never through a shell.

# R: system2("Rscript", c("make_report.R", args)); readr::read_csv("tables/tab03-....csv")
"""
from __future__ import annotations

import asyncio
import json
import os
import re
import shlex
import subprocess
import sys
import tempfile
import textwrap
import time
import zipfile
from dataclasses import dataclass
from pathlib import Path

import pandas as pd
from matplotlib import font_manager
from PIL import Image, ImageDraw, ImageFont
from PIL.PngImagePlugin import PngInfo

from .config import APP_DIR, HIV_MEASURES, LABEL, REPORTS_DIR, STATE_NAMES, STIS

GETS = {"index": ("slope", "base_rate", "map"), "forecast": ("forecast",)}
AT_ONCE = 4                              # reports built at the same time; each takes one core and about 0.7 GB
SHADES = ("  Shade is the county's index, its rate over its region's base-year mean, within each region's own range:",
          "  compare counties of one colour, not counties of different colours. It is not the rate itself.")
WIPE = "\r" + " " * 60 + "\r"          # clears the "Building" line
FEW_DF = 4                               # below about 4 the interval rests on little information (Methods M6)


class ExtractError(RuntimeError):
    """The command is not one to run, or its report lacks what was asked. The message is shown to the user."""


@dataclass(frozen=True)
class Target:
    """What to read from a report. Empty tuples mean all of them."""
    get: str                             # slope, base_rate, map or forecast
    regions: tuple[str, ...] = ()
    hiv: tuple[str, ...] = ()
    stis: tuple[str, ...] = ()

    def flags(self) -> list[str]:
        """The same target as options of scripts/extract_report.py."""
        out = ["--get", self.get]
        for name, v in (("--region", self.regions), ("--hiv", self.hiv), ("--sti", self.stis)):
            out += [name, ",".join(v)] if v else []
        return out


@dataclass
class Report:
    """A finished report's files: `folder` holds report.qmd, tables/ and figures/."""
    kind: str
    folder: Path
    record: dict
    pdf: Path | None

    def table(self, caption: str) -> tuple[int, pd.DataFrame, pd.DataFrame] | None:
        """(number, the numbers, the table as printed) of the first table whose caption matches."""
        for number, cap, csv in self._captions(r'#\| label: tbl-(\d+)\n#\| tbl-cap: (".*")\nd <- stif_read\("([^"]+)"'):
            if re.search(caption, json.loads(cap)):
                path = self.folder / csv
                rows = [[c.strip().replace(r"\|", "|") for c in re.split(r"(?<!\\)\|", line)[1:-1]]
                        for line in path.with_suffix(".md").read_text(encoding="utf-8").splitlines()]
                return int(number), pd.read_csv(path), pd.DataFrame(rows[2:], columns=rows[0])
        return None

    def figure(self, caption: str) -> tuple[int, Path] | None:
        for cap, png, number in self._captions(r"!\[(.*)\]\((figures/[^)]+)\)\{#fig-(\d+)"):
            if re.search(caption, cap):
                return int(number), self.folder / png
        return None

    def _captions(self, pattern: str):
        return re.findall(pattern, (self.folder / "report.qmd").read_text(encoding="utf-8"))


# ---------------------------------------------------------------------------------------------------------------------
# Running
# ---------------------------------------------------------------------------------------------------------------------
def parse_command(command: list[str]) -> list[str]:
    """The arguments of make_report.py in a "To run it" command, given as one quoted string or as separate words.
    Anything else is refused."""
    words = shlex.split(command[0]) if len(command) == 1 else list(command)
    words = words[2:] if words[:2] == ["uv", "run"] else words
    words = words[1:] if words[:1] in (["python"], ["python3"]) else words
    if not words or words[0].removeprefix("./") != "scripts/make_report.py":
        raise ExtractError("Give the command printed under \"To run it\": uv run python scripts/make_report.py index ...")
    if len(words) < 2 or words[1] not in GETS:
        raise ExtractError("The command must ask for an index or a forecast report.")
    clash = [w for w in words if w.split("=")[0] in ("--assets", "--code", "--code-out", "--out")]
    if clash:
        raise ExtractError(f"Leave {clash[0]} out of the command; queryextract only reads the report.")
    return words[1:]


def parse_commands(words: list[str]) -> list[list[str]]:
    """One command, or several, each in quotes. Several are only for maps of one state that differ in their base year;
    anything else in one image would mix configurations."""
    if len(words) < 2 or not all("scripts/make_report.py" in w for w in words):
        return [parse_command(words)]
    jobs = [parse_command([w]) for w in words]
    if any(j[0] != "index" for j in jobs) or len({tuple(_without_years(j)) for j in jobs}) > 1:
        raise ExtractError("Several commands can only be index reports that are the same except for the base year.")
    if len({_base_year(j) for j in jobs}) < len(jobs):
        raise ExtractError("Two of the commands have the same base year.")
    if any("--map-years" in j for j in jobs):
        raise ExtractError("--map-years draws several years from one run; give one command.")
    return sorted(jobs, key=_base_year)


def _base_year(args: list[str]) -> str:
    return args[args.index("--base-year") + 1] if "--base-year" in args[:-1] else ""


def _without_years(args: list[str]) -> list[str]:
    drop = {i + d for i, w in enumerate(args) if w in ("--base-year", "--pop-year") for d in (0, 1)}
    return [w for i, w in enumerate(args) if i not in drop]


async def _build(args: list[str], folder: Path, keep: bool) -> Report:
    """Build one report and unpack its tables and figures into `folder`. With keep=False nothing goes to reports/."""
    began = time.time()
    folder.mkdir(parents=True, exist_ok=True)
    env = os.environ | ({} if keep else {"SHINY_HIV_REPORT_ARCHIVE": "off"})
    with tempfile.TemporaryFile("w+", encoding="utf-8") as log:
        job = await asyncio.create_subprocess_exec(
            sys.executable, str(APP_DIR / "scripts" / "make_report.py"), *args, "--assets", str(folder),
            "--assets-only-there", cwd=APP_DIR, env=env, stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT)
        try:
            code = await job.wait()
        except BaseException:                    # Ctrl-C, or another report failed: do not leave the run going
            if job.returncode is None:
                job.terminate()
                await job.wait()
            raise
        log.seek(0)
        said = log.read().strip()
    if code:
        raise ExtractError(f"The report{f' for {y}' if (y := _base_year(args)) else ''} could not be built: "
                           + (said.splitlines() or ["no message"])[-1])
    with zipfile.ZipFile(next(folder.glob("report_assets_*.zip"))) as z:
        z.extractall(folder)
    home = next(p.parent for p in folder.glob("*/record.json"))
    record = json.loads((home / "record.json").read_text(encoding="utf-8"))
    pdfs = sorted(REPORTS_DIR.glob(f"*_{record['config_hash']}.pdf"), key=lambda p: p.stat().st_mtime) if keep else []
    new = [p for p in pdfs if p.stat().st_mtime >= began - 1]
    return Report(args[0], home, record, new[-1] if new else None)


async def _build_all(jobs: list[list[str]], folder: Path, keep: bool, tick=None) -> list[Report]:
    """The reports of `jobs`, in order, up to AT_ONCE at the same time. The first failure stops the others."""
    began, done, gate = time.time(), 0, asyncio.Semaphore(AT_ONCE)

    async def one(i: int, args: list[str]) -> Report:
        nonlocal done
        async with gate:
            rep = await _build(args, folder / str(i), keep)
        done += 1
        return rep

    async def clock() -> None:
        while True:
            await asyncio.sleep(1)
            if tick:
                tick(time.time() - began, done)

    tasks, ticking = [asyncio.create_task(one(i, a)) for i, a in enumerate(jobs)], asyncio.create_task(clock())
    try:
        return await asyncio.gather(*tasks)
    finally:
        for t in (*tasks, ticking):
            t.cancel()
        await asyncio.gather(*tasks, ticking, return_exceptions=True)


def run(jobs: list[list[str]], folder: Path, keep: bool = True, tick=None) -> list[Report]:
    """Build the reports of one or more parsed commands. `tick(seconds, finished)` is called every second.
    # R: future::plan(multisession, workers = 4); future.apply::future_lapply(jobs, build_report)"""
    return asyncio.run(_build_all(jobs, folder, keep, tick))


# ---------------------------------------------------------------------------------------------------------------------
# Reading
# ---------------------------------------------------------------------------------------------------------------------
def _grid(head: list[str], rows: list[list[str]], left: int = 2) -> str:
    w = [max(len(str(r[i])) for r in [head, *rows]) for i in range(len(head))]
    return "\n".join("  " + "  ".join(str(c).ljust(w[i]) if i < left else str(c).rjust(w[i])
                                      for i, c in enumerate(r)).rstrip() for r in [head, *rows])


def _region(label: str, regions: tuple[str, ...]) -> bool:
    return not regions or any(re.match(rf"{r}\b", label) for r in regions)


def _need(found, what: str):
    if found is None:
        raise ExtractError(f"This report has no {what}.")
    return found


def _head(rep: Report) -> str:
    base = rep.record.get("index_base_year")
    return STATE_NAMES[rep.record["state"]] + (f", base year {base}" if base else "")


def _slopes(rep: Report, t: Target) -> str:
    """The main regressions (year fixed effects), with the two-way slopes beside them."""
    n1, num, shown = _need(rep.table(r"^HIV index on STI index, by region"), "regression table")
    two = rep.table(r"^HIV index on STI index with county and year fixed effects")
    df = rep.table(r"^Degrees of freedom")
    rows, few, gone = [], 0, 0
    for i, r in shown.iterrows():
        hiv = next(m for m in HIV_MEASURES if LABEL[m] == r["HIV measure"])
        if (t.hiv and hiv not in t.hiv) or not _region(r["Region (counties)"], t.regions):
            continue
        for sti in t.stis or STIS:
            name, d = LABEL[sti], float("nan")
            if df is not None:
                d = df[1].at[i, f"{name} df"]
            few += bool(d < FEW_DF)
            none = pd.isna(num.at[i, f"{name} slope"])
            gone += none
            r2 = num.at[i, f"{name} r2_partial"]
            rows.append([r["HIV measure"], name, r["Region (counties)"], r[name], "" if pd.isna(d) else f"{d:.1f}",
                         "" if pd.isna(r2) else f"{r2:.2f}", two[2].at[i, name] if two is not None else ""])
    if not rows:
        raise ExtractError("This report has no such region.")
    out = [f"OLS slope of the HIV index on the STI index, year fixed effects: {_head(rep)}", "",
           _grid(["HIV measure", "STI", "Region (counties)", "Slope [95% interval]", "df", "Partial R²",
                  "With county effects too"], rows, 3), "",
           f"  From Table {n1}" + (f" (degrees of freedom: Table {df[0]}" if df else "")
           + (f"{'; ' if df else ' ('}county and year effects: Table {two[0]})" if two else ")" if df else "") + ".",
           f"  {len(rows)} of the report's {len(shown) * len(STIS)} slopes. Say so if you quote one of them."]
    if few:
        out.append(f"  {few} rest on fewer than {FEW_DF} degrees of freedom: treat those intervals as rough.")
    if gone:
        out.append(f"  {gone} have no estimate, usually because the base-year mean is zero or the counts are suppressed.")
    return "\n".join(out)


def _base_rates(rep: Report, t: Target) -> str:
    n, _, shown = _need(rep.table(r"base rates per 100,000"), "table of base rates")
    keep = shown[[_region(r, t.regions) for r in shown["Region"]]]
    asked = [LABEL[m] for m in (*t.stis, *t.hiv)] or list(shown.columns[1:])
    if keep.empty:
        raise ExtractError("This report has no such region.")
    return "\n".join([f"Mean county rate per 100,000 in the base year: {_head(rep)}", "",
                      _grid(["Region", *asked], keep[["Region", *asked]].values.tolist(), 1), "",
                      f"  From Table {n}. In brackets: counties with a value, of all in the region."])


def _forecast(rep: Report, t: Target) -> str:
    n, _, shown = _need(rep.table(r"^Forecasts, back-test errors"), "forecast table")
    rows = shown[shown["Section"] == "Forecast"].drop(columns="Section")
    target = rep.record["model_specifications"]["target"]
    county = rep.record["counties_summary"].split("table county ")[-1]
    chosen = re.search(r"^\*\*Preferred model\.\*\* (.+)$", (rep.folder / "report.qmd").read_text(encoding="utf-8"), re.M)
    return "\n".join([f"Forecast of {LABEL.get(target, target)} per 100,000, {county}, {STATE_NAMES[rep.record['state']]}",
                      "", _grid(list(rows.columns), rows.values.tolist(), 1), "",
                      f"  From Table {n}." + (" ★ " + chosen.group(1).replace("**", "") if chosen else "")])


def _maps(rep: Report, t: Target) -> tuple[str, list[Path]]:
    """Copy the report's base-year map or maps to reports/, beside the PDF."""
    want = [w for w, on in (("HIV", t.hiv or not t.stis), ("STI", t.stis or not t.hiv)) if on]
    out, files = [f"County index map in the base year: {_head(rep)}", ""], []
    REPORTS_DIR.mkdir(parents=True, exist_ok=True)
    stem = rep.pdf.stem if rep.pdf else f"{time.strftime('%Y%m%d-%H%M%S')}_{rep.folder.name}"
    order = {"HIV": ("hiv_prevalence", "hiv_diagnoses"), "STI": ("gonorrhea", "chlamydia", "syphilis")}
    for w in want:
        n, png = _need(rep.figure(rf"^{w} index by county in the base year"), f"{w} map")
        files.append(REPORTS_DIR / f"{stem}_map_{w}.png")
        files[-1].write_bytes(png.read_bytes())
        out.append(f"  Figure {n}, left to right: {', '.join(LABEL[m] for m in order[w])}")
        out.append(f"  {files[-1]}")
    out += ["", *SHADES]
    return "\n".join(out), files


def combine(reps: list[Report], t: Target) -> tuple[str, list[Path]]:
    """Maps of several years as one PNG in reports/, in year order: the base-year maps of several reports, or the maps one
    report drew for --map-years against its one base year. Only the heading and the last lines are added to them. The full
    configuration records are in the PNG's metadata.
    # R: magick::image_append(magick::image_read(files), stack = TRUE) |> magick::image_write("map.png")"""
    want = [w for w, on in (("HIV", t.hiv or not t.stis), ("STI", t.stis or not t.hiv)) if on]
    base = reps[0].record["index_base_year"] if len(reps) == 1 else None
    if base is None:
        years = [str(r.record["index_base_year"]) for r in reps]
        sources = [[_need(r.figure(rf"^{w} index by county in the base year"), f"{w} map")[1] for w in want] for r in reps]
    else:
        drawn = reps[0].folder.parent / "maps"
        years = sorted({p.stem.split("_")[1] for p in drawn.glob("*.png")})
        sources = [[drawn / f"{w}_{y}.png" for w in want] for y in years]
    state, hashes = reps[0].record["state"], [r.record["config_hash"] for r in reps]
    cells = []
    for files in sources:                        # one cell per year: its HIV map, its STI map, or both side by side
        maps = [Image.open(f).convert("RGB") for f in files]
        cell = Image.new("RGB", (sum(m.width for m in maps), max(m.height for m in maps)), maps[0].getpixel((0, 0)))
        x = 0
        for m in maps:
            cell.paste(m, (x, 0))
            x += m.width
        cells.append(cell)
    across = 2 if len(cells) > 2 and len(want) == 1 else 1
    w, h, gap = max(c.width for c in cells), max(c.height for c in cells), 24
    big, small = (ImageFont.truetype(font_manager.findfont("DejaVu Sans"), n) for n in (30, 17))
    runs = f"Configuration: {hashes[0]}." if base else (
        f"Configurations: {', '.join(f'{y} {c}' for y, c in zip(years, hashes))}.")
    how = (f"Every year is from one run with base year {base}: 1 is the region's mean in {base}." if base else
           "Each year is a separate run with that year as its base: 1 is the region's mean in the year mapped.")
    foot = textwrap.wrap(f"{how} {runs}", int(across * w / 10.5))
    top, bottom = 80, 24 + 24 * len(foot)
    down = -(-len(cells) // across)
    page = Image.new("RGB", (across * w + (across - 1) * gap, top + down * (h + gap) + bottom), cells[0].getpixel((0, 0)))
    for i, c in enumerate(cells):
        page.paste(c, ((i % across) * (w + gap), top + (i // across) * (h + gap)))
    draw = ImageDraw.Draw(page)
    draw.text((24, 24), f"{STATE_NAMES[state]}: {' and '.join(want)} index by county, {', '.join(years)}"
              + (f" (base year {base})" if base else ""), "#0b0b0b", big)
    for i, line in enumerate(foot):
        draw.text((24, top + down * (h + gap) + 24 * i), line, "#52514e", small)
    meta = PngInfo()
    meta.add_text("Shiny-HIV configurations", json.dumps([r.record for r in reps], default=str))
    REPORTS_DIR.mkdir(parents=True, exist_ok=True)
    path = REPORTS_DIR / f"{time.strftime('%Y%m%d-%H%M%S')}_sti_index_{state}_maps_{'_'.join(want)}_{'-'.join(years)}{f'_base{base}' if base else ''}.png"
    page.save(path, pnginfo=meta)
    order = {"HIV": "HIV prevalence, HIV diagnoses", "STI": "Gonorrhea, Chlamydia, Syphilis (P&S)"}
    return "\n".join([f"County index maps, {STATE_NAMES[state]}: {', '.join(years)} in one image", "", f"  {path.name}",
                      f"  in {path.parent}", "", f"  Left to right in each year: {', '.join(order[w] for w in want)}.",
                      f"  {how}", *SHADES, "",
                      f"{runs} The report{'s themselves were' if len(reps) > 1 else ' itself was'} not kept."]), [path]


def read(rep: Report, t: Target) -> tuple[str, list[Path]]:
    """The answer as text, and any image files written."""
    if t.get not in GETS[rep.kind]:
        raise ExtractError(f"A {rep.kind} report has no {t.get.replace('_', ' ')}; it has {', '.join(GETS[rep.kind])}.")
    body, files = _maps(rep, t) if t.get == "map" else (
        {"slope": _slopes, "base_rate": _base_rates, "forecast": _forecast}[t.get](rep, t), [])
    foot = f"Configuration {rep.record['config_hash']}." + (f" Full report: {rep.pdf}" if rep.pdf else "")
    return f"{body}\n\n{foot}", files


def answer(command: list[str], target: Target | None = None, show: bool = True) -> int:
    """Run one command quietly, or several for maps of several years, print what was asked for, and open an image if there
    is one. Returns an exit code."""
    live = sys.stderr.isatty()
    try:
        jobs = parse_commands(command)
        kind, many = jobs[0][0], len(jobs) > 1
        target = target or Target(GETS[kind][0])
        if target.get not in GETS[kind]:
            raise ExtractError(f"A{'n' if kind == 'index' else ''} {kind} report has no "
                               f"{target.get.replace('_', ' ')}; it has {', '.join(GETS[kind])}.")
        merge = many or "--map-years" in jobs[0]             # one image from several years of maps
        if merge and target.get != "map":
            raise ExtractError("Only maps can be shown for several years at once.")
        what = f"Building {len(jobs)} reports" if many else "Building the report"

        def tick(seconds: float, done: int) -> None:
            if live:
                print(f"\r{what} ... {seconds:.0f} s{f', {done} done' if many else ''} (Ctrl-C stops it)", end="",
                      file=sys.stderr, flush=True)
        with tempfile.TemporaryDirectory(prefix="stif_extract_") as d:
            if not live:
                print(f"{what} ...", file=sys.stderr, flush=True)
            reps = run(jobs, Path(d), keep=not merge, tick=tick)
            text, files = combine(reps, target) if merge else read(reps[0], target)
    except ExtractError as exc:
        print(f"{WIPE if live else ''}{exc}", file=sys.stderr)
        return 1
    except KeyboardInterrupt:
        print("\nStopped; no report was kept.", file=sys.stderr)
        return 130
    print(f"{WIPE if live else ''}{text}")
    if show and files and sys.platform == "darwin" and sys.stdout.isatty():
        subprocess.run(["open", *map(str, files)], check=False)
    return 0
