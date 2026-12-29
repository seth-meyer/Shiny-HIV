"""Run a make_report.py command and read the figures asked for out of the report it builds (D-90).

The command is run exactly as given, so the report is the one that was approved; only `--assets` is added, which writes
the report's tables (full precision) and figures beside it. The answer is read from those files. Nothing is worked out
again here, so a number shown is a number in the PDF, with the table it comes from.

Only this project's make_report.py is ever run, from a list of arguments and never through a shell.

# R: system2("Rscript", c("make_report.R", args)); readr::read_csv("tables/tab03-....csv")
"""
from __future__ import annotations

import json
import re
import shlex
import subprocess
import sys
import tempfile
import time
import zipfile
from dataclasses import dataclass
from pathlib import Path

import pandas as pd

from .config import APP_DIR, HIV_MEASURES, LABEL, REPORTS_DIR, STATE_NAMES, STIS

GETS = {"index": ("slope", "base_rate", "map"), "forecast": ("forecast",)}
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


def run(args: list[str], folder: Path, tick=None) -> Report:
    """Build the report and unpack its tables and figures into `folder`. `tick(seconds)` is called while it runs."""
    began = time.time()
    with tempfile.TemporaryFile("w+", encoding="utf-8") as log:
        job = subprocess.Popen([sys.executable, str(APP_DIR / "scripts" / "make_report.py"), *args, "--assets",
                                str(folder), "--assets-only-there"], cwd=APP_DIR, stdin=subprocess.DEVNULL, stdout=log,
                               stderr=subprocess.STDOUT, text=True)
        try:
            while True:
                try:
                    code = job.wait(timeout=1)
                    break
                except subprocess.TimeoutExpired:
                    if tick:
                        tick(time.time() - began)
        except BaseException:                    # Ctrl-C: do not leave the run going
            job.terminate()
            job.wait()
            raise
        log.seek(0)
        said = log.read().strip()
    if code:
        raise ExtractError("The report could not be built: " + (said.splitlines() or ["no message"])[-1])
    with zipfile.ZipFile(next(folder.glob("report_assets_*.zip"))) as z:
        z.extractall(folder)
    home = next(p.parent for p in folder.glob("*/record.json"))
    record = json.loads((home / "record.json").read_text(encoding="utf-8"))
    pdfs = sorted(REPORTS_DIR.glob(f"*_{record['config_hash']}.pdf"), key=lambda p: p.stat().st_mtime)
    new = [p for p in pdfs if p.stat().st_mtime >= began - 1]
    return Report(args[0], home, record, new[-1] if new else None)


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
    out += ["", "  Shade is the county's index, its rate over its region's base-year mean, within each region's own range:",
            "  compare counties of one colour, not counties of different colours. It is not the rate itself."]
    return "\n".join(out), files


def read(rep: Report, t: Target) -> tuple[str, list[Path]]:
    """The answer as text, and any image files written."""
    if t.get not in GETS[rep.kind]:
        raise ExtractError(f"A {rep.kind} report has no {t.get.replace('_', ' ')}; it has {', '.join(GETS[rep.kind])}.")
    body, files = _maps(rep, t) if t.get == "map" else (
        {"slope": _slopes, "base_rate": _base_rates, "forecast": _forecast}[t.get](rep, t), [])
    foot = f"Configuration {rep.record['config_hash']}." + (f" Full report: {rep.pdf}" if rep.pdf else "")
    return f"{body}\n\n{foot}", files


def answer(command: list[str], target: Target | None = None, show: bool = True) -> int:
    """Run a command quietly, print what was asked for, and open an image if there is one. Returns an exit code."""
    live = sys.stderr.isatty()

    def tick(seconds: float) -> None:
        if live:
            print(f"\rBuilding the report ... {seconds:.0f} s (Ctrl-C stops it)", end="", file=sys.stderr, flush=True)
    try:
        args = parse_command(command)
        target = target or Target(GETS[args[0]][0])
        if target.get not in GETS[args[0]]:
            raise ExtractError(f"A{'n' if args[0] == 'index' else ''} {args[0]} report has no "
                               f"{target.get.replace('_', ' ')}; it has {', '.join(GETS[args[0]])}.")
        with tempfile.TemporaryDirectory(prefix="stif_extract_") as d:
            if not live:
                print("Building the report ...", file=sys.stderr, flush=True)
            rep = run(args, Path(d), tick)
            text, files = read(rep, target)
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

