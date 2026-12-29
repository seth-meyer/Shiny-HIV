"""Ask in plain English. A question about the published numbers is answered from the data with DuckDB (stif/query.py,
D-89); a request for an analysis gets the Shiny-HIV settings to approve, and nothing is run (stif/planner.py, D-88).
When the question asks to see a figure or a map of that analysis, it then asks whether to build the report and read it
out (D-90): y runs it, n stops, c goes through the settings first.

    uv run python scripts/plan_analysis.py "What are the highest HIV diagnosis rate counties in Wisconsin in 2018?"
    uv run python scripts/plan_analysis.py "Is chlamydia associated with HIV in Wisconsin, weighted by population?"
    uv run python scripts/plan_analysis.py --model gemma4 --reply "Forecast gonorrhea in Dane County, Wisconsin"

Needs Ollama running on this computer with the model downloaded (`ollama pull qwen3.5`).

# R: Rscript plan_analysis.R "question"
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from stif import extract, planner                         # noqa: E402

ASK = "Run queryextract with the above configuration? y/n/c "


def _reply(prompt: str) -> str:
    try:
        return input(prompt).strip()
    except EOFError:
        return "n"


def change_settings(plans: list[planner.Plan], question: str) -> list[planner.Plan]:
    """Go through the settings of one state's run, or of its runs for several map years, one by one. Enter keeps the value
    shown; "default" puts the app's own back. Maps are asked for their years, then for one base year or each its own."""
    plan = plans[0]
    maps = bool(re.search(planner.MAP, question, re.I)) and plan.kind == "index"
    years = plan.settings.get("map_years") or [p.settings.get("base_year", planner.DEFAULT_BASE_YEAR) for p in plans]
    base = plan.settings["base_year"] if "map_years" in plan.settings else None       # None: each map its own year
    typed_for_maps: set = set()
    print(f"\n{planner.STATE_NAMES[plan.state]}. Enter keeps a setting; \"default\" restores the app's.")
    new: dict = {}
    for key in planner.CHOICES[plan.kind]:
        now = {a: b for a, b, _ in planner.change(plan, new, question).rows}
        if maps and key == "base_year":
            print(f"\nYears mapped: {', '.join(map(str, years))}")
            while typed := _reply("  new value (one or more years, such as 2014-2017): "):
                if got := planner.years_named(typed, *planner.MAP_YEARS)[0]:
                    years = got
                    typed_for_maps.add("map_years")
                    break
                print("  Give one or more four-digit years.")
            print(f"\nIndex base year: {base or 'each map its own year'}")
            while typed := _reply("  new value (one year for every map, or each): "):
                try:
                    base = None if typed.lower() == "each" else planner.DEFAULT_BASE_YEAR if typed.lower() == "default" \
                        else planner.read_choice(plan.kind, key, typed)
                    typed_for_maps.add("base_year")
                    break
                except ValueError as exc:
                    print(f"  {exc}")
            if base is None and "map_years" in typed_for_maps:
                typed_for_maps.add("base_year")          # the base years follow the years mapped
            continue
        label = planner.FIELD_LABEL[key]
        if key.startswith("regions_") and key != "regions_from" and not {**plan.settings, **new}.get("regions_from"):
            continue                             # years to draw regions from, when none are drawn
        if label not in now and not key.startswith("regions_"):
            continue                             # has no effect here, such as the population source without weights
        options = planner.choices(plan.kind, key)
        print(f"\n{label}: {now.get(label, 'default')}")
        for i, o in enumerate(options, 1):
            text = planner.CHOICE_LABEL.get(key, {}).get(o, "")
            print(f"  {i}  {o}" + (f": {text}" if text and text != o else ""))
        many = planner.CHOICES[plan.kind][key]["type"] == "array"
        while typed := _reply("  new value" + (" (several with commas, or none)" if many else "") + ": "):
            try:
                new[key] = None if typed.lower() == "default" else planner.read_choice(plan.kind, key, typed)
                break
            except ValueError as exc:
                print(f"  {exc}")
    if maps:
        return [planner.change(plan, {**new, **m}, question, {*new, *typed_for_maps}) for m in planner.map_settings(years, base)]
    return [planner.change(plan, new, question)]


def offer(ans: planner.Answer) -> int:
    """Ask y/n/c until the answer is y or n. Runs nothing unless the answer is y."""
    while True:
        got = _reply(ASK if ans.ready else "Change the settings? c/n ").lower()[:1]
        if got == "y" and ans.ready:
            print()
            return max(extract.answer([planner.command(p) for p in run], run[0].figures) for run in ans.runs)
        if got == "n":
            return 0
        if got == "c":
            ans.plans = [p for run in ans.runs for p in change_settings(run, ans.question)]
            ans.notes = [n for n in ans.notes if not n.startswith("The report maps the index base year")]
            print("\n" + planner.describe(ans))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("question")
    ap.add_argument("--model", default=planner.DEFAULT_MODEL, help=f"Ollama model (default {planner.DEFAULT_MODEL})")
    ap.add_argument("--reply", action="store_true", help="also print the model's own reply, before any check")
    ap.add_argument("--all", action="store_true", help="show every row of a ranking, not the first 20")
    ap.add_argument("--sql", action="store_true", help="also print the DuckDB statements, which run as they are")
    a = ap.parse_args(argv)
    try:
        reply = planner.ask(a.question, a.model)
    except planner.PlannerError as exc:
        print(exc, file=sys.stderr)
        return 2
    if a.reply:
        print(f"{a.model} replied: {json.dumps(reply)}\n")
    ans = planner.build(a.question, reply)
    print(planner.describe(ans, everything=a.all, show_sql=a.sql))
    if ans.ready and ans.plans and all(p.figures for p in ans.plans) and sys.stdin.isatty():
        return offer(ans)
    return 0 if ans.ready or ans.declined else 1


if __name__ == "__main__":
    raise SystemExit(main())
