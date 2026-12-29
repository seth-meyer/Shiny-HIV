"""Ask in plain English. A question about the published numbers is answered from the data with DuckDB (stif/query.py,
D-89); a request for an analysis gets the Shiny-HIV settings to approve, and nothing is run (stif/planner.py, D-88).

    uv run python scripts/plan_analysis.py "What are the highest HIV diagnosis rate counties in Wisconsin in 2018?"
    uv run python scripts/plan_analysis.py "Is chlamydia associated with HIV in Wisconsin, weighted by population?"
    uv run python scripts/plan_analysis.py --model gemma4 --reply "Forecast gonorrhea in Dane County, Wisconsin"

Needs Ollama running on this computer with the model downloaded (`ollama pull qwen3.5`).

# R: Rscript plan_analysis.R "question"
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from stif import planner                                  # noqa: E402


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
    return 0 if ans.ready or ans.declined else 1


if __name__ == "__main__":
    raise SystemExit(main())
