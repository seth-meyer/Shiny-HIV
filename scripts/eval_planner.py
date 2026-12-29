"""Score a local model on the planner's questions (tests/fixtures/planner_questions.json; stif/planner.py, D-88).

    uv run python scripts/eval_planner.py                    # the 30 test questions
    uv run python scripts/eval_planner.py --set practice     # the questions to adjust the prompt on
    uv run python scripts/eval_planner.py --model gemma4 --out results.json

    uv run python scripts/eval_planner.py --set lookup_test  # questions about the published numbers (D-89)

A question is right when the plan is: the same action, states and configuration as the correct settings give, with the
same problems reported. A plan that is ready to run but has other settings is a WRONG RUN, the error that matters most,
because it is the one a person has to catch. For a question about the published numbers, right means exactly the queries
written in the file, or no answer when the file says `stop`; an answer to anything else is a WRONG RUN.

# R: mean(purrr::map2_lgl(replies, truth, ~ identical(plan(.x), plan(.y))))
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from stif import planner, query                                  # noqa: E402

QUESTIONS = ROOT / "tests" / "fixtures" / "planner_questions.json"


def signature(ans: planner.Answer) -> tuple:
    """What makes two answers the same: how it was settled, and the configuration of every run."""
    return (ans.declined, tuple(ans.problems),
            tuple(sorted(((p.kind, p.state, repr(p.config), tuple(p.problems)) for p in ans.plans))))


def expected_queries(item: dict) -> list[query.Query]:
    def one(d: dict) -> query.Query:
        d = {k: tuple(v) if isinstance(v, list) else v for k, v in d.items()}
        return query.Query(**d | {"places": tuple(sorted(d.get("places", ()))),
                                  "limits": tuple(query.Limit(*c) for c in d.get("limits", ()))})
    return [one(d) for d in item.get("queries", [])]


def score_lookup(item: dict, reply: dict) -> tuple[str, planner.Answer]:
    got = planner.build(item["question"], reply)
    if (not got.ready) if item.get("stop") else (got.ready and got.queries == expected_queries(item)):
        return "right", got
    return ("WRONG RUN" if got.ready else "wrong, not runnable"), got


def score(question: str, settings: dict, reply: dict) -> tuple[str, planner.Answer]:
    got, want = planner.build(question, reply), planner.build(question, settings)
    if signature(got) == signature(want):
        return "right", got
    return ("WRONG RUN" if got.ready else "wrong, not runnable"), got


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--model", default=planner.DEFAULT_MODEL)
    ap.add_argument("--set", default="test", choices=["test", "practice", "lookup_test", "lookup_practice"])
    ap.add_argument("--out", type=Path, help="write every reply and score to this JSON file")
    a = ap.parse_args(argv)
    rows = []
    for q in json.loads(QUESTIONS.read_text(encoding="utf-8"))[a.set]:
        t = time.time()
        try:
            reply = planner.ask(q["question"], a.model)
            verdict, got = score_lookup(q, reply) if a.set.startswith("lookup") else score(q["question"], q["settings"], reply)
        except planner.PlannerError as exc:
            reply, verdict, got = {"error": str(exc)}, "no reply", None
        rows.append({**q, "reply": reply, "verdict": verdict, "seconds": round(time.time() - t, 1)})
        print(f"{len(rows):>2} {rows[-1]['seconds']:>5}s  {verdict:<20} {q['question']}", flush=True)
        if verdict != "right":
            print(f"      stated:  {json.dumps(q.get('settings') or q.get('queries') or 'stop')}\n"
                  f"      replied: {json.dumps(reply)}", flush=True)
            if got is not None and a.set.startswith("lookup"):
                print(f"      read as: {got.queries or got.problems or got.declined}", flush=True)
    n = {v: sum(r["verdict"] == v for r in rows) for v in dict.fromkeys(r["verdict"] for r in rows)}
    print(f"\n{a.model}, {a.set}: {n.get('right', 0)} of {len(rows)} right; " + "; ".join(
        f"{k} {v}" for k, v in n.items() if k != "right"))
    if a.out:
        a.out.write_text(json.dumps({"model": a.model, "set": a.set, "rows": rows}, indent=1), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
