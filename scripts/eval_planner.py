"""Score a local model on the planner's questions (tests/fixtures/planner_questions.json; stif/planner.py, D-88).

    uv run python scripts/eval_planner.py                    # the 30 test questions
    uv run python scripts/eval_planner.py --set practice     # the questions to adjust the prompt on
    uv run python scripts/eval_planner.py --model gemma4 --out results.json

A question is right when the plan is: the same action, states and configuration as the correct settings give, with the
same problems reported. A plan that is ready to run but has other settings is a WRONG RUN, the error that matters most,
because it is the one a person has to catch.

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

from stif import planner                                  # noqa: E402

QUESTIONS = ROOT / "tests" / "fixtures" / "planner_questions.json"


def signature(ans: planner.Answer) -> tuple:
    """What makes two answers the same: how it was settled, and the configuration of every run."""
    return (ans.declined, tuple(ans.problems),
            tuple(sorted(((p.kind, p.state, repr(p.config), tuple(p.problems)) for p in ans.plans))))


def score(question: str, settings: dict, reply: dict) -> tuple[str, planner.Answer]:
    got, want = planner.build(question, reply), planner.build(question, settings)
    if signature(got) == signature(want):
        return "right", got
    return ("WRONG RUN" if got.ready else "wrong, not runnable"), got


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--model", default=planner.DEFAULT_MODEL)
    ap.add_argument("--set", default="test", choices=["test", "practice"])
    ap.add_argument("--out", type=Path, help="write every reply and score to this JSON file")
    a = ap.parse_args(argv)
    rows = []
    for q in json.loads(QUESTIONS.read_text(encoding="utf-8"))[a.set]:
        t = time.time()
        try:
            reply = planner.ask(q["question"], a.model)
            verdict, _ = score(q["question"], q["settings"], reply)
        except planner.PlannerError as exc:
            reply, verdict = {"error": str(exc)}, "no reply"
        rows.append({**q, "reply": reply, "verdict": verdict, "seconds": round(time.time() - t, 1)})
        print(f"{len(rows):>2} {rows[-1]['seconds']:>5}s  {verdict:<20} {q['question']}", flush=True)
        if verdict != "right":
            print(f"      stated:  {json.dumps(q['settings'])}\n      replied: {json.dumps(reply)}", flush=True)
    n = {v: sum(r["verdict"] == v for r in rows) for v in dict.fromkeys(r["verdict"] for r in rows)}
    print(f"\n{a.model}, {a.set}: {n.get('right', 0)} of {len(rows)} right; " + "; ".join(
        f"{k} {v}" for k, v in n.items() if k != "right"))
    if a.out:
        a.out.write_text(json.dumps({"model": a.model, "set": a.set, "rows": rows}, indent=1), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
