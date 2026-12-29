"""queryextract: run a make_report.py command in the background and print only the figures asked for (D-90).

    uv run python scripts/extract_report.py --get slope --region R2 uv run python scripts/make_report.py index --state CA
    uv run python scripts/extract_report.py --get map --hiv hiv_diagnoses "uv run python scripts/make_report.py index ..."

The command is the one plan_analysis.py prints under "To run it", as it is or in quotes. The full report is kept in
reports/ as always. For maps of several years give one command per base year, each in quotes: they are built at the same
time, the maps are saved in reports/ as one image, and the reports are not kept (D-91). One command with `--map-years 2014
2015 ...` maps those years from a single run and base year instead. Options go before the command:

    --get      slope (OLS slopes of the HIV index on the STI index), base_rate, map; forecast for a forecast report
    --region   R1,R2,...          --hiv   hiv_diagnoses,hiv_prevalence          --sti   chlamydia,gonorrhea,syphilis

# R: Rscript extract_report.R --get slope --region R2 "Rscript make_report.R index --state CA"
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from stif import extract                                  # noqa: E402
from stif.config import HIV_MEASURES, STIS                # noqa: E402


def _list(options=None):
    def read(text: str) -> tuple[str, ...]:
        got = tuple(w.strip() for w in text.split(",") if w.strip())
        if options and (bad := [w for w in got if w not in options]):
            raise argparse.ArgumentTypeError(f"{', '.join(bad)} is not one of {', '.join(options)}")
        return got
    return read


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--get", choices=[g for v in extract.GETS.values() for g in v])
    ap.add_argument("--region", type=_list(), default=())
    ap.add_argument("--hiv", type=_list(HIV_MEASURES), default=())
    ap.add_argument("--sti", type=_list(STIS), default=())
    ap.add_argument("command", nargs=argparse.REMAINDER, help="the make_report.py command")
    a = ap.parse_args(argv)
    if not a.command:
        ap.error("give the command printed under \"To run it\"")
    try:
        kind = extract.parse_commands(a.command)[0][0]
    except extract.ExtractError as exc:
        print(exc, file=sys.stderr)
        return 1
    return extract.answer(a.command, extract.Target(a.get or extract.GETS[kind][0], a.region, a.hiv, a.sti))


if __name__ == "__main__":
    raise SystemExit(main())
