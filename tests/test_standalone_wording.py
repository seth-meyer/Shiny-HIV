"""What a user reads names no earlier project (D-75): the app's labels, notes and Methods text, the report and
reproduction-code templates, the command-line help and the user manual.

Only string literals are checked, never docstrings or comments: those are for developers, and the provenance they
record (docs/DECISIONS.md, docs/SOURCES.md) stays. The generic "a paper" (a model sentence for a paper) is allowed.

# R: testthat::expect_false(any(grepl(banned, strings, ignore.case = TRUE))) over the parsed sources.
"""
from __future__ import annotations

import ast
import re

import pytest

from conftest import ROOT

BANNED = re.compile(r"\bHW5\b|TDA-EHE|Shiny-TDA|EHE dashboard|ehe-dashboard|\bthe paper\b|paper's|\(v2\)|\bv2\.\d|"
                    r"\bpaper v\d|Paper STI Index|Paper regions|STI_Index_v|cs715", re.I)

SOURCES = sorted([ROOT / "shiny-hiv-app.py", ROOT / "scripts" / "make_report.py", ROOT / "scripts" / "build_manual.py",
                  *(ROOT / "stif").glob("*.py"), *(ROOT / "stif" / "tabs").glob("*.py"),
                  *(ROOT / "scripts" / "manual_pages").glob("*.py")])


def literal_strings(path):
    """(line, text) of every string literal in a Python file except docstrings; f-string parts included.
    # R: getParseData(parse(path)) |> subset(token == "STR_CONST")"""
    tree = ast.parse(path.read_text())
    docs = {id(n.body[0].value) for n in ast.walk(tree)
            if isinstance(n, (ast.Module, ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)) and n.body
            and isinstance(n.body[0], ast.Expr) and isinstance(n.body[0].value, ast.Constant)}
    return [(n.lineno, n.value) for n in ast.walk(tree)
            if isinstance(n, ast.Constant) and isinstance(n.value, str) and id(n) not in docs]


def test_the_banned_pattern_catches_the_old_labels_and_spares_generic_words():
    for old in ("Paper regions (v2)", "Pooled OLS on the prior year (paper v2)", "as in TDA-EHE", "as in HW5",
                "as in the EHE dashboard", "the paper's pooled OLS"):
        assert BANNED.search(old), old
    for ok in ("Preset regions", "a model sentence for a paper", "EHE jurisdiction", "paper", "9,999 (default)"):
        assert not BANNED.search(ok), ok


@pytest.mark.parametrize("path", SOURCES, ids=lambda p: str(p.relative_to(ROOT)))
def test_user_facing_strings_name_no_earlier_project(path):
    hits = [f"{path.name}:{ln}: {s[:80]!r}" for ln, s in literal_strings(path) if BANNED.search(s)]
    assert not hits, "\n".join(hits)


def test_reproduction_templates_name_no_earlier_project():
    hits = [f"{p.name}:{i}" for p in sorted((ROOT / "stif" / "repro").iterdir()) if p.is_file()
            for i, line in enumerate(p.read_text().splitlines(), 1) if BANNED.search(line)]
    assert not hits, hits


def test_methods_text_and_setting_labels_name_no_earlier_project():
    from stif import config
    md = (ROOT / "docs" / "METHODS.md").read_text()
    assert not BANNED.search(md), "re-export docs/METHODS.md (scripts/export_methods.py)"
    assert not any(BANNED.search(v) for v in config.STI_FORECAST_METHODS.values())
