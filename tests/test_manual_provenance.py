"""The user manual's build provenance guard (scripts/build_manual.py; DECISIONS D-77): the cached runs are used only
with the code, dependencies, data and settings that computed them.

# R: testthat::expect_error(load_cache(), "--refresh") with a cache whose provenance differs; no data files needed.
"""
from __future__ import annotations

import importlib
import os
import pickle
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def bm():
    """build_manual, imported without leaving its environment default (no report archive) behind for other tests."""
    before = os.environ.get("SHINY_HIV_REPORT_ARCHIVE")
    sys.path.insert(0, str(ROOT / "scripts"))
    mod = importlib.import_module("build_manual")
    yield mod
    if before is None:
        os.environ.pop("SHINY_HIV_REPORT_ARCHIVE", None)
    else:
        os.environ["SHINY_HIV_REPORT_ARCHIVE"] = before


def _package(root: Path, source: str) -> Path:
    (root / "stif").mkdir(parents=True, exist_ok=True)
    f = root / "stif" / "m.py"
    f.write_text(source, encoding="utf-8")
    return f


def test_code_fingerprint_ignores_docstrings_comments_and_layout_but_not_code(bm, tmp_path):
    src = '"""Module."""\n\ndef f(x):\n    """Doc."""\n    return x + 1  # one\n\nLABEL = "Rate"\n'
    _package(tmp_path, src)
    base = bm.code_fingerprints(tmp_path)
    assert list(base) == ["stif/m.py"]
    _package(tmp_path, '"""Other words.\n# R: f <- function(x) x + 1"""\n# a comment\ndef f( x ):\n'
                       '    """Other doc."""\n\n    return x+1\nLABEL = "Rate"\n')
    assert bm.code_fingerprints(tmp_path) == base                             # docstrings, comments, layout
    _package(tmp_path, src.replace("x + 1", "x + 2"))
    assert bm.code_fingerprints(tmp_path) != base                             # a number
    _package(tmp_path, src.replace('"Rate"', '"Rate per 100,000"'))
    assert bm.code_fingerprints(tmp_path) != base                             # a string that is not a docstring


def test_stale_names_each_kind_of_change(bm):
    now = {"code": {"stif/a.py": "1", "stif/b.py": "2"}, "dependencies": "L", "data": {"x.parquet": "sha256:1"},
           "settings": {"state": "CA", "preset": {"base_year": 2010}}}
    assert bm.stale(now, now) == []
    old = {"code": {"stif/a.py": "0", "stif/c.py": "3"}, "dependencies": "K", "data": {"x.parquet": "sha256:0"},
           "settings": {"state": "CA", "preset": {"base_year": 2019}}}
    got = bm.stale(old, now)
    assert got == ["code: stif/a.py, stif/b.py (new), stif/c.py (removed)", "data files: x.parquet",
                   "the example's settings: preset", "dependencies: uv.lock"]
    assert "D-77" in bm.stale(None, now)[0]                                    # a cache from before the guard


def test_load_cache_refuses_a_stale_cache_and_returns_a_current_one(bm, tmp_path, monkeypatch):
    now = {"code": {"stif/a.py": "1"}, "dependencies": "L", "data": {}, "settings": {}}
    monkeypatch.setattr(bm, "CACHE", tmp_path)
    monkeypatch.setattr(bm, "provenance", lambda root=ROOT: now)
    cache = {"built": "2026-12-04 06:52", "rec": {"app_version": "1.6.0"},
             "provenance": {**now, "code": {"stif/a.py": "0"}}}
    (tmp_path / "california.pkl").write_bytes(pickle.dumps(cache))
    with pytest.raises(SystemExit) as e:
        bm.load_cache()
    msg = str(e.value)
    assert "1.6.0" in msg and "code: stif/a.py" in msg and "--refresh" in msg
    (tmp_path / "california.pkl").write_bytes(pickle.dumps({**cache, "provenance": now}))
    assert bm.load_cache()["provenance"] == now


def test_provenance_covers_the_package_the_lock_the_data_and_the_settings(bm):
    from stif import data
    p = bm.provenance()
    for f in ("stif/imputation.py", "stif/config.py", "stif/sti_index.py", "stif/tabs/forecast_tab.py"):
        assert f in p["code"], f
    assert len(p["dependencies"]) == 64 and set(p["data"]) == set(data.data_versions())
    assert p["settings"]["preset"] == bm.PRESET and p["settings"]["state"] == bm.STATE
