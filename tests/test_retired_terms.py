"""2.0.0 (D-87): the app no longer names the Ending the HIV Epidemic initiative or PS21-2102, and every configuration
hash cited before it still matches.

# R: testthat::expect_false(any(grepl(terms, readLines(f)))) over the app's sources; expect_identical(record_hash(new), old)
"""
from __future__ import annotations

import copy
import re

import pytest

from conftest import ROOT

# Words, not parts of words ("WHERE", "rehearse"); "ehe_features" is the archive package the two constants come from.
TERMS = re.compile(r"(?<![a-z])ehe(?![a-z])|ps21|2102(?!\d)|ending the hiv|(?<![a-z])cbos?(?![a-z])|rural|"
                   r"community-based organi", re.I)
SOURCES = sorted(p for p in [ROOT / "shiny-hiv-app.py", ROOT / "README.md", ROOT / "pyproject.toml",
                             ROOT / "docs" / "METHODS.md", ROOT / "scripts" / "build_manual.py",
                             ROOT / "scripts" / "make_report.py", ROOT / "scripts" / "make_data_zip.py",
                             *(ROOT / "stif").rglob("*"), *(ROOT / "scripts" / "manual_pages").glob("*.py")]
                 if p.is_file() and p.suffix in {".py", ".R", ".r", ".tmpl", ".txt", ".md", ".toml", ".css", ".js"}
                 and "archive" not in p.relative_to(ROOT).parts)


@pytest.mark.parametrize("path", SOURCES, ids=lambda p: str(p.relative_to(ROOT)))
def test_no_source_names_the_retired_programmes(path):
    hits = [f"{n}: {line.strip()[:120]}" for n, line in enumerate(path.read_text().splitlines(), 1)
            if TERMS.search(line.replace("archive.ehe_features", ""))]
    assert not hits, hits


def _record(files, label):
    from stif.config import APP_VERSION, HASH_VERSION
    return {"app_version": APP_VERSION, "hash_version": HASH_VERSION, "state": "CA", "data_versions": files,
            "weighting": {"enabled": True, "source": "census2020", "source_label": label}}


def test_a_new_record_hashes_as_the_old_one_did():
    from stif import data, reports, restore
    from stif.archive.ehe_features import CENSUS_LABEL, FINGERPRINTS
    from stif.config import POP_SOURCES
    now = data.data_versions()
    assert not set(FINGERPRINTS) & set(now)
    new = _record(now, POP_SOURCES["census2020"])
    old = _record({**now, **FINGERPRINTS}, CENSUS_LABEL)
    before = copy.deepcopy(new)
    assert reports.record_hash(new) == reports.record_hash(old)
    assert new == before                                                # the record itself is not changed
    assert restore.differences(old, new) == [] and restore.data_changed(old) == restore.data_changed(new) == []
    # a file that did change still moves the hash, and is still reported
    moved = {**now, "adjacency.parquet": "sha256:" + "0" * 64}
    assert reports.record_hash(_record(moved, POP_SOURCES["census2020"])) != reports.record_hash(old)
    assert restore.data_changed(_record(moved, "")) == ["adjacency.parquet"]


def test_records_from_other_stamps_are_hashed_as_they_stand():
    import hashlib
    import json
    from stif import data, reports
    for change in ({"hash_version": "9.9.9"}, {"data_versions": {"adjacency.parquet": "2026-11-19T15:21:00"}}):
        rec = {**_record(data.data_versions(), "x"), **change}
        core = {k: v for k, v in rec.items() if k != "hash_version"} | {"app_version": rec["hash_version"]}
        assert reports.record_hash(rec) == hashlib.sha256(json.dumps(core, sort_keys=True).encode()).hexdigest()[:12]


def test_the_fingerprints_are_those_of_the_files():
    from stif import data
    from stif.archive.ehe_features import FINGERPRINTS
    folder = ROOT / "data" / "ehe"
    if not folder.exists():
        pytest.skip("the two files are not in this data folder")
    for name, sha in FINGERPRINTS.items():
        assert data._sha256(folder / name) == sha.removeprefix("sha256:"), name


def test_forecasts_open_on_the_most_populous_counties():
    from stif import data
    from stif.tabs.forecast_tab import DEFAULT_COUNTIES, default_basket, largest
    names = data.county_names("CA")
    ca = {names[f] for f in default_basket("CA")}
    assert len(ca) == DEFAULT_COUNTIES == 10 and {"Los Angeles County", "San Diego County"} <= ca
    assert default_basket("CA") == frozenset(largest("CA", 10))
    assert len(default_basket("DE")) == 3                              # every county of a small state
