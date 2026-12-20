"""The release number and the configuration hash (D-56).

APP_VERSION is the release: one number in stif/config.py, pyproject.toml, uv.lock and the newest PROGRESS.md
heading. The hash uses the frozen stamp HASH_VERSION in its place, so a release does not move any hash: every
archived record still verifies, and the configuration the paper cites (3a9da21e9bdf) rehashes to itself.

# R: testthat::expect_identical(app_version, desc::desc_get_version()) and
#    expect_identical(substr(digest::digest(core_json, "sha256", serialize = FALSE), 1, 12), rec$config_hash)
"""
from __future__ import annotations

import json
import re
import tomllib

import pytest

from conftest import ROOT

CITED = "3a9da21e9bdf"          # STI_Index_v3.1.qmd: CA, paper regions, base 2010, imputation, CR2 (2026-11-25)


def _archived_records():
    from stif import config
    out = []
    for p in sorted(config.REPORTS_DIR.glob("*.json")):
        try:
            rec = json.loads(p.read_text())
        except (OSError, ValueError):
            continue
        if isinstance(rec, dict) and "config_hash" in rec and "app_version" in rec:
            out.append((p.name, rec))
    return out


def test_the_release_is_one_number_everywhere():
    from stif import config
    pyproject = tomllib.loads((ROOT / "pyproject.toml").read_text())["project"]["version"]
    lock = tomllib.loads((ROOT / "uv.lock").read_text())
    locked = next(p["version"] for p in lock["package"] if p["name"] == "shiny-hiv")
    headings = re.findall(r"^## v(\d+)\.(\d+)\.(\d+)", (ROOT / "docs" / "PROGRESS.md").read_text(), re.M)
    newest = ".".join(map(str, max(tuple(map(int, h)) for h in headings)))
    assert config.APP_VERSION == pyproject == locked == newest


def test_a_release_does_not_move_a_hash(monkeypatch):
    from stif import data, reports
    monkeypatch.setattr(data, "data_versions", lambda: {"atlas_county_panel.parquet": "2026-11-19T15:21:00"})
    base = {"report_type": "sti_index", "state": "DE", "index_base_year": 2019, "suppression_mode": "exclude"}
    monkeypatch.setattr(reports, "APP_VERSION", "1.5.4")
    a = reports.finalize_record(base)
    monkeypatch.setattr(reports, "APP_VERSION", "9.9.9")
    b = reports.finalize_record(base)
    assert a["app_version"] == "1.5.4" and b["app_version"] == "9.9.9"           # the record names the release
    from stif.config import HASH_VERSION
    assert a["hash_version"] == b["hash_version"] == HASH_VERSION
    assert a["config_hash"] == b["config_hash"]                                    # ... but the hash does not move
    assert reports.record_hash(a) == a["config_hash"] and reports.record_hash(b) == b["config_hash"]
    monkeypatch.setattr(reports, "HASH_VERSION", "2.0.0")
    assert reports.finalize_record(base)["config_hash"] != a["config_hash"]        # the stamp is in the hash
    old_style = {k: v for k, v in a.items() if k != "hash_version"}
    old_style["app_version"] = HASH_VERSION                                        # a pre-D-56 record
    assert reports.record_hash(old_style) == a["config_hash"]


def test_every_archived_record_still_verifies():
    from stif import reports
    recs = _archived_records()
    if not recs:
        pytest.skip("no archived report records in reports/")
    bad = [name for name, rec in recs if reports.record_hash(rec) != rec["config_hash"]]
    assert not bad, bad


def test_the_cited_configuration_still_verifies_and_d59_retires_its_hash(monkeypatch):
    """3a9da21e9bdf (STI_Index_v3.1) still verifies under its own stamp and its own data stamps. Since D-59 the same
    record re-finalized carries the 1.6.0 stamp and content fingerprints, so it gets a new hash: hashes cited before
    D-59 identify their archived reports, and a new run of the same settings is a new hash (stif/restore.py says when
    every setting matches)."""
    from stif import data, reports
    recs = [rec for name, rec in _archived_records() if rec["config_hash"] == CITED]
    if not recs:
        pytest.skip(f"the {CITED} report record is not in reports/")
    rec = recs[0]
    assert reports.record_hash(rec) == CITED
    core = {k: v for k, v in rec.items() if k not in ("pdf", "generated", "config_hash")}
    monkeypatch.setattr(data, "data_versions", lambda: rec["data_versions"])     # even with the old data stamps
    assert reports.finalize_record(core)["config_hash"] != CITED                  # the stamp alone retires it


def test_data_are_fingerprinted_by_content(tmp_path, monkeypatch):
    """D-59: "sha256:" of the bytes, unchanged by a new modification time (which is all a time zone could move); one
    changed byte changes it."""
    import hashlib
    import os
    from stif import data
    v = data.data_versions()
    assert v and all(x == "missing" or (x.startswith("sha256:") and len(x) == 71) for x in v.values())
    f = tmp_path / "x.parquet"
    f.write_bytes(b"abc")
    monkeypatch.setattr(data, "DATA_FILES", (f, tmp_path / "gone.parquet"))
    monkeypatch.setattr(data, "STORE", data.data_access.DataStore(tmp_path, "shiny-hiv", "v1", environ={}))  # local files
    a = data.data_versions()
    assert a == {"x.parquet": "sha256:" + hashlib.sha256(b"abc").hexdigest(), "gone.parquet": "missing"}
    os.utime(f, (1, 1))                                                          # touched: new mtime, same bytes
    assert data.data_versions() == a
    f.write_bytes(b"abd")
    assert data.data_versions()["x.parquet"] != a["x.parquet"]


def test_zenodo_metadata_names_only_the_author():
    """Zenodo reads .zenodo.json from the release tag. Title, abstract and licence are left out on purpose: they then come
    from the GitHub release and the repository.
    # R: jsonlite::fromJSON(".zenodo.json")"""
    meta = json.loads((ROOT / ".zenodo.json").read_text())
    assert [c["name"] for c in meta["creators"]] == ["Meyer, Seth"]
    assert set(meta) == {"upload_type", "creators"} and meta["upload_type"] == "software"
