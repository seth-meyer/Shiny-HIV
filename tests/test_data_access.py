"""data_access: settings, local reads identical to pandas, the remote type conversion, and one DuckDB connection per
Shiny session (closed when the session ends, never shared between sessions or threads' sessions).

Remote reads against the real release are checked file by file by `scripts/data_release.py verify`; the last test here
repeats a small version of that when DATA_TEST_BASE_URL is set. This file is identical in Shiny-TDA and
Shiny-HIV-Econometrics.

# R: testthat::test_that("local reads equal arrow::read_parquet", ...) and friends.
"""
from __future__ import annotations

import importlib.util
import json
import os
import sys
import threading
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
_MOD = next(p for p in (ROOT / "app" / "data_access.py", ROOT / "stif" / "data_access.py") if p.exists())
_spec = importlib.util.spec_from_file_location("_test_data_access", _MOD)
da = importlib.util.module_from_spec(_spec)
sys.modules[_spec.name] = da
_spec.loader.exec_module(da)


def _frame() -> pd.DataFrame:
    """Every awkward case the release has: a categorical, an all-null column, names that differ only in case, int16."""
    return pd.DataFrame({
        "fips": ["01001", "01003", "01005"],
        "status": pd.Categorical(["zero", "positive", "zero"], categories=["positive", "zero", "suppressed"]),
        "empty": [None, None, None],
        "A_ml": [1.0, 2.0, 3.0],
        "a_ml": [4.0, 5.0, 6.0],
        "year": pd.Series([2019, 2020, 2021], dtype="int16"),
    })


@pytest.fixture
def folder(tmp_path):
    (tmp_path / "sub").mkdir()
    _frame().to_parquet(tmp_path / "sub" / "t_a.parquet")
    _frame().to_parquet(tmp_path / "sub" / "t_b.parquet")
    (tmp_path / "sub" / "x.json").write_text(json.dumps({"k": [1, 2]}))
    (tmp_path / "ref.csv").write_text("fips,type\n01001,county\n")
    return tmp_path


# ---- settings ---------------------------------------------------------------------------------------------------------
@pytest.mark.parametrize("env, msg", [
    ({"DATA_MODE": "cloud"}, "DATA_MODE"),
    ({"DATA_MODE": "remote"}, "DATA_BASE_URL"),
    ({"DATA_MODE": "remote", "DATA_BASE_URL": "http://data.example.org"}, "https"),
    ({"DATA_MODE": "remote", "DATA_BASE_URL": "https://key:secret@data.example.org"}, "credentials"),
    ({"DATA_MODE": "remote", "DATA_BASE_URL": "https://data.example.org", "DATA_RELEASE": "v1/../x"}, "release"),
])
def test_bad_settings_are_refused(tmp_path, env, msg):
    with pytest.raises(da.DataAccessError, match=msg):
        da.DataStore(tmp_path, "ds", "v1.0.0", environ=env)


def test_defaults_are_local_and_pinned(tmp_path):
    s = da.DataStore(tmp_path, "ds", "v1.0.0", environ={})
    assert (s.mode, s.release, s.remote) == ("local", "v1.0.0", False)
    r = da.DataStore(tmp_path, "ds", "v1.0.0", environ={"DATA_MODE": "remote", "DATA_BASE_URL": "https://d.example.org/"})
    assert r.url(tmp_path / "sub" / "t a.parquet") == "https://d.example.org/ds/v1.0.0/sub/t%20a.parquet"
    assert "sethm" not in json.dumps(s.describe()) and s.describe()["release"] == "local"   # no machine path in records


def test_paths_outside_the_data_folder_are_refused(tmp_path):
    s = da.DataStore(tmp_path / "data", "ds", "v1", environ={})
    with pytest.raises(da.DataAccessError):
        s.rel(tmp_path / "elsewhere.parquet")
    with pytest.raises(da.DataAccessError):
        s.rel("../up.parquet")


# ---- local mode is the old code path ----------------------------------------------------------------------------------
def test_local_reads_equal_pandas(folder):
    s = da.DataStore(folder, "ds", "v1", environ={"DATA_MODE": "local"})
    f = folder / "sub" / "t_a.parquet"
    pd.testing.assert_frame_equal(s.read_parquet(f), pd.read_parquet(f), check_exact=True)
    pd.testing.assert_frame_equal(s.read_parquet(f, columns=["fips", "a_ml"]), pd.read_parquet(f, columns=["fips", "a_ml"]))
    assert s.exists(f) and not s.exists(folder / "sub" / "nope.parquet")
    assert [p.name for p in s.glob(folder / "sub", "t_*.parquet")] == ["t_a.parquet", "t_b.parquet"]
    assert s.read_json(folder / "sub" / "x.json") == {"k": [1, 2]}
    assert s.read_text(folder / "ref.csv") == (folder / "ref.csv").read_text()
    import hashlib
    assert s.sha256(f) == hashlib.sha256(f.read_bytes()).hexdigest() and s.md5(f) == hashlib.md5(f.read_bytes()).hexdigest()
    assert s.size(f) == f.stat().st_size and s.sha256(folder / "missing") is None


def test_data_dir_override_keeps_code_paths(folder, tmp_path_factory):
    code_root = tmp_path_factory.mktemp("code") / "data"
    s = da.DataStore(code_root, "ds", "v1", environ={"DATA_DIR": str(folder)})
    f = code_root / "sub" / "t_a.parquet"                       # the path the app builds ...
    assert s.exists(f)                                          # ... resolves in the override folder
    assert [p.parent for p in s.glob(code_root / "sub", "*.parquet")] == [code_root / "sub"] * 2


# ---- remote conversion (offline: what DuckDB hands back, cast to the file's own schema) ------------------------------
def test_remote_conversion_restores_the_stored_schema(folder):
    import pyarrow as pa
    import pyarrow.parquet as pq
    f = folder / "sub" / "t_a.parquet"
    stored = pq.read_schema(f)
    no_dict = [n for n in stored.names if not pa.types.is_dictionary(stored.field(n).type)]
    # DuckDB returns an all-null column as int32 and strings as plain strings
    duck = pa.table({n: (pa.nulls(3, pa.int32()) if n == "empty" else pq.read_table(f, columns=[n]).column(0))
                     for n in no_dict})
    got = da._arrow_to_pandas(duck, stored)
    pd.testing.assert_frame_equal(got, pd.read_parquet(f, columns=no_dict), check_exact=True)
    assert got["empty"].isna().all() and got["empty"].dtype == object


# ---- one connection per session ------------------------------------------------------------------------------------
class _Con:
    closed = False

    def close(self):
        self.closed = True


class _Session:
    """Just enough of shiny.Session for session_context(): a namespace, root_scope() and on_ended()."""
    def __init__(self):
        from shiny.module import ResolvedId
        self.ns = ResolvedId("")
        self.ended = []

    def root_scope(self):
        return self

    def on_ended(self, fn):
        self.ended.append(fn)

    def end(self):
        for fn in self.ended:
            fn()


def test_one_connection_per_session_closed_at_end(monkeypatch, tmp_path):
    from shiny.session import session_context
    monkeypatch.setattr(da, "_connect", _Con)
    s = da.DataStore(tmp_path, "ds", "v1", environ={"DATA_MODE": "remote", "DATA_BASE_URL": "https://d.example.org"})
    a, b = _Session(), _Session()
    with session_context(a):
        ca = s._connection()
        assert s._connection() is ca                            # reused within the session
    with session_context(b):
        cb = s._connection()
    assert cb is not ca                                         # never shared between sessions
    outside = s._connection()
    assert outside is not ca and outside is not cb and s._connection() is outside   # process-level, outside sessions
    a.end()
    assert ca.closed and not cb.closed and len(s._session_cons) == 1
    b.end()
    assert cb.closed and not s._session_cons


def test_concurrent_sessions_in_threads_get_their_own_connections(monkeypatch, tmp_path):
    from shiny.session import session_context
    monkeypatch.setattr(da, "_connect", _Con)
    s = da.DataStore(tmp_path, "ds", "v1", environ={"DATA_MODE": "remote", "DATA_BASE_URL": "https://d.example.org"})
    sessions = [_Session() for _ in range(8)]
    got = [None] * len(sessions)

    def work(i):
        with session_context(sessions[i]):
            got[i] = {id(s._connection()) for _ in range(20)}

    threads = [threading.Thread(target=work, args=(i,)) for i in range(len(sessions))]
    [t.start() for t in threads]
    [t.join() for t in threads]
    assert all(len(g) == 1 for g in got) and len(set().union(*got)) == len(sessions)
    [x.end() for x in sessions]
    assert not s._session_cons


# ---- the real release (optional) ------------------------------------------------------------------------------------
@pytest.mark.skipif(not os.environ.get("DATA_TEST_BASE_URL"), reason="set DATA_TEST_BASE_URL to read the public release")
def test_release_reads_equal_local_reads():
    spec = json.loads((ROOT / "data_release.json").read_text())
    root = ROOT / spec["data_dir"]
    env = {"DATA_MODE": "remote", "DATA_BASE_URL": os.environ["DATA_TEST_BASE_URL"]}
    release = os.environ.get("DATA_TEST_RELEASE", "v1.0.0")
    remote = da.DataStore(root, spec["dataset"], release, environ=env | {"DATA_RELEASE": release})
    local = da.DataStore(root, spec["dataset"], release, environ={})
    files = sorted(remote.manifest()["files"])
    for rel in files[:: max(1, len(files) // 25)]:              # a spread of about 25 files
        if not local.exists(root / rel):
            continue
        if rel.endswith(".parquet"):
            pd.testing.assert_frame_equal(local.read_parquet(root / rel), remote.read_parquet(root / rel), check_exact=True)
        else:
            assert local.read_bytes(root / rel) == remote.read_bytes(root / rel)
    remote.close()
