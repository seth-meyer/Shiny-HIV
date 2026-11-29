"""Data access: one interface over the local data folder and a versioned, read-only remote data release.

Local mode (the default) reads the project's own data folder exactly as before: pandas.read_parquet for Parquet and
plain file reads for everything else, nothing over the network. Remote mode reads the same relative paths from an
immutable data release in object storage (Cloudflare R2 behind a public HTTPS domain) with DuckDB's httpfs extension:
a Parquet read fetches the footer and only the column chunks it needs (HTTP range requests), and the release's
manifest.json is the file index, so exists() and glob() never list the bucket. No credential is involved anywhere:
the release is public and read-only, and uploads (scripts/data_release.py) use the publisher's own Cloudflare login.

Environment (read once, when a DataStore is created):
  DATA_MODE      "local" (default) or "remote"
  DATA_BASE_URL  remote: the public data origin, e.g. https://data.example.org (https, no credentials)
  DATA_RELEASE   remote: the release to read; default = the release this version of the app pins
  DATA_DIR       local: a folder with the same layout as the project's data folder (default: the project's own)
  DUCKDB_EXTENSION_DIRECTORY  remote, optional: where DuckDB keeps httpfs (default ~/.duckdb, else a temp folder)

Remote Parquet reads come back as the same pandas objects a local read gives: DuckDB returns Arrow, which is cast to
the file's own Arrow schema (stored in its footer by pyarrow) before pandas converts it, so dtypes, all-null columns,
categoricals and the pandas index match pandas.read_parquet on the local copy (scripts/data_release.py verify checks
every file). Whole-file reads (CSV, JSON, GeoJSON) are checked against the manifest's SHA-256.

Connections: one DuckDB connection per Shiny session, opened on the session's first remote read and closed when the
session ends; reads outside a session (app start-up, scripts, tests) share one process-level connection. Every query
runs on its own cursor, so a session's background task never shares a cursor with its reactive code. Local mode never
imports DuckDB.

This file is identical in Shiny-TDA (app/data_access.py) and Shiny-HIV-Econometrics (stif/data_access.py); keep the
two copies in step (each app only instantiates DataStore with its own folder, dataset name and pinned release).

# R: the same switch in R would be Sys.getenv("DATA_MODE") choosing between arrow::read_parquet(local_path) and
#    DBI::dbGetQuery(duckdb_con, "SELECT ... FROM read_parquet(?)", params = list(url)) after INSTALL/LOAD httpfs.
"""
from __future__ import annotations

import base64
import contextlib
import fnmatch
import hashlib
import io
import json
import os
import posixpath
import tempfile
import threading
from dataclasses import dataclass
from pathlib import Path, PurePosixPath
from typing import Any, Iterable, Iterator, Mapping
from urllib.parse import quote, urlsplit

import pandas as pd

MODES = ("local", "remote")
MANIFEST = "manifest.json"
MANIFEST_SCHEMA = 1


class DataAccessError(RuntimeError):
    """The data layer is misconfigured, or a file is not part of the data release."""


# ---------------------------------------------------------------------------------------------------------------------
# Settings
# ---------------------------------------------------------------------------------------------------------------------
@dataclass(frozen=True)
class Settings:
    """Where data comes from. Built from the environment once per DataStore.
    # R: list(mode = Sys.getenv("DATA_MODE", "local"), base_url = Sys.getenv("DATA_BASE_URL"), ...)"""
    mode: str
    release: str
    base_url: str | None
    local_root: Path

    @classmethod
    def from_env(cls, code_root: Path, default_release: str, environ: Mapping[str, str] | None = None) -> "Settings":
        env = os.environ if environ is None else environ
        mode = (env.get("DATA_MODE") or "local").strip().lower()
        if mode not in MODES:
            raise DataAccessError(f"DATA_MODE must be one of {MODES}, not {mode!r}")
        base = (env.get("DATA_BASE_URL") or "").strip().rstrip("/") or None
        if mode == "remote":
            if not base:
                raise DataAccessError("DATA_MODE=remote needs DATA_BASE_URL (the public data origin, https://...)")
            parts = urlsplit(base)
            local_test = parts.scheme == "http" and parts.hostname in ("localhost", "127.0.0.1")
            if parts.scheme != "https" and not local_test:
                raise DataAccessError(f"DATA_BASE_URL must use https: {base}")
            if parts.username or parts.password or parts.query or parts.fragment:
                raise DataAccessError("DATA_BASE_URL must be a plain origin/path: no credentials, query or fragment")
        release = (env.get("DATA_RELEASE") or default_release).strip()
        if not release or "/" in release or release in (".", ".."):
            raise DataAccessError(f"DATA_RELEASE is not a release name: {release!r}")
        root = Path(os.path.abspath(os.path.expanduser(env["DATA_DIR"]))) if env.get("DATA_DIR") else code_root
        return cls(mode=mode, release=release, base_url=base, local_root=root)


# ---------------------------------------------------------------------------------------------------------------------
# The store
# ---------------------------------------------------------------------------------------------------------------------
class DataStore:
    """Read the app's data files by the paths the code already builds (under `code_root`), locally or remotely.

    Paths passed in are absolute paths under code_root (what the app's config builds) or paths relative to it; the
    store maps them to the same relative path in the local folder or in the remote release
    <DATA_BASE_URL>/<dataset>/<release>/<relative path>.
    # R: an environment holding the mode, a memoised manifest and one duckdb connection per Shiny session."""

    def __init__(self, code_root: Path | str, dataset: str, default_release: str,
                 environ: Mapping[str, str] | None = None):
        self.code_root = Path(os.path.abspath(code_root))
        self.dataset = dataset
        self.default_release = default_release
        self.settings = Settings.from_env(self.code_root, default_release, environ)
        self._lock = threading.RLock()
        self._manifest: dict | None = None
        self._manifest_sha256: str | None = None
        self._schemas: dict[str, Any] = {}
        self._process_con = None
        self._session_cons: dict[int, tuple[Any, Any]] = {}

    # ---- identity ---------------------------------------------------------------------------------------------------
    @property
    def mode(self) -> str:
        return self.settings.mode

    @property
    def remote(self) -> bool:
        return self.settings.mode == "remote"

    @property
    def release(self) -> str:
        return self.settings.release

    def describe(self) -> dict[str, Any]:
        """What the app is reading, for the screen and for report records (the data release identifier).
        # R: list(mode = ..., dataset = ..., release = ..., source = ...)"""
        out = {"mode": self.mode, "dataset": self.dataset}
        if self.remote:
            m = self.manifest()
            out.update(release=self.release, source=f"{self.settings.base_url}/{self.dataset}/{self.release}/",
                       manifest_sha256=self._manifest_sha256, release_created=m.get("created"))
        else:                                   # no machine path: records travel, and the path names the user's home
            out.update(release="local", source="local data folder" + (" (DATA_DIR)" if self.settings.local_root
                                                                      != self.code_root else ""))
        return out

    def label(self) -> str:
        """One line for the screen: 'data release tda-ehe v1.0.0 (remote)' or 'local data folder'."""
        return f"data release {self.dataset} {self.release}" if self.remote else "local data folder"

    # ---- paths ------------------------------------------------------------------------------------------------------
    def rel(self, path: Path | str) -> str:
        """The release-relative POSIX path of `path` (absolute under code_root, or already relative)."""
        p = Path(path)
        if p.is_absolute():
            try:
                p = Path(os.path.abspath(p)).relative_to(self.code_root)
            except ValueError:
                raise DataAccessError(f"{path} is not under the data folder {self.code_root}") from None
        rel = PurePosixPath(p.as_posix())
        if rel.is_absolute() or ".." in rel.parts:
            raise DataAccessError(f"not a data path: {path}")
        return "." if str(rel) in ("", ".") else str(rel)

    def local_path(self, path: Path | str) -> Path:
        return self.settings.local_root / self.rel(path)

    def url(self, path: Path | str) -> str:
        """The public URL of a file in the remote release (remote mode only)."""
        if not self.remote:
            raise DataAccessError("url() is only defined in remote mode")
        return self._url(self.rel(path))

    def _url(self, rel: str) -> str:
        return f"{self.settings.base_url}/{quote(self.dataset)}/{quote(self.release)}/{quote(rel)}"

    # ---- manifest (remote file index) ------------------------------------------------------------------------------
    def manifest(self) -> dict:
        """The release's manifest.json (remote mode), fetched once per process and checked against this store."""
        if not self.remote:
            raise DataAccessError("manifest() is only defined in remote mode")
        with self._lock:
            if self._manifest is None:
                raw = self._fetch_blob(self._url(MANIFEST))
                m = json.loads(raw.decode("utf-8"))
                if m.get("manifest_schema") != MANIFEST_SCHEMA:
                    raise DataAccessError(f"unsupported manifest schema {m.get('manifest_schema')!r}")
                if m.get("dataset") != self.dataset or m.get("release") != self.release:
                    raise DataAccessError(f"manifest is for {m.get('dataset')} {m.get('release')}, expected "
                                          f"{self.dataset} {self.release}")
                self._manifest, self._manifest_sha256 = m, hashlib.sha256(raw).hexdigest()
            return self._manifest

    def _entry(self, rel: str) -> dict:
        entry = self.manifest()["files"].get(rel)
        if entry is None:
            raise DataAccessError(f"{rel} is not in data release {self.dataset} {self.release}")
        return entry

    # ---- existence and listing --------------------------------------------------------------------------------------
    def exists(self, path: Path | str) -> bool:
        """Path.exists() for a data file, locally or in the release."""
        if not self.remote:
            return self.local_path(path).exists()
        return self.rel(path) in self.manifest()["files"]

    def glob(self, directory: Path | str, pattern: str) -> list[Path]:
        """Files in `directory` whose name matches `pattern` (one folder, no recursion), sorted, as paths under
        code_root that can be passed back to the read_* methods.
        # R: sort(list.files(directory, pattern = glob2rx(pattern), full.names = TRUE))"""
        if "/" in pattern or "**" in pattern:
            raise DataAccessError("glob() matches file names inside one folder; the pattern cannot contain '/'")
        d = self.rel(directory)
        if not self.remote:
            names = [p.name for p in (self.settings.local_root / d).glob(pattern) if p.is_file()]
        else:
            want = "" if d == "." else d
            names = [posixpath.basename(r) for r in self.manifest()["files"]
                     if posixpath.dirname(r) == want and fnmatch.fnmatchcase(posixpath.basename(r), pattern)]
        base = self.code_root if d == "." else self.code_root / d
        return sorted(base / n for n in names)

    # ---- reads ------------------------------------------------------------------------------------------------------
    def read_parquet(self, path: Path | str, columns: Iterable[str] | None = None) -> pd.DataFrame:
        """pandas.read_parquet(path, columns=columns), from the local folder or, remotely, through DuckDB.
        # R: arrow::read_parquet(path, col_select = columns)"""
        cols = None if columns is None else list(columns)
        if not self.remote:
            return pd.read_parquet(self.local_path(path), columns=cols)
        rel = self.rel(path)
        self._entry(rel)
        url = self._url(rel)
        schema = self._arrow_schema(url)
        # A pandas categorical is stored as an Arrow dictionary whose category order DuckDB cannot carry through (it
        # returns plain strings), and that order drives codes, sorting and groupby order. Such files are fetched whole
        # through httpfs (read_blob, SHA-256 checked against the manifest) and decoded by pandas itself, exactly as a
        # local read; the apps read these files in full anyway.
        if schema is not None and any(pa_is_dictionary(f.type) for f in schema
                                      if cols is None or f.name in cols):
            return pd.read_parquet(io.BytesIO(self.read_bytes(rel)), columns=cols)
        if cols is not None and schema is not None:
            cols = cols + [c for c in _pandas_index_columns(schema) if c not in cols]
        # DuckDB matches identifiers case-insensitively, so a file with names that differ only in case (A_ml, a_ml)
        # would come back renamed (a_ml_1) and a named selection could pick the wrong one. For such files read every
        # column (DuckDB keeps file order), restore the stored names by position and select by exact name in Arrow;
        # every other file gets DuckDB's projection pushdown (only the requested column chunks are fetched).
        names = schema.names if schema is not None else None
        collide = names is not None and len({n.lower() for n in names}) != len(names)
        positional = cols is None or collide
        select = "*" if positional else ", ".join(_ident(c) for c in cols)
        with self._cursor() as cur:                       # relation API: Arrow without an extra copy of the rows
            table = cur.sql(f"SELECT {select} FROM read_parquet($url)", params={"url": url}).to_arrow_table()
        if positional and names is not None:
            if table.num_columns != len(names):
                raise DataAccessError(f"{rel}: DuckDB returned {table.num_columns} columns, the file has {len(names)}")
            table = table.rename_columns(names)
            if cols is not None:
                table = table.select(cols)
        elif not positional:
            table = table.rename_columns(cols)
        return _arrow_to_pandas(table, schema)

    def read_bytes(self, path: Path | str) -> bytes:
        """The file's bytes; remote reads are checked against the manifest's SHA-256."""
        if not self.remote:
            return self.local_path(path).read_bytes()
        rel = self.rel(path)
        want = self._entry(rel)["sha256"]
        data = self._fetch_blob(self._url(rel))
        got = hashlib.sha256(data).hexdigest()
        if got != want:
            raise DataAccessError(f"{rel}: SHA-256 {got} does not match the release manifest ({want})")
        return data

    def read_text(self, path: Path | str, encoding: str | None = None) -> str:
        """Path.read_text(): the same decoding and newline handling for local and remote files."""
        if not self.remote:
            return self.local_path(path).read_text(encoding=encoding)
        with io.TextIOWrapper(io.BytesIO(self.read_bytes(path)), encoding=encoding) as fh:
            return fh.read()

    def read_json(self, path: Path | str) -> Any:
        """json.loads(Path.read_text())."""
        return json.loads(self.read_text(path))

    def sha256(self, path: Path | str) -> str | None:
        """SHA-256 of the file's bytes (local: computed; remote: from the manifest), or None if absent."""
        if not self.remote:
            p = self.local_path(path)
            if not p.exists():
                return None
            h = hashlib.sha256()
            with open(p, "rb") as fh:
                for chunk in iter(lambda: fh.read(1 << 20), b""):
                    h.update(chunk)
            return h.hexdigest()
        entry = self.manifest()["files"].get(self.rel(path))
        return None if entry is None else entry["sha256"]

    def md5(self, path: Path | str) -> str | None:
        """MD5 of the file's bytes (local: computed; remote: from the manifest), or None if absent."""
        if not self.remote:
            p = self.local_path(path)
            return hashlib.md5(p.read_bytes()).hexdigest() if p.exists() else None
        entry = self.manifest()["files"].get(self.rel(path))
        return None if entry is None else entry["md5"]

    def size(self, path: Path | str) -> int:
        """Size in bytes (Path.stat().st_size)."""
        return self.local_path(path).stat().st_size if not self.remote else int(self._entry(self.rel(path))["bytes"])

    # ---- DuckDB plumbing (remote mode only) ------------------------------------------------------------------------
    def _arrow_schema(self, url: str):
        """The Arrow schema pyarrow stored in the file's footer (ARROW:schema), or None; cached per URL."""
        with self._lock:
            if url in self._schemas:
                return self._schemas[url]
        import pyarrow as pa
        with self._cursor() as cur:
            kv = dict(cur.execute("SELECT key, value FROM parquet_kv_metadata(?)", [url]).fetchall())
        raw = kv.get(b"ARROW:schema")
        schema = None
        if raw is not None:
            schema = pa.ipc.read_schema(pa.py_buffer(base64.b64decode(raw)))
            if b"pandas" in kv and b"pandas" not in (schema.metadata or {}):
                schema = schema.with_metadata({**(schema.metadata or {}), b"pandas": kv[b"pandas"]})
        with self._lock:
            self._schemas[url] = schema
        return schema

    def _fetch_blob(self, url: str) -> bytes:
        with self._cursor() as cur:
            row = cur.execute("SELECT content FROM read_blob(?)", [url]).fetchone()
        if row is None:
            raise DataAccessError(f"nothing at {url}")
        return bytes(row[0])

    @contextlib.contextmanager
    def _cursor(self) -> Iterator[Any]:
        con = self._connection()
        with self._lock:
            cur = con.cursor()
        try:
            yield cur
        finally:
            cur.close()

    def _connection(self):
        """This Shiny session's DuckDB connection (opened on first use, closed when the session ends), or the
        process-level connection outside a session."""
        session = _current_root_session()
        with self._lock:
            if session is None:
                if self._process_con is None:
                    self._process_con = _connect()
                return self._process_con
            key = id(session)
            hit = self._session_cons.get(key)
            if hit is not None and hit[0] is session:
                return hit[1]
            con = _connect()
            self._session_cons[key] = (session, con)
        session.on_ended(lambda: self._close_session(key))
        return con

    def _close_session(self, key: int) -> None:
        with self._lock:
            hit = self._session_cons.pop(key, None)
        if hit is not None:
            with contextlib.suppress(Exception):
                hit[1].close()

    def close(self) -> None:
        """Close every connection (tests and scripts; the app relies on session end)."""
        with self._lock:
            cons = [c for _, c in self._session_cons.values()] + ([self._process_con] if self._process_con else [])
            self._session_cons.clear()
            self._process_con = None
        for c in cons:
            with contextlib.suppress(Exception):
                c.close()


# ---------------------------------------------------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------------------------------------------------
def _current_root_session():
    """The running Shiny session (the root session, also inside modules), or None outside one."""
    try:
        from shiny.session import get_current_session
    except ImportError:
        return None
    s = get_current_session()
    if s is None:
        return None
    root = getattr(s, "root_scope", None)
    return root() if callable(root) else s


def _connect():
    """A new in-memory DuckDB with httpfs loaded once (installed on first use if needed)."""
    import duckdb
    ext_dir = os.environ.get("DUCKDB_EXTENSION_DIRECTORY")
    con = duckdb.connect(database=":memory:", config={"extension_directory": ext_dir} if ext_dir else {})
    try:
        con.execute("LOAD httpfs")
    except duckdb.Error:
        try:
            con.execute("INSTALL httpfs")
        except duckdb.Error:                                # e.g. a read-only home directory: use a temp folder
            fallback = os.path.join(tempfile.gettempdir(), "duckdb_extensions")
            os.makedirs(fallback, exist_ok=True)
            con.execute(f"SET extension_directory = '{fallback}'")
            con.execute("INSTALL httpfs")
        con.execute("LOAD httpfs")
    with contextlib.suppress(duckdb.Error):              # releases are immutable, so file metadata can be cached
        con.execute("SET enable_http_metadata_cache = true")
    return con


def pa_is_dictionary(t) -> bool:
    import pyarrow as pa
    return pa.types.is_dictionary(t)


def _ident(name: str) -> str:
    return '"' + str(name).replace('"', '""') + '"'


def _pandas_index_columns(schema) -> list[str]:
    """Stored index columns that pyarrow adds to a column-subset read (use_pandas_metadata)."""
    meta = (schema.metadata or {}).get(b"pandas")
    if not meta:
        return []
    names = json.loads(meta).get("index_columns", [])
    return [n for n in names if isinstance(n, str) and schema.get_field_index(n) >= 0]


def _arrow_to_pandas(table, schema) -> pd.DataFrame:
    """Cast DuckDB's Arrow result to the file's stored Arrow schema, then convert the way pandas.read_parquet does."""
    import pyarrow as pa
    if schema is not None:
        fields, arrays = [], []
        for name, col in zip(table.column_names, table.columns):
            i = schema.get_field_index(name)
            if i < 0:
                fields.append(table.schema.field(name))
                arrays.append(col)
                continue
            f = schema.field(i)
            if pa.types.is_null(f.type):
                arrays.append(pa.nulls(len(col), pa.null()))
            elif col.type != f.type:
                arrays.append(col.cast(f.type))
            else:
                arrays.append(col)
            fields.append(f)
        table = pa.Table.from_arrays(arrays, schema=pa.schema(fields, metadata=schema.metadata))
    import warnings
    with warnings.catch_warnings():                        # as pandas.read_parquet does around the same call
        warnings.filterwarnings("ignore", "make_block is deprecated")
        try:                                               # pandas' own converter (what read_parquet calls)
            from pandas.io._util import arrow_table_to_pandas
            df = arrow_table_to_pandas(table)
        except ImportError:
            df = table.to_pandas()
    attrs = (table.schema.metadata or {}).get(b"PANDAS_ATTRS")
    if attrs is not None:
        df.attrs = json.loads(attrs)
    return df
