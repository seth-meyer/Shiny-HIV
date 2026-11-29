"""Build, publish and verify an immutable data release of this app's data files in Cloudflare R2.

    uv run python scripts/data_release.py build   --release v1.0.0     # manifest -> dist/data-release/<dataset>/<release>/
    uv run python scripts/data_release.py publish --release v1.0.0     # upload files, then the manifest (needs `cf auth login`)
    uv run python scripts/data_release.py verify  --release v1.0.0 --base-url https://<public data origin>
    uv run python scripts/data_release.py fetch   --release v1.0.0 --base-url https://<public data origin>   # fresh clone

The release is described by data_release.json at the project root (dataset name, which files, groups, sources,
licence, files held back and why). `build` writes manifest.json: for every file its bytes, SHA-256 and MD5, and for
Parquet its rows, row groups, compression, writer and schema; for CSV/GeoJSON/JSON a row or feature count.

`publish` uploads <bucket>/<dataset>/<release>/<path> for every file and then the manifest, last, so a release without
a manifest is unfinished and no app reads it. It never overwrites: an object already at a key must have the same MD5
(an interrupted upload resumed), a published manifest ends the run, and a new release always gets a new name. Uploads
use the publisher's own `cf` login; the apps need no credential at all (public read-only access).

`verify` reads every file through the app's own data layer twice, from the local folder and from the public release,
and requires identical results: pandas.testing.assert_frame_equal(check_exact=True) for Parquet (all columns, plus
any column subsets listed in the spec) and identical bytes for everything else; it also checks that exists() and
glob() agree for every folder.

This file is identical in Shiny-TDA and Shiny-HIV-Econometrics (each reads its own data_release.json).

# R: no R equivalent is needed; the same release can be read from R with arrow::read_parquet(url) or duckdb.
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf_futures
import datetime as dt
import fnmatch
import hashlib
import importlib.util
import json
import mimetypes
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = ROOT / "data_release.json"
DIST = ROOT / "dist" / "data-release"
MEDIA = {".parquet": "application/vnd.apache.parquet", ".geojson": "application/geo+json",
         ".json": "application/json", ".csv": "text/csv"}


# ---------------------------------------------------------------------------------------------------------------------
# Spec and data layer
# ---------------------------------------------------------------------------------------------------------------------
def load_spec() -> dict:
    spec = json.loads(SPEC.read_text())
    for k in ("dataset", "data_dir", "data_access_module", "include", "title", "description", "license", "sources"):
        if k not in spec:
            raise SystemExit(f"data_release.json lacks {k!r}")
    return spec


def data_access(spec: dict):
    """Import the app's own data_access.py by path (it is app/data_access.py or stif/data_access.py)."""
    path = ROOT / spec["data_access_module"]
    mod_spec = importlib.util.spec_from_file_location("_release_data_access", path)
    mod = importlib.util.module_from_spec(mod_spec)
    sys.modules[mod_spec.name] = mod
    mod_spec.loader.exec_module(mod)
    return mod


def data_root(spec: dict) -> Path:
    return ROOT / spec["data_dir"]


def select_files(spec: dict) -> tuple[list[str], list[dict]]:
    """Release-relative paths of every included file (sorted), and the held-back files found on disk."""
    root = data_root(spec)
    found: set[str] = set()
    for pattern in spec["include"]:
        found.update(p.relative_to(root).as_posix() for p in root.glob(pattern) if p.is_file())
    excluded = [p for p in found if any(fnmatch.fnmatchcase(p, x) for x in spec.get("exclude", []))]
    held = {h["path"]: h for h in spec.get("hold", [])}
    files = sorted(p for p in found if p not in excluded and p not in held)
    never = [p for p in files if any(fnmatch.fnmatchcase(p, x) for x in spec.get("never_publish", []))]
    if never:
        raise SystemExit(f"refusing: never_publish files matched the include list: {never}")
    held_found = [h for p, h in held.items() if (root / p).exists()]
    return files, held_found


def group_of(spec: dict, rel: str) -> str | None:
    for g in spec.get("groups", []):
        if any(fnmatch.fnmatchcase(rel, pat) for pat in g["patterns"]):
            return g["name"]
    return None


# ---------------------------------------------------------------------------------------------------------------------
# build
# ---------------------------------------------------------------------------------------------------------------------
def file_hashes(path: Path) -> tuple[str, str]:
    sha, md5 = hashlib.sha256(), hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            sha.update(chunk)
            md5.update(chunk)
    return sha.hexdigest(), md5.hexdigest()


def describe_file(path: Path) -> dict:
    """Format-specific facts: Parquet metadata (no data read) or a row/feature count."""
    ext = path.suffix.lower()
    if ext == ".parquet":
        import pyarrow.parquet as pq
        pf = pq.ParquetFile(path)
        md = pf.metadata
        codecs = sorted({md.row_group(i).column(j).compression for i in range(md.num_row_groups)
                         for j in range(md.num_columns)})
        arrow = pf.schema_arrow
        return {"format": "parquet", "rows": md.num_rows, "row_groups": md.num_row_groups, "compression": codecs,
                "created_by": md.created_by,
                "columns": [{"name": f.name, "type": str(f.type)} for f in arrow]}
    if ext == ".csv":
        import pandas as pd
        df = pd.read_csv(path, dtype=str)
        return {"format": "csv", "rows": len(df), "columns": [{"name": c, "type": "string"} for c in df.columns]}
    if ext in (".geojson", ".json"):
        obj = json.loads(path.read_text())
        if isinstance(obj, dict) and obj.get("type") == "FeatureCollection":
            props = sorted({k for f in obj["features"] for k in (f.get("properties") or {})})
            return {"format": "geojson", "rows": len(obj["features"]), "properties": props}
        return {"format": "json", "top_level_keys": sorted(obj) if isinstance(obj, dict) else None}
    return {"format": ext.lstrip(".") or "binary"}


def git_commit() -> dict:
    """The code commit the manifest was built from, and whether tracked files had uncommitted changes."""
    try:
        out = subprocess.run(["git", "-C", str(ROOT), "rev-parse", "HEAD"], capture_output=True, text=True, check=True)
        dirty = subprocess.run(["git", "-C", str(ROOT), "status", "--porcelain", "--untracked-files=no"],
                               capture_output=True, text=True, check=True).stdout.strip()
        return {"commit": out.stdout.strip(), "uncommitted_changes": bool(dirty)}
    except (OSError, subprocess.CalledProcessError):
        return {"commit": None, "uncommitted_changes": None}


def project_version() -> str | None:
    try:
        import tomllib
        return tomllib.loads((ROOT / "pyproject.toml").read_text())["project"]["version"]
    except Exception:
        return None


def build(spec: dict, release: str) -> Path:
    root = data_root(spec)
    files, held = select_files(spec)
    if not files:
        raise SystemExit("no files matched data_release.json include patterns")
    entries, groups = {}, {}
    for i, rel in enumerate(files, 1):
        p = root / rel
        sha, md5 = file_hashes(p)
        e = {"bytes": p.stat().st_size, "sha256": sha, "md5": md5,
             "media_type": MEDIA.get(p.suffix.lower()) or mimetypes.guess_type(p.name)[0] or "application/octet-stream",
             "group": group_of(spec, rel), **describe_file(p)}
        entries[rel] = e
        g = groups.setdefault(e["group"] or "other", {"files": 0, "bytes": 0, "rows": 0})
        g["files"] += 1
        g["bytes"] += e["bytes"]
        g["rows"] += int(e.get("rows") or 0)
        if i % 250 == 0:
            print(f"  described {i}/{len(files)} files", file=sys.stderr)
    group_meta = []
    for g in spec.get("groups", []):
        stats = groups.get(g["name"], {"files": 0, "bytes": 0, "rows": 0})
        group_meta.append({k: v for k, v in g.items() if k != "patterns"} | {"path_patterns": g["patterns"]} | stats)
    manifest = {
        "manifest_schema": 1,
        "dataset": spec["dataset"],
        "release": release,
        "title": spec["title"],
        "description": spec["description"],
        "created": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
        "extracted": spec.get("extracted"),
        "producer": {"repository": spec.get("repository"), **git_commit(), "project_version": project_version(),
                     "tool": "scripts/data_release.py"},
        "license": spec["license"],
        "sources": spec["sources"],
        "path_template": "{base_url}/{dataset}/{release}/{path}",
        "immutable": True,
        "groups": group_meta,
        "withheld": [{"path": h["path"], "reason": h["reason"]} for h in held],
        "not_published": spec.get("never_publish_note"),
        "totals": {"files": len(entries), "bytes": sum(e["bytes"] for e in entries.values()),
                   "rows": sum(int(e.get("rows") or 0) for e in entries.values())},
        "files": entries,
    }
    out = DIST / spec["dataset"] / release / "manifest.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(manifest, indent=1, sort_keys=False) + "\n")
    t = manifest["totals"]
    print(f"wrote {out.relative_to(ROOT)}: {t['files']} files, {t['bytes'] / 1e6:.1f} MB, {t['rows']:,} rows"
          + (f"; withheld {len(held)}: {', '.join(h['path'] for h in held)}" if held else ""))
    return out


# ---------------------------------------------------------------------------------------------------------------------
# publish (cf CLI, the publisher's own login; run from a temp folder so cf's cache never lands in the repo)
# ---------------------------------------------------------------------------------------------------------------------
def cf(*args: str, retries: int = 4) -> str:
    err = ""
    for attempt in range(retries + 1):
        r = subprocess.run(["cf", *args], capture_output=True, text=True, cwd=tempfile.gettempdir())
        if r.returncode == 0 and "APIError" not in r.stdout + r.stderr:
            return r.stdout
        err = (r.stderr or r.stdout).strip()[-400:]
        time.sleep(2 * (attempt + 1) ** 2)
    raise RuntimeError(f"cf {' '.join(args[:4])} ... failed: {err}")


def list_objects(bucket: str, prefix: str) -> dict[str, dict]:
    out, after = {}, None
    while True:
        args = ["r2", "buckets", "objects", "list", "--bucket-name", bucket, "--prefix", prefix, "--per-page", "1000"]
        page = json.loads(cf(*args, *(["--start-after", after] if after else [])))
        for o in page:
            out[o["key"]] = o
        if len(page) < 1000:
            return out
        after = page[-1]["key"]


def upload(bucket: str, key: str, path: Path, media_type: str) -> None:
    cf("r2", "buckets", "objects", "upload", key, "--bucket-name", bucket, "--file", str(path),
       "--content-type", media_type, "-q")


def publish(spec: dict, release: str, bucket: str, workers: int) -> None:
    mpath = DIST / spec["dataset"] / release / "manifest.json"
    if not mpath.exists():
        raise SystemExit(f"build the manifest first: {mpath.relative_to(ROOT)} is missing")
    manifest = json.loads(mpath.read_text())
    if manifest["release"] != release or manifest["dataset"] != spec["dataset"]:
        raise SystemExit("manifest does not match --release / dataset")
    root = data_root(spec)
    for rel, e in manifest["files"].items():                       # the files must still be what the manifest says
        p = root / rel
        if not p.exists() or p.stat().st_size != e["bytes"]:
            raise SystemExit(f"{rel} changed since the manifest was built; rebuild it (new release name)")
    prefix = f"{spec['dataset']}/{release}/"
    existing = list_objects(bucket, prefix)
    if prefix + "manifest.json" in existing:
        raise SystemExit(f"{bucket}/{prefix} is already published (manifest.json exists). Releases are immutable: "
                         "build a new release name instead.")
    todo, clash = [], []
    for rel, e in manifest["files"].items():
        o = existing.get(prefix + rel)
        if o is None:
            todo.append((rel, e))
        elif o.get("etag", "").strip('"') != e["md5"]:
            clash.append(rel)
    if clash:
        raise SystemExit(f"refusing to overwrite {len(clash)} object(s) with different content, e.g. {clash[:3]}")
    print(f"{len(manifest['files']) - len(todo)} already uploaded; uploading {len(todo)} to {bucket}/{prefix}")
    done = 0
    with cf_futures.ThreadPoolExecutor(max_workers=workers) as pool:
        futs = {pool.submit(upload, bucket, prefix + rel, root / rel, e["media_type"]): rel for rel, e in todo}
        for f in cf_futures.as_completed(futs):
            f.result()
            done += 1
            if done % 100 == 0:
                print(f"  {done}/{len(todo)}", file=sys.stderr)
    now = list_objects(bucket, prefix)
    bad = [rel for rel, e in manifest["files"].items()
           if now.get(prefix + rel, {}).get("etag", "").strip('"') != e["md5"]]
    if bad:
        raise SystemExit(f"{len(bad)} object(s) missing or with the wrong MD5 after upload, e.g. {bad[:3]}")
    upload(bucket, prefix + "manifest.json", mpath, "application/json")
    index = f"manifests/{spec['dataset']}-{release}.json"
    if index not in list_objects(bucket, "manifests/"):
        upload(bucket, index, mpath, "application/json")
    print(f"published {spec['dataset']} {release}: {len(manifest['files'])} files verified by MD5, manifest last "
          f"({prefix}manifest.json, copy at {index})")


# ---------------------------------------------------------------------------------------------------------------------
# verify (local vs remote through the app's own data layer)
# ---------------------------------------------------------------------------------------------------------------------
def verify(spec: dict, release: str, base_url: str, workers: int, only: str | None) -> int:
    import pandas as pd
    da = data_access(spec)
    root = data_root(spec)
    local = da.DataStore(root, spec["dataset"], release, environ={"DATA_MODE": "local"})
    remote = da.DataStore(root, spec["dataset"], release,
                          environ={"DATA_MODE": "remote", "DATA_BASE_URL": base_url, "DATA_RELEASE": release})
    files = remote.manifest()["files"]
    subsets = spec.get("verify_column_subsets", {})
    rels = [r for r in files if only is None or fnmatch.fnmatchcase(r, only)]
    failures: list[str] = []

    def check(rel: str) -> str | None:
        try:
            if files[rel]["format"] == "parquet":
                a, b = local.read_parquet(root / rel), remote.read_parquet(root / rel)
                pd.testing.assert_frame_equal(a, b, check_exact=True)
                if a.attrs != b.attrs:
                    return f"{rel}: attrs differ"
                for pattern, cols in subsets.items():
                    if fnmatch.fnmatchcase(rel, pattern):
                        pd.testing.assert_frame_equal(local.read_parquet(root / rel, columns=cols),
                                                      remote.read_parquet(root / rel, columns=cols), check_exact=True)
            else:
                if local.read_bytes(root / rel) != remote.read_bytes(root / rel):
                    return f"{rel}: bytes differ"
                if local.read_text(root / rel) != remote.read_text(root / rel):
                    return f"{rel}: text differs"
            if local.sha256(root / rel) != remote.sha256(root / rel):
                return f"{rel}: SHA-256 differs from the manifest"
        except Exception as exc:                                    # report every failure, not just the first
            return f"{rel}: {type(exc).__name__}: {str(exc)[:300]}"
        return None

    t0 = time.time()
    with cf_futures.ThreadPoolExecutor(max_workers=workers) as pool:
        for i, msg in enumerate(pool.map(check, rels), 1):
            if msg:
                failures.append(msg)
            if i % 250 == 0:
                print(f"  verified {i}/{len(rels)}", file=sys.stderr)
    dirs = sorted({os.path.dirname(r) or "." for r in rels})
    for d in dirs:                                                  # exists() / glob() parity, folder by folder
        lg = [p.name for p in local.glob(root / d, "*")]
        rg = [p.name for p in remote.glob(root / d, "*")]
        extra_local = sorted(set(lg) - set(rg) - {os.path.basename(h["path"]) for h in spec.get("hold", [])})
        missing_local = sorted(set(rg) - set(lg))
        if missing_local:
            failures.append(f"{d}: in the release but not on disk: {missing_local[:5]}")
        if extra_local and only is None:
            print(f"  note: {d} has files on disk that are not in the release: {extra_local[:5]}"
                  + (" ..." if len(extra_local) > 5 else ""), file=sys.stderr)
    for rel in rels:
        if not remote.exists(root / rel):
            failures.append(f"{rel}: exists() is False remotely")
    remote.close()
    print(f"verified {len(rels)} files ({len(dirs)} folders) local vs {base_url} in {time.time() - t0:.0f} s: "
          f"{len(failures)} failure(s)")
    for f in failures[:50]:
        print("  FAIL", f)
    return 1 if failures else 0


# ---------------------------------------------------------------------------------------------------------------------
# fetch (a fresh clone: download a release into the local data folder, then work offline in local mode)
# ---------------------------------------------------------------------------------------------------------------------
def fetch(spec: dict, release: str, base_url: str, workers: int, force: bool) -> int:
    da = data_access(spec)
    root = data_root(spec)
    remote = da.DataStore(root, spec["dataset"], release,
                          environ={"DATA_MODE": "remote", "DATA_BASE_URL": base_url, "DATA_RELEASE": release})
    files = remote.manifest()["files"]

    def one(rel: str) -> str:
        dest = root / rel
        if dest.exists():
            if file_hashes(dest)[0] == files[rel]["sha256"]:
                return "kept"
            if not force:
                return "differs"                                    # never overwrite local work silently
        data = remote.read_bytes(root / rel)                        # SHA-256 checked against the manifest
        dest.parent.mkdir(parents=True, exist_ok=True)
        tmp = dest.with_name(dest.name + ".part")
        tmp.write_bytes(data)
        tmp.replace(dest)
        return "fetched"

    with cf_futures.ThreadPoolExecutor(max_workers=workers) as pool:
        results = dict(zip(files, pool.map(one, files)))
    remote.close()
    counts = {k: sum(v == k for v in results.values()) for k in ("fetched", "kept", "differs")}
    print(f"{spec['dataset']} {release} -> {root.relative_to(ROOT)}/: {counts['fetched']} fetched, {counts['kept']} already "
          f"identical, {counts['differs']} left alone because the local file differs (use --force to replace)")
    for rel, v in results.items():
        if v == "differs":
            print("  differs:", rel)
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", choices=["build", "publish", "verify", "fetch"])
    ap.add_argument("--release", required=True, help="release name, e.g. v1.0.0 (never reused)")
    ap.add_argument("--bucket", default=None, help="R2 bucket (default: data_release.json 'bucket')")
    ap.add_argument("--base-url", default=os.environ.get("DATA_BASE_URL"), help="public data origin for verify")
    ap.add_argument("--workers", type=int, default=5)
    ap.add_argument("--only", default=None, help="verify only release paths matching this glob")
    ap.add_argument("--force", action="store_true", help="fetch: replace local files whose content differs")
    a = ap.parse_args(argv)
    spec = load_spec()
    if a.command == "build":
        build(spec, a.release)
        return 0
    if a.command == "publish":
        publish(spec, a.release, a.bucket or spec.get("bucket", "research-data"), a.workers)
        return 0
    if not a.base_url:
        raise SystemExit(f"{a.command} needs --base-url (or DATA_BASE_URL)")
    if a.command == "fetch":
        return fetch(spec, a.release, a.base_url.rstrip("/"), a.workers, a.force)
    return verify(spec, a.release, a.base_url.rstrip("/"), a.workers, a.only)


if __name__ == "__main__":
    raise SystemExit(main())
