# Deployment: GitHub → Posit Connect Cloud, data in Cloudflare R2 (D-62)

How Shiny-HIV runs publicly, where its data lives, and how a data release is made. Decision: `docs/DECISIONS.md` D-62
(2026-11-29). Shiny-TDA uses the same architecture (bucket `research-data`, dataset `shiny-tda`); the two repositories
share the data-layer interface, not code (each has its own identical `data_access.py`; ground rule 1).

## Architecture

| Piece | What | Where |
|---|---|---|
| Source code | this repository (primary, pushed from `~/Workshop/Shiny Projects/Shiny-HIV`) | https://github.com/seth-meyer/Shiny-HIV |
| App hosting | Posit Connect Cloud (account `seth-meyer`, Free), deployed with rsconnect-python: `scripts/deploy_connect_cloud.sh` | https://01a2296c-ee52-0c0f-8c15-771fedda149a.share.connect.posit.cloud/ (content `01a2296c-ee52-0c0f-8c15-771fedda149a`) |
| User manual | static web copy of `docs/USER_MANUAL.ipynb` on Posit Connect Cloud (D-72): `scripts/deploy_manual_connect_cloud.sh` | https://01a2413a-a7b3-ea15-1ba2-c448fbbb2f87.share.connect.posit.cloud/ (content `01a2413a-a7b3-ea15-1ba2-c448fbbb2f87`) |
| Data | immutable release `shiny-hiv/v1.0.0` in R2 bucket `research-data` (public, read-only) | dev URL `https://pub-d10927e51f394326bd9e45b781816306.r2.dev/shiny-hiv/v1.0.0/` |
| Data layer | `stif/data_access.py`: local `data/` (default) or the remote release through DuckDB `httpfs` | `stif/data.py` (`STORE`) |
| Website | project page `projects/shiny-hiv.qmd` | https://seth-meyer.github.io/projects/shiny-hiv.html |

The deployment bundle is the git repository (no `data/`, rule 7); the app reads the release over HTTPS. A data update is
a new release name plus a one-line change of `config.DATA_RELEASE`; a code update never touches the data.

## Data modes and settings (environment variables)

| Variable | Local development | Posit Connect Cloud |
|---|---|---|
| `DATA_MODE` | unset (= `local`): reads `data/` exactly as before | `remote` |
| `DATA_BASE_URL` | — | the public data origin, e.g. `https://pub-d10927e51f394326bd9e45b781816306.r2.dev` (development only; see "Open items") |
| `DATA_RELEASE` | — | unset: the release this app version pins (`v1.0.0`) |
| `SHINY_HIV_REPORT_ARCHIVE` | unset (= on): reports archived in `reports/`, listed in the Report log | `off`: the server is shared by every visitor and its disk resets on restart |
| `DATA_DIR` | optional: another folder with the `data/` layout | — |
| `DUCKDB_EXTENSION_DIRECTORY` | — | optional, if the home directory is read-only |

No credential is involved: the release is public. Uploads use the publisher's own `cf auth login`. `secrets.toml` (the
Census key) is never part of a release or the repository.

Remote mode: one DuckDB connection per Shiny session (opened on its first read, closed when the session ends; start-up
reads use one process connection), `httpfs` loaded once per connection, each query on its own cursor; the release
manifest is the file index. Every loader in `stif/data.py` is still memoised (`lru_cache`), so each file is fetched at
most once per process and the analysis code receives the same DataFrames as before: Parquet results are cast back to the
file's stored Arrow schema, and the AtlasPlus panel, whose `obs_status` and `prev_status` are pandas categoricals (category
order drives codes, sorting and groupby order, and DuckDB cannot carry it), is fetched whole through `httpfs`
(SHA-256 checked) and decoded by pandas itself.

**Fingerprints and hashes (D-59) are unchanged:** remote `data_versions` come from the manifest's SHA-256 of the same
bytes, so a configuration has the same hash locally and on the server. Each record also carries `data_release` (mode,
dataset, release, source, manifest SHA-256), listed in `NOT_HASHED`, so no existing hash moves.

## Posit Connect Cloud settings

**User manual (D-72, 2026-12-04):** https://01a2413a-a7b3-ea15-1ba2-c448fbbb2f87.share.connect.posit.cloud/, public. Static pages, one per chapter (index + 16): the notebook's saved outputs, with every
figure live (Plotly from its CDN) and the "Try it" cells shown, not runnable. After any code change, re-run the
examples (`uv run python scripts/build_manual.py --refresh`, a few minutes), then republish with
`scripts/deploy_manual_connect_cloud.sh`: it rebuilds the notebook from the cached runs, and stops if they were
computed from other code, dependencies, data or settings than the checkout's (D-77), then writes the web
copy (`scripts/manual_web.py`, one notebook per chapter), renders the pages with nbconvert through `uvx` (not a project dependency) and replaces the same
content by id.

**Live since 2026-11-29 (D-64):** https://01a2296c-ee52-0c0f-8c15-771fedda149a.share.connect.posit.cloud/, public. Deployed from the command line with rsconnect-python (not
through the GitHub integration, so pushing to `main` does **not** redeploy). To redeploy after a code change:

```bash
scripts/deploy_connect_cloud.sh
```

It runs `rsconnect deploy shiny .` with the entry point, the variables below and the exclusions (no data, reports,
tests or build outputs go up; the bundle is about 1-2 MB), and updates the same content through the record in
`rsconnect-python/` (git-ignored). One-time setup on a new machine: `uv tool install rsconnect-python`, then
`rsconnect add --connect-cloud --account seth-meyer --name connect-cloud` (browser sign-in; the credential is kept
by rsconnect, never in the repository). Python 3.13 comes from `.python-version`.

Hosted checks (2026-11-29; release 1.7.1 re-checked 2026-12-17): the page returns 200; the sidebar reads `Shiny-HIV 1.6.0 · data release shiny-hiv v1.0.0`; the forecast tab opens on California's 8 EHE counties; the data note reads 51 jurisdictions, 58 California counties;
two sessions at once each connect with no output errors; a republish keeps the same URL. The app URL sends no
`X-Frame-Options` or CSP `frame-ancestors` header, so it can be embedded (the Connect Cloud wrapper page cannot).

**Every release goes everywhere at once (Seth, 2026-12-29, D-93).** A new version on GitHub is not finished until the live app, the
manual and the website all show the same number, in the same sitting, even when the release changes nothing in the app itself.
Order: merge to `main`; `scripts/deploy_connect_cloud.sh`; `scripts/build_manual.py --refresh` and
`scripts/deploy_manual_connect_cloud.sh`; the website; then read all three back live.

**The website (2026-12-17).** The project page on seth-meyer.github.io,
`~/Workshop/website-source/projects/shiny-hiv.qmd` (private repo `seth-meyer/website-source`), quotes the release
twice (the *App version* row and *Cite as*) and describes what the app and the manual do. After deploying the app
and the manual, update that page in the same sitting: the release number, and any sentence the release changed in
the manual or the app (settings, defaults, what a result can claim). Then commit it in website-source and publish
with its `publish.sh` (renders with Quarto and pushes the built site to the public repo). A release is not finished
until the page matches the live app and manual; check the live page for the new number.

The same settings, if you ever switch to the GitHub integration instead (Publish → Shiny in the web UI):

1. Publish → Shiny → repository `seth-meyer/Shiny-HIV`, branch `main`, **primary file `shiny-hiv-app.py`** (the app
   itself; a hyphenated module name imports fine).
2. **Python 3.13** (`.python-version`; the project requires `>=3.12`; the dropdown's default is 3.11).
3. Dependencies: `requirements.txt` at the root, exported from `uv.lock` without the dev and build groups:
   `uv export --no-default-groups --no-hashes --no-emit-project --format requirements-txt -o requirements.txt`.
   Re-export it whenever `uv.lock` changes.
4. Variables: `DATA_MODE=remote`, `DATA_BASE_URL=<public data origin>`, `SHINY_HIV_REPORT_ARCHIVE=off`.
5. "Automatically publish on push" is on by default: every push to `main` redeploys.
6. After the first deploy, check: the sidebar footer reads `Shiny-HIV 2.1.1 · data release shiny-hiv v1.0.0`; an STI Index
   run and its PDF work; the PDF's record lists the data release; two browsers at once work independently.
7. Resources (content settings): Connect Cloud starts up to 10 worker processes per app by default (20 connections
   each), and every worker loads and memoises its own copy of the data: about 390 MB per worker as measured here.
   On a plan with little memory, lower **Max Worker Processes** (1-2 is plenty for light traffic) rather than
   letting workers run out of memory. The default Startup Timeout (60 s) is ample: start-up takes about 2-4 s.
   A custom name gives `https://[account-name]-[custom-name].share.connect.posit.cloud`.

Long fits already run in ExtendedTasks (rule 5); their threads use their session's connection through their own
cursors.

**Not on the hosted app:** questions in plain English (`stif/planner.py`, `query.py`, `extract.py`, D-88 to D-92) need Ollama and
`qwen3.5` on the same computer. The hosted app has the same version number as GitHub but not this feature; its files are in the bundle, and the app does not
import them.

## Making a data release

```bash
uv run python scripts/data_release.py build   --release v1.1.0     # manifest -> dist/data-release/shiny-hiv/v1.1.0/
uv run python scripts/data_release.py publish --release v1.1.0     # needs `cf auth login`; manifest uploaded last
uv run python scripts/data_release.py verify  --release v1.1.0 --base-url https://<public data origin>
uv run python scripts/data_release.py fetch   --release v1.0.0 --base-url https://<public data origin>   # fresh clone
```

Then set `DATA_RELEASE = "v1.1.0"` in `stif/config.py`, run the tests, commit and push. A release name is never reused;
`publish` refuses to overwrite different content and stops if the manifest already exists; `verify` must report 0
failures before the app pins the release. Contents: `data_release.json` (the 11 files the app reads; `data/cache/` is
never published). The manifest records each file's bytes, SHA-256, MD5, group and, for Parquet, rows, row groups,
compression, writer and schema, plus sources, access dates and the publication approval (D-62).

## Zenodo archive

Publishing a GitHub release archives the tagged source on Zenodo and mints a permanent DOI, so do it only when Seth asks. The
text of the GitHub release becomes the abstract: describe what the app does, not what changed. `.zenodo.json` names the
author; without it Zenodo lists every GitHub contributor, co-authors of commits included, as 2.0.0 did. Tag: `shiny-hiv-X.Y.Z`.

## Audit (2026-11-29)

- **App data reads:** all in `stif/data.py` (paths in `stif/config.py`), each file loaded whole once and filtered in
  pandas; plus `codegen.data_zip()` (the parquet_data.zip download) and `codegen.data_md5()` (reproduction bundles).
  Never read by the app: `atlas/atlas_manifest.csv`, `reference/county_adjacency2025.txt`, `data/cache/acs/`.
  Since 2.0.0 the app does not read the three `ehe/` files either (D-87); the release still holds them.
- **Inventory (release v1.0.0):** 11 files, 7.2 MB, 547,874 rows. `atlas/atlas_county_panel` 2.08 MB / 334,434 rows;
  `population/county_population` 1.40 MB / 182,230; `population/state_population` 2,941; `geo/county_info` 3,152;
  `geo/adjacency` 18,626; `geo/counties.geojson` 3.05 MB / 3,152 features; `geo/states.geojson` 51 features;
  `ehe/ehe_counties` 3,143; `ehe/ehe_cbos` 93; `ehe/ehe_state_tiers` 52; `reference/default_regions.json`.
- **Layout:** one row group per file, Snappy, pyarrow 24-26. The app reads every file in full, so remote reads are
  whole-file and repartitioning would gain nothing; the files are small enough to keep in memory per process (as now).
- **Shared data:** no file is shared with Shiny-TDA byte for byte (both start from AtlasPlus, Census geography and the
  EHE list, built separately); consolidating them would change results and is not proposed.
- **Licensing and publication:** AtlasPlus and Census data are public U.S. federal data; the PS21-2102 extracts (and the
  2020 counts and state EHE columns taken from that workbook) are public data assembled by Seth, published on his
  decision (D-62, replacing D-19). County aggregates only; suppression is carried as `obs_status`.
- **Verification:** `data_release.py verify`: 11/11 files identical to local reads (`assert_frame_equal`,
  `check_exact=True`); `exists`/`glob` agree in all 5 folders. Test suite: 185 pass locally (1 skipped: the live-release check, which
  needs `DATA_TEST_BASE_URL`); all 186 pass with `DATA_MODE=remote` against R2, the live-release check included.
- **Performance (Seth's Mac → r2.dev, first load, uncached):** start-up (panel + population, `states_with_data`) 1.7 s
  (local 0.19 s); geography (county info, adjacency, both GeoJSON files, regions) 1.2 s (local 0.03 s); EHE tables and
  state population 0.7 s; any memoised load 0 s; parquet_data.zip 0.2 s. Peak memory 386 MB (local 323 MB). The data
  fingerprints, and so every configuration hash, are identical in both modes. Nothing is optimised yet; measure again
  on Connect Cloud.

## Status against the implementation brief

| Item | Status |
|---|---|
| Bucket `research-data`, immutable versioned paths, manifest with SHA-256/schema/rows/sources/licence | done |
| Representative file first, HTTP range requests, DuckDB partial reads | done (on the TDA release; same bucket) |
| Data layer: local default, remote via DuckDB, one connection per session, closed at session end | done |
| Remote results equal local results | done (every file; the full suite in remote mode) |
| Release identifier in outputs: app version, data release, timestamp, parameters in every report | done (`data_release` record key; sidebar footer) |
| `requirements.txt`, entry point, Python version | done (`shiny-hiv-app.py`, 3.13) |
| Report archive on a shared server | done (`SHINY_HIV_REPORT_ARCHIVE=off`) |
| Custom data domain; r2.dev for development only | **open**: the Cloudflare account has no domain yet |
| Cache headers for immutable releases | **open**: a Cache Rule on the custom domain |
| Deploy and test on Connect Cloud (start-up, data, two sessions, republish, iframe headers) | done 2026-11-29: https://01a2296c-ee52-0c0f-8c15-771fedda149a.share.connect.posit.cloud/ |

## Open items

1. **Custom domain** for the data (shared with Shiny-TDA): add a domain to Cloudflare, attach it to `research-data`, add a
   Cache Rule for the versioned paths (one year: they never change), set `DATA_BASE_URL` to it, disable r2.dev.
2. **Measure on Connect Cloud** (deployed 2026-11-29): start-up, the first STI Index run and memory, from the
   content's metrics in the Connect Cloud UI. Measured 2026-12-01 (D-67): the default CA run takes 181 s live
   (60 s on the Mac) once BLAS is pinned to one thread; before that it stalled for 8+ minutes in the imputation model.
   Each process logs `[stif] runtime: cpu_count=… cpu_quota[…]=… threadpools=…` at start-up. Memory not yet read.
3. **Licence for the data release:** the manifest asserts none beyond the sources' terms. If you want one (as Shiny-TDA's
   CC BY 4.0), it goes in `data_release.json` and the next release.
