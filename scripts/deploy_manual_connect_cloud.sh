#!/bin/bash
# Publish (or republish) the user manual's web copy to Posit Connect Cloud as a static page (D-72).
#   Before, after any code change: uv run python scripts/build_manual.py --refresh   (the cached runs, a few minutes)
#   Then:   scripts/deploy_manual_connect_cloud.sh
# Steps: build_manual.py rebuilds the notebook, docs/USER_MANUAL.ipynb, from the cached runs (about 10 s), and stops
# the deploy if the cache was computed from other code, dependencies, data or settings than this checkout's (D-77);
# scripts/manual_web.py splits the notebook into one page per chapter (index + NN-<chapter>), with HTML for
# every Plotly figure; nbconvert (run with uvx, not a project dependency) renders the pages to HTML in
# docs/manual_cache/web/site/; rsconnect publishes that folder (HTML only, landing page index.html). Redeploys
# replace the same content, named by its id (MANUAL_CONTENT_ID; first published 2026-12-04; URL in docs/DEPLOYMENT.md).
# No credential is in this file: rsconnect uses the saved "connect-cloud" login.
# R: rmarkdown::render() then rsconnect::deployDoc() is the R counterpart (not used here).
set -euo pipefail
cd "$(dirname "$0")/.."
uv run python scripts/build_manual.py
uv run python scripts/manual_web.py
(cd docs/manual_cache/web/site && uvx --from nbconvert jupyter-nbconvert --to html ./*.ipynb)
MANUAL_CONTENT_ID="${MANUAL_CONTENT_ID:-01a2413a-a7b3-ea15-1ba2-c448fbbb2f87}"
rsconnect deploy html docs/manual_cache/web/site --entrypoint index.html -x '*.ipynb' -x 'rsconnect-python/**' \
  --name connect-cloud --app-id "$MANUAL_CONTENT_ID" --title "Shiny-HIV user manual" --visibility public
