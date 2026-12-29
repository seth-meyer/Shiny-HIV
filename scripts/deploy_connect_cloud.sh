#!/bin/bash
# Deploy (or redeploy) Shiny-HIV to Posit Connect Cloud with rsconnect-python (docs/DEPLOYMENT.md, D-64).
#   One-time setup:  uv tool install rsconnect-python
#                    rsconnect add --connect-cloud --account seth-meyer --name connect-cloud   (browser sign-in)
#   Then, from anywhere:  scripts/deploy_connect_cloud.sh
# Redeploys update the same content (the record is in rsconnect-python/, git-ignored; content id in DEPLOYMENT.md).
# The bundle is the code only: data/, reports/, tests/, build outputs, the user manual (its own content, D-72), the
# Data Reconstruction Kit (D-73), the README screenshots (docs/images, D-74), the audit records and the post and release
# drafts are excluded; the app reads the public release.
# Python 3.13 comes from .python-version. No credential is in this file: rsconnect uses the saved "connect-cloud" login.
# R: rsconnect::deployApp() is the R counterpart (not used here).
set -euo pipefail
cd "$(dirname "$0")/.."
rsconnect deploy shiny . --name connect-cloud --entrypoint shiny-hiv-app:app --title "Shiny-HIV" \
  -E DATA_MODE=remote -E DATA_BASE_URL="${DATA_BASE_URL:-https://pub-d10927e51f394326bd9e45b781816306.r2.dev}" \
  -E SHINY_HIV_REPORT_ARCHIVE=off \
  -x 'Data/**' -x 'Data' -x 'data/**' -x 'data' -x 'reports/**' -x 'reports' -x 'dist/**' -x 'dist' \
  -x 'tests/**' -x 'tests' -x '.pytest_cache/**' -x 'resolved/**' -x 'To Export/**' -x 'parquet_data.zip' -x '*.pdf' \
  -x 'docs/manual_cache/**' -x 'docs/manual_cache' -x 'docs/USER_MANUAL.ipynb' -x 'docs/images/**' -x 'docs/images' \
  -x 'Data Reconstruction Kit/**' -x 'Data Reconstruction Kit' \
  -x 'audits/**' -x 'audits' -x 'docs/linkedin/**' -x 'docs/linkedin' -x 'docs/release-*.md'
