#!/usr/bin/env bash
# mc38id: start the web UI and JSON API.
# Usage: conda activate mc38-pilot && bash mc38id/run.sh [--host 127.0.0.1] [--port 8765]
set -euo pipefail
export TMPDIR="${TMPDIR:-/tmp/claude}"
APP_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PY="${MC38ID_PYTHON:-python}"

if ! "$PY" -c "import pysam" 2>/dev/null; then
  echo "error: pysam not importable with '$PY'. Run: conda activate mc38-pilot" >&2
  exit 2
fi
echo "mc38id: starting server; the URL is printed below (default http://127.0.0.1:8765/)"
cd "$APP_DIR"
exec "$PY" -m mc38id.server "$@"
