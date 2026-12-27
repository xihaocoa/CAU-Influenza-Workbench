#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
PY="${PYTHON_EXE:-python3}"
export CAU_PORT="${PORT:-8050}"
export CAU_HOST="${HOST:-127.0.0.1}"
echo "Launching CAU Interactive Workbench v1.0 at http://${CAU_HOST}:${CAU_PORT}"
exec "$PY" -B server.py
