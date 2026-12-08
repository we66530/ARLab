#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
ROOT="$PWD"
PYTHON="${ARLAB_PYTHON:-python3}"
PYTHON="$(command -v "$PYTHON")" || { echo 'Python 3.11+ required'; exit 1; }
"$PYTHON" -c 'import sys; assert sys.version_info >= (3,11), "Python 3.11+ required"'
command -v node >/dev/null && command -v npm >/dev/null && command -v curl >/dev/null || { echo 'Node, npm and curl required'; exit 1; }
node -e 'let [a,b]=process.versions.node.split(".").map(Number);if(!((a===20&&b>=19)||(a===22&&b>=12)||a>22)){console.error("Vite 7 needs compatible Node (e.g. 22.12+)");process.exit(1)}'
export ARLAB_DATA_ROOT="${ARLAB_DATA_ROOT:-$ROOT/data}"
mkdir -p "$ARLAB_DATA_ROOT"
export ARLAB_DATA_ROOT="$(cd "$ARLAB_DATA_ROOT" && pwd)"
export ARLAB_BIO_ROOT="${ARLAB_BIO_ROOT:-$ARLAB_DATA_ROOT/arlab_v09}"
export ARLAB_MD_ROOT="${ARLAB_MD_ROOT:-$ARLAB_DATA_ROOT/arlab_v08}"
export ARLAB_V07_ROOT="${ARLAB_V07_ROOT:-$ARLAB_DATA_ROOT/arlab_v07}"
export ARLAB_DOCK_PYTHON="${ARLAB_DOCK_PYTHON:-$PYTHON}"
export PATH="$(dirname "$PYTHON"):$PATH"
if [ ! -d frontend/node_modules ]; then bash install.sh; fi
# Never attach to a previously running backend.
if curl -fsS --max-time 1 http://127.0.0.1:8526/api/state >/dev/null 2>&1; then echo 'Port 8526 already serves ARLab; stop the existing instance first.'; exit 1; fi
"$PYTHON" server.py &
backend=$!
trap 'kill "$backend" 2>/dev/null || true; wait "$backend" 2>/dev/null || true' EXIT
for i in {1..50}; do
  kill -0 "$backend" 2>/dev/null || exit 1
  if curl -fsS --max-time 1 http://127.0.0.1:8526/api/state >/dev/null 2>&1; then break; fi
  sleep .2
done
curl -fsS http://127.0.0.1:8526/api/state >/dev/null
kill -0 "$backend"
cd frontend
echo 'Control Center: http://127.0.0.1:5177/control.html'
echo 'Live 3D Lab: http://127.0.0.1:5177/'
npm run dev
