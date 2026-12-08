#!/usr/bin/env bash
set -eo pipefail
if ! mountpoint -q /mnt/arlab; then bash "$HOME/bin/mount_arlab.sh"; fi
mountpoint -q /mnt/arlab
source /mnt/arlab/scripts/arlab_env.sh
cd "$(dirname "$0")"
PYTHON=/mnt/arlab/envs/arlab_complex_md/bin/python
[ -x "$PYTHON" ] || { echo 'Missing arlab_complex_md Python'; exit 1; }
command -v node >/dev/null && command -v npm >/dev/null || { echo 'Node/npm required'; exit 1; }
node -e 'let [a,b]=process.versions.node.split(".").map(Number);if(!((a===20&&b>=19)||(a===22&&b>=12)||a>22)){console.error("Vite 7 needs compatible Node (e.g. 22.12+)");process.exit(1)}'
export PATH="$(dirname "$PYTHON"):$PATH"
"$PYTHON" server.py &
backend=$!
trap 'kill "$backend" 2>/dev/null || true' EXIT
for i in {1..50}; do
  kill -0 "$backend" 2>/dev/null || exit 1
  if curl -fsS http://127.0.0.1:8526/api/state >/dev/null; then break; fi
  sleep .2
done
curl -fsS http://127.0.0.1:8526/api/state >/dev/null
kill -0 "$backend"
cd frontend
if [ ! -d node_modules ]; then npm install --no-audit --no-fund; fi
echo 'Control Center: http://127.0.0.1:5177/control.html'
echo 'Live 3D Lab: http://127.0.0.1:5177/'
npm run dev
