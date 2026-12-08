#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
PYTHON="${ARLAB_PYTHON:-python3}"
"$PYTHON" -c 'import sys; assert sys.version_info >= (3,11), "Python 3.11+ required"'
command -v curl >/dev/null && command -v node >/dev/null && command -v npm >/dev/null || { echo 'Install curl and Node.js (22.12+ in 22.x recommended) first'; exit 1; }
node -e 'let [a,b]=process.versions.node.split(".").map(Number);if(!((a===20&&b>=19)||(a===22&&b>=12)||a>22))process.exit(1)'
cd frontend
if [ -f package-lock.json ]; then npm ci --no-audit --no-fund; else npm install --no-audit --no-fund; fi
npm run build
echo 'Demo dependencies installed. Run bash launch.sh from the repository root.'
