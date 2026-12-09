#!/usr/bin/env bash
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="${PF22_ROOT:-$(dirname "$SCRIPT_DIR")}" 
if ! command -v python3 >/dev/null 2>&1; then
  echo 'ERROR: python3 was not found. Install Python 3 or load it on HPC.' >&2
  exit 1
fi
python3 "$SCRIPT_DIR/build_stage6.py" \
  --root "$ROOT" \
  --out "$SCRIPT_DIR/results"
