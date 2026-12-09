#!/usr/bin/env bash
set -euo pipefail
ROOT="$HOME/Documents/non_conventional_manuscript/plasmodium"
HERE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT"
python3 "$HERE/build_stage7.py" --root "$ROOT" --outdir "$HERE/results"
Rscript "$HERE/fit_pilot_models.R" "$ROOT" "$HERE/results"
printf '\nStage7 completed. Output: %s/results\n' "$HERE"
