#!/usr/bin/env bash
set -euo pipefail
PROJECT='/Users/blessednseetoketim/Documents/non_conventional_manuscript/plasmodium/'
cd "$PROJECT"
PY="$PROJECT/.venv-pf22/bin/python3"
if [[ ! -x "$PY" ]]; then PY=python3;fi
"$PY" Pf22_Stage14_GenomewideRecovery_v1/local/prepare_stage14.py --root "$PROJECT"
echo 'Stage14 local input validation completed. HPC commands are in README.md.'
