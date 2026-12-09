#!/usr/bin/env bash
set -euo pipefail
cd "/Users/blessednseetoketim/Documents/non_conventional_manuscript/plasmodium/"
if [ -f .venv-pf22/bin/activate ]; then source .venv-pf22/bin/activate; fi
python3 Pf22_Stage13b_PCA_DiagnosticAtlas_v1/render_stage13b_atlas.py --root "$PWD"
