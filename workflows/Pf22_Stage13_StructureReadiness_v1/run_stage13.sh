#!/bin/bash
set -euo pipefail
WORKDIR="/Users/blessednseetoketim/Documents/non_conventional_manuscript/plasmodium/"
cd "$WORKDIR"
STAGE="Pf22_Stage13_StructureReadiness_v1"
if [[ -f ".venv-pf22/bin/activate" ]]; then
  # shellcheck source=/dev/null
  source .venv-pf22/bin/activate
fi
python3 -c 'import numpy, pandas, matplotlib' || {
  echo 'Missing Python packages. Run: python3 -m pip install numpy pandas matplotlib' >&2
  exit 1
}
mkdir -p "$STAGE/public_metadata"
if [[ "${FETCH_PF_METADATA:-1}" == "1" ]]; then
  fetch_meta() {
    local url="$1" path="$2" temp
    if [[ -s "$path" ]]; then
      echo "Found existing $path"; return 0
    fi
    temp="${path}.partial"
    echo "Downloading optional public metadata: $path"
    if curl -fsSL --max-time 120 --retry 2 "$url" -o "$temp" &&
         head -n 1 "$temp" | grep -qi 'sample'; then
      mv "$temp" "$path"
    else
      echo "WARNING: Could not retrieve public metadata from $url; continuing without it" >&2
      rm -f "$temp"
    fi
  }
  fetch_meta 'https://zenodo.org/records/18711720/files/Pf7_samples.txt?download=1' "$STAGE/public_metadata/Pf7_samples.txt"
  fetch_meta 'https://pf8-release.cog.sanger.ac.uk/metadata/Pf8_samples.txt' "$STAGE/public_metadata/Pf8_samples.txt"
fi
python3 "$STAGE/run_stage13.py" --root "$WORKDIR"
echo
printf 'Stage 13 finished. Upload: %s\n' "$WORKDIR/Pf22_Stage13_results.zip"
zip -qr "Pf22_Stage13_results.zip" "$STAGE/results"
