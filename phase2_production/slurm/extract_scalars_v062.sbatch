#!/bin/bash
#SBATCH --job-name=eg_feat_v062
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%j.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%j.err
set -euo pipefail
OUT=/data/horse/ws/yali862c-eg_phase2_20261212/features_v062
mkdir -p "${OUT}"
/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python \
  /home/h3/yali862c/ExcitationGenesis/release_v0.6.2/extract_scalars_v2.py \
  "${OUT}"
find "${OUT}" -type f ! -name '*.json' -print | grep -q . && { echo "non-json feature leaked" >&2; exit 1; }
find "${OUT}" -type l -print | grep -q . && { echo "symlink leaked" >&2; exit 1; }
/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python - << 'PY'
import json
from pathlib import Path
root = Path("/data/horse/ws/yali862c-eg_phase2_20261212/features_v062")
bad = 0
seen = 0
for path in root.glob("*.json"):
    row = json.loads(path.read_text(encoding="utf8"))
    seen += 1
    if row.get("schema") != "excitationgenesis-scalars-v2":
        bad += 1
    if row.get("training_eligible") and row.get("pair_class") not in {"D_A", "A_D"}:
        bad += 1
    if "passed" in row:
        bad += 1
if bad:
    raise SystemExit(f"feature QA failed: {bad}")
print(json.dumps({"json_files": seen}))
PY
