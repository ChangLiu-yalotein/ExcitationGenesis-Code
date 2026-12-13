#!/bin/bash
#SBATCH --job-name=eg_enum_v062
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%j.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%j.err
set -euo pipefail
OUT=/data/horse/ws/yali862c-eg_phase2_20261212/enumeration_v062
mkdir -p "${OUT}" /home/h3/yali862c/ExcitationGenesis/phase2_production/reports
/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python \
  /home/h3/yali862c/ExcitationGenesis/release_v0.6.2/enumerate_da.py \
  /home/h3/yali862c/ExcitationGenesis/release_v0.1.0/results/fragments.jsonl \
  "${OUT}"
/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python - << 'PY'
import json
from collections import Counter
from pathlib import Path
path = Path("/data/horse/ws/yali862c-eg_phase2_20261212/enumeration_v062/candidates.jsonl")
counts = Counter()
total = 0
for line in path.open(encoding="utf8"):
    row = json.loads(line)
    pair = row["parent"][0] + "_" + row["fixed"][0]
    counts[pair] += 1
    total += 1
    if row["parent"][0] == row["fixed"][0]:
        raise SystemExit(f"same-side candidate {row['id']} {row['parent']} {row['fixed']}")
    if row.get("engine") != "v0.6.2":
        raise SystemExit("engine label is not v0.6.2")
print(json.dumps({"total": total, "pair_counts": dict(counts)}))
PY
cp "${OUT}/summary.json" /home/h3/yali862c/ExcitationGenesis/phase2_production/reports/enumeration_v062_summary.json
