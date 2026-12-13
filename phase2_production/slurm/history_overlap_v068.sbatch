#!/bin/bash
#SBATCH --job-name=eg_hist_v068
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%j.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%j.err
set -euo pipefail
ROOT=/home/h3/yali862c/ExcitationGenesis
PY=/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python3
WS=/data/horse/ws/yali862c-eg_phase2_20261212
OUT=${WS}/history_overlap_v068
LIST=${WS}/history_metadata_paths_v068.txt
if [[ -e "${OUT}" || -e "${LIST}" ]]; then
  echo "refusing to overwrite history overlap outputs" >&2
  exit 1
fi
"${PY}" - << 'PY'
import json
from pathlib import Path
expected = [line.strip() for line in Path("/home/h3/yali862c/ExcitationNexus_Jobs/molecules/FeatureEngineering/v4/full_xy_pass_ids.txt").read_text().splitlines() if line.strip()]
wanted = set(expected)
found = {}
inventory = Path("/home/h3/yali862c/ExcitationNexus_Jobs/molecules/FeatureEngineering/quantum_outputs/v31bothnew_inventory_fast.jsonl")
for line in inventory.open():
    row = json.loads(line)
    mid = row.get("molecule_id")
    if mid in wanted and mid not in found:
        side = Path("/data/horse/ws") / row["workspace"] / mid / "pm6" / f"{mid}_sidecar.json"
        if side.is_file() and side.stat().st_size <= 8 * 1024 * 1024:
            found[mid] = str(side)
order = [found[mid] for mid in expected if mid in found]
Path("/data/horse/ws/yali862c-eg_phase2_20261212/history_metadata_paths_v068.txt").write_text("\n".join(order) + ("\n" if order else ""))
print({"expected": len(expected), "sidecars": len(order)})
PY
"${PY}" "${ROOT}/release_v0.6.8/eg_history_match.py" \
  --expected-ids /home/h3/yali862c/ExcitationNexus_Jobs/molecules/FeatureEngineering/v4/full_xy_pass_ids.txt \
  --metadata-list "${LIST}" \
  --candidates "${WS}/enumeration_v062/candidates.jsonl" \
  --out "${OUT}"
cp "${OUT}/summary.json" "${ROOT}/phase2_production/reports/history_overlap_v068_summary.json"
"${PY}" - << 'PY'
import json
from collections import defaultdict
from pathlib import Path
groups = []
for line in Path("/data/horse/ws/yali862c-eg_phase2_20261212/history_overlap_v068/edit_groups.jsonl").read_text().splitlines():
    if line.strip():
        groups.append(json.loads(line))
groups.sort(key=lambda row: (-row["distinct_partners"], row["definition"]["op"], row["definition"]["parent"]))
picked = []
seen = set()
by_op = defaultdict(list)
for row in groups:
    by_op[row["definition"]["op"]].append(row)
ops = sorted(by_op)
while len(picked) < 1000 and any(by_op.values()):
    for op in ops:
        if len(picked) >= 1000 or not by_op[op]:
            continue
        row = by_op[op].pop(0)
        for edge in row["edges"]:
            cid = edge.get("candidate_id")
            if cid and cid not in seen:
                seen.add(cid)
                picked.append({"candidate_id": cid, "op": row["definition"]["op"], "parent": row["definition"]["parent"], "partners": row["distinct_partners"], "training_eligible": False})
                if len(picked) >= 1000:
                    break
out = {
    "schema": "eg-production-1000-v068",
    "count": len(picked),
    "training_eligible": False,
    "note": "First 1000 candidate IDs stratified by edit operation from multi-partner groups when available. Historical graph overlap does not certify quantum-protocol reuse.",
    "records": picked,
}
path = Path("/home/h3/yali862c/ExcitationGenesis/phase2_production/reports/production_1000_v068.json")
path.write_text(json.dumps(out, indent=2) + "\n")
print({"selected": len(picked)})
PY
