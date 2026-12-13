#!/bin/bash
#SBATCH --job-name=eg_block1000
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%j.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%j.err
set -euo pipefail
ROOT=/home/h3/yali862c/ExcitationGenesis
SRC=${ROOT}/phase2_production/reports/production_1000_v068.json
DEST=${ROOT}/phase2_production/reports/production_1000_v068_unfiltered_DO_NOT_SUBMIT.json
if [[ -f "${SRC}" && ! -e "${DEST}" ]]; then
  mv "${SRC}" "${DEST}"
fi
/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python3 - << 'PY'
import json
from pathlib import Path
summary = Path("/data/horse/ws/yali862c-eg_phase2_20261212/history_overlap_v068/summary.json")
status = {
    "schema": "eg-history-gate-v070",
    "training_eligible": False,
    "gaussian_submitted": False,
    "summary_exists": summary.is_file(),
}
if summary.is_file():
    payload = json.loads(summary.read_text())
    status["summary_keys"] = sorted(payload)
    status["complete_connectivity_scope"] = payload.get("complete_connectivity_scope")
    status["expected_id_count"] = payload.get("expected_id_count")
    status["connectivity_covered_ids"] = payload.get("connectivity_covered_ids")
status["decision"] = "BLOCKED"
status["reason"] = "V069 select_production.py is installed, but no verified all-attempt Genesis graph-hash list exists. The unfiltered v068 shortlist must not be submitted."
path = Path("/home/h3/yali862c/ExcitationGenesis/phase2_production/reports/history_gate_v070.json")
if path.exists():
    raise SystemExit(f"refusing to overwrite {path}")
path.write_text(json.dumps(status, indent=2) + "\n")
print(status["decision"])
PY
