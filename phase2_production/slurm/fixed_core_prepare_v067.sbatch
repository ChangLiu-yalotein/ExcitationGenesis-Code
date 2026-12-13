#!/bin/bash
#SBATCH --job-name=eg_core_prep
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%j.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%j.err
set -euo pipefail
ROOT=/home/h3/yali862c/ExcitationGenesis
WS=/data/horse/ws/yali862c-eg_phase2_20261212
REF=${WS}/mechanism_v064/D330_A709_dft/dihedral_p30
OUT=${WS}/mechanism_v067/P2_ref74523
if [[ -e "${OUT}" ]]; then
  echo "refusing to overwrite ${OUT}" >&2
  exit 1
fi
cp -n "${ROOT}/phase2_production/reports/p2_p3_binding_independent_v067.json" "${WS}/p2_p3_binding_independent_v067.json"
/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python3 \
  "${ROOT}/release_v0.6.7/prepare_fixed_core.py" \
  --plan "${ROOT}/phase2_production/reports/p2_p3_core_plan_v066.json" \
  --panel P2 \
  --reference-cell 00 \
  --reference-gjf "${REF}/dihedral_p30_dft.gjf" \
  --reference-log "${REF}/dihedral_p30_dft.log" \
  --seeds 8 \
  --out "${OUT}"
python3 - "${OUT}/manifest.json" << 'PY'
import json, sys
report = json.loads(open(sys.argv[1]).read())
if not report.get("all_four_prepared"):
    raise SystemExit("fixed-core panel is incomplete")
for name, row in report["cells"].items():
    if row["status"] != "INPUT_READY_REVIEW_REQUIRED":
        raise SystemExit(f"{name} is {row['status']}")
    if len(row["core_indices_1based"]) != 23:
        raise SystemExit(f"{name} does not freeze 23 core atoms")
print("four P2 inputs ready")
PY
