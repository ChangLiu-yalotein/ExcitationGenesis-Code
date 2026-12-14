#!/bin/bash
#SBATCH --job-name=eg_nto_v074
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=03:00:00
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%j.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%j.err
set -euo pipefail
module purge
module load release/23.10
ulimit -s unlimited
export OMP_NUM_THREADS=4
MULTI=/home/h3/yali862c/Gaussian/Fan/excitation/multiwfn/Multiwfn_3.8_dev_src_Linux/Multiwfn_noGUI
OUT=/data/horse/ws/yali862c-eg_phase2_20261212/mechanism_v074/nto_pilot
mkdir -p "$OUT"
run_one() {
  local name="$1" fchk="$2" log="$3"
  local work="$OUT/$name"
  mkdir -p "$work"
  cd "$work"
  {
    printf '18\n'
    for state in 1 2 3 4 5; do
      printf '6\n%s\n%s\n0\n' "$log" "$state"
    done
    printf '0\nq\n'
  } | "$MULTI" "$fchk" > nto_multiwfn.log
}
WS=/data/horse/ws/yali862c-eg_phase2_20261212
run_one D191_A711_a090 \
  "$WS/mechanism_v067/torsion_tddft/D191_A711_a090/D191_A711_a090_tddft.fchk" \
  "$WS/mechanism_v067/torsion_tddft/D191_A711_a090/D191_A711_a090_tddft.log"
run_one D191_A711_fixed74523 \
  "$WS/mechanism_v067/P2_ref74523/11/tddft_attempt1/tddft.fchk" \
  "$WS/mechanism_v067/P2_ref74523/11/tddft_attempt1/tddft.log"
run_one D218_A711_a090 \
  "$WS/mechanism_v067/torsion_tddft/D218_A711_a090/D218_A711_a090_tddft.fchk" \
  "$WS/mechanism_v067/torsion_tddft/D218_A711_a090/D218_A711_a090_tddft.log"
/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python3 - << 'PY'
import json, sys
from pathlib import Path
sys.path.insert(0, "/home/h3/yali862c/ExcitationNexus_Jobs/molecules/FeatureEngineering/v4")
from nto_features import parse_nto_summary
root = Path("/data/horse/ws/yali862c-eg_phase2_20261212/mechanism_v074/nto_pilot")
rows = []
for path in sorted(root.glob("*/nto_multiwfn.log")):
    text = path.read_text(errors="replace")
    states = []
    for state in range(1, 6):
        try:
            states.append(parse_nto_summary(text, state))
        except Exception as exc:
            states.append({"state": state, "status": "PARSE_FAILED", "error": str(exc)})
    rows.append({
        "id": path.parent.name,
        "bytes": path.stat().st_size,
        "states": states,
        "hole_electron": "NOT_COMPUTED",
        "training_eligible": False,
    })
summary = {
    "schema": "eg-nto-pilot-v074",
    "definition": "Multiwfn 18/6 printed NTO eigenvalues from the paired CAM-B3LYP log. Not spatial NTO cubes and not hole-electron indices.",
    "records": rows,
}
(root / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
print(json.dumps({"n": len(rows), "parse_failures": sum(any(s.get("status")=="PARSE_FAILED" for s in r["states"]) for r in rows)}))
PY
