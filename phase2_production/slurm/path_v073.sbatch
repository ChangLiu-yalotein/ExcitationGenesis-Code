#!/bin/bash
#SBATCH --job-name=eg_path_v073
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=24G
#SBATCH --time=12:00:00
#SBATCH --array=1-8
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.err
set -euo pipefail
ITEM=$(sed -n "${SLURM_ARRAY_TASK_ID}p" << 'LIST'
forward80 00
forward80 10
forward80 01
forward80 11
reverse85 00
reverse85 10
reverse85 01
reverse85 11
LIST
)
read -r MODE CELL <<< "${ITEM}"
ROOT=/home/h3/yali862c/ExcitationGenesis
PY=/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python3
WS=/data/horse/ws/yali862c-eg_phase2_20261212
WORK=${WS}/mechanism_v073/${MODE}/${CELL}
if [[ -e "${WORK}" ]]; then
  echo "refusing to overwrite ${WORK}" >&2
  exit 1
fi
"${PY}" "${ROOT}/release_v0.7.3/prepare_path_v073.py" "${MODE}" "${CELL}" "${WORK}"
NAME=$(${PY} -c "import json; print(json.load(open('${WORK}/record.json'))['molecule_id'] + '_${MODE}')")
mkdir -p "${WORK}/scratch" "${WORK}/lmod_cache" "${WORK}/xdg"
export GAUSS_SCRDIR="${WORK}/scratch" LMOD_CACHE_DIR="${WORK}/lmod_cache" XDG_CACHE_HOME="${WORK}/xdg"
module --ignore_cache load Gaussian/16.C.01
cd "${WORK}"
g16 < "${NAME}_dft.gjf" > "${NAME}_dft.log"
grep -q "Stationary point found" "${NAME}_dft.log"
grep -q "Normal termination" "${NAME}_dft.log"
"${PY}" - "${WORK}" "${NAME}" << 'PY'
import json, sys
from pathlib import Path
sys.path.insert(0, "/home/h3/yali862c/ExcitationGenesis/release_v0.6.7")
from eg_audit import final_opt, text, theta, wrap
work, name = Path(sys.argv[1]), sys.argv[2]
record = json.loads((work / "record.json").read_text())
ids = record["gaussian_torsion_indices_1based"]
target = float(record["target_dihedral_degrees"])
last = final_opt(text(work / f"{name}_dft.log"))
final = float(theta(last["xyz"], ids))
dev = abs(float(wrap(final - target)))
print(json.dumps({"name": name, "final_dihedral_degrees": final, "periodic_deviation_deg": dev, "training_eligible": False}))
if dev > 0.2:
    raise SystemExit(f"angle drifted by {dev}")
PY
TD=${WS}/mechanism_v073/${MODE}_tddft/${CELL}
if [[ -e "${TD}" ]]; then
  echo "refusing to overwrite ${TD}" >&2
  exit 1
fi
mkdir -p "${TD}/scratch" "${TD}/lmod_cache" "${TD}/xdg"
export GAUSS_SCRDIR="${TD}/scratch" LMOD_CACHE_DIR="${TD}/lmod_cache" XDG_CACHE_HOME="${TD}/xdg"
cp "${WORK}/${NAME}_dft.chk" "${TD}/${NAME}_tddft.chk"
sha256sum "${WORK}/${NAME}_dft.chk" "${WORK}/${NAME}_dft.log" "${TD}/${NAME}_tddft.chk" > "${TD}/checkpoint_sha256.txt"
cat > "${TD}/${NAME}_tddft.gjf" << GJ
%mem=16GB
%nprocshared=16
%chk=${TD}/${NAME}_tddft.chk
#p CAM-B3LYP/ChkBasis TD(NStates=5,Root=1) Geom=AllCheck Guess=TCheck IOp(6/8=3) IOp(9/40=4) NoSymm

${NAME} five roots after the first dihedral continuation hop

GJ
cd "${TD}"
g16 < "${NAME}_tddft.gjf" > "${NAME}_tddft.log"
grep -q "Normal termination" "${NAME}_tddft.log"
awk '/Excited State[[:space:]]+[1-5]:/{c++} END{if (c!=5) exit 1}' "${NAME}_tddft.log"
