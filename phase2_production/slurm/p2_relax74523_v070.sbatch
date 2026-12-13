#!/bin/bash
#SBATCH --job-name=eg_rel74523
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=24G
#SBATCH --time=08:00:00
#SBATCH --array=1-4
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.err
set -euo pipefail
CELL=$(sed -n "${SLURM_ARRAY_TASK_ID}p" << 'LIST'
00
10
01
11
LIST
)
ROOT=/home/h3/yali862c/ExcitationGenesis
PY=/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python3
WORK=/data/horse/ws/yali862c-eg_phase2_20261212/mechanism_v070/p2_relax74523/${CELL}
if [[ -e "${WORK}" ]]; then
  echo "refusing to overwrite ${WORK}" >&2
  exit 1
fi
"${PY}" "${ROOT}/release_v0.7.0/prepare_same_angle_v070.py" b74523 "${CELL}" "${WORK}"
NAME=$(${PY} -c "import json; print(json.load(open('${WORK}/record.json'))['name'])")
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
from eg_audit import final_opt, gjf, text, theta, wrap
work, name = Path(sys.argv[1]), sys.argv[2]
gjf_path, log_path = work / f"{name}_dft.gjf", work / f"{name}_dft.log"
indices = [int(part) for part in next(line for line in gjf_path.read_text().splitlines() if line.startswith("D ")).split()[1:5]]
initial, last = gjf(text(gjf_path)), final_opt(text(log_path))
if initial["z"] != last["z"]:
    raise SystemExit("element order changed")
dev = abs(wrap(float(theta(last["xyz"], indices)) - float(theta(initial["xyz"], indices))))
print(json.dumps({"name": name, "periodic_deviation_deg": dev, "training_eligible": False}))
if dev > 0.2:
    raise SystemExit(f"angle drifted by {dev}")
PY
TD=/data/horse/ws/yali862c-eg_phase2_20261212/mechanism_v070/p2_relax74523_tddft/${CELL}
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

${NAME} five states after dihedral-only relaxation from the shared fixed core

GJ
cd "${TD}"
g16 < "${NAME}_tddft.gjf" > "${NAME}_tddft.log"
grep -q "Normal termination" "${NAME}_tddft.log"
awk '/Excited State[[:space:]]+[1-5]:/{c++} END{if (c!=5) exit 1}' "${NAME}_tddft.log"
