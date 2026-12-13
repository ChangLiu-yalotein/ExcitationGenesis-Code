#!/bin/bash
#SBATCH --job-name=eg_exact0
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=24G
#SBATCH --time=08:00:00
#SBATCH --array=1-5
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.err
set -euo pipefail
NAME=$(sed -n "${SLURM_ARRAY_TASK_ID}p" << 'LIST'
D191_A711_a000_repair
D348_A709_a000
D218_A709_a000
D348_A711_a000
D218_A711_a000
LIST
)
ROOT=/home/h3/yali862c/ExcitationGenesis
PY=/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python3
WORK=/data/horse/ws/yali862c-eg_phase2_20261212/mechanism_v070/exact0/${NAME}
if [[ -e "${WORK}" ]]; then
  echo "refusing to overwrite ${WORK}" >&2
  exit 1
fi
"${PY}" "${ROOT}/release_v0.7.0/prepare_same_angle_v070.py" coplanar "${NAME}" "${WORK}"
JOB=$(${PY} -c "import json; print(json.load(open('${WORK}/record.json'))['name'])")
mkdir -p "${WORK}/scratch" "${WORK}/lmod_cache" "${WORK}/xdg"
export GAUSS_SCRDIR="${WORK}/scratch" LMOD_CACHE_DIR="${WORK}/lmod_cache" XDG_CACHE_HOME="${WORK}/xdg"
module --ignore_cache load Gaussian/16.C.01
cd "${WORK}"
g16 < "${JOB}_dft.gjf" > "${JOB}_dft.log"
grep -q "Stationary point found" "${JOB}_dft.log"
grep -q "Normal termination" "${JOB}_dft.log"
"${PY}" - "${WORK}" "${JOB}" << 'PY'
import json, sys
from pathlib import Path
sys.path.insert(0, "/home/h3/yali862c/ExcitationGenesis/release_v0.6.7")
from eg_audit import final_opt, gjf, text, theta, wrap
work, name = Path(sys.argv[1]), sys.argv[2]
indices = [int(part) for part in next(line for line in (work/f"{name}_dft.gjf").read_text().splitlines() if line.startswith("D ")).split()[1:5]]
initial, last = gjf(text(work/f"{name}_dft.gjf")), final_opt(text(work/f"{name}_dft.log"))
if initial["z"] != last["z"]:
    raise SystemExit("element order changed")
dev = abs(wrap(float(theta(last["xyz"], indices)) - float(theta(initial["xyz"], indices))))
print(json.dumps({"name": name, "periodic_deviation_deg": dev, "training_eligible": False}))
if dev > 0.2:
    raise SystemExit(f"angle drifted by {dev}")
PY
TD=/data/horse/ws/yali862c-eg_phase2_20261212/mechanism_v070/exact0_tddft/${NAME}
if [[ -e "${TD}" ]]; then
  echo "refusing to overwrite ${TD}" >&2
  exit 1
fi
mkdir -p "${TD}/scratch" "${TD}/lmod_cache" "${TD}/xdg"
export GAUSS_SCRDIR="${TD}/scratch" LMOD_CACHE_DIR="${TD}/lmod_cache" XDG_CACHE_HOME="${TD}/xdg"
cp "${WORK}/${JOB}_dft.chk" "${TD}/${JOB}_tddft.chk"
sha256sum "${WORK}/${JOB}_dft.chk" "${WORK}/${JOB}_dft.log" "${TD}/${JOB}_tddft.chk" > "${TD}/checkpoint_sha256.txt"
cat > "${TD}/${JOB}_tddft.gjf" << GJ
%mem=16GB
%nprocshared=16
%chk=${TD}/${JOB}_tddft.chk
#p CAM-B3LYP/ChkBasis TD(NStates=5,Root=1) Geom=AllCheck Guess=TCheck IOp(6/8=3) IOp(9/40=4) NoSymm

${JOB} five states after the exact coplanar constraint

GJ
cd "${TD}"
g16 < "${JOB}_tddft.gjf" > "${JOB}_tddft.log"
grep -q "Normal termination" "${JOB}_tddft.log"
awk '/Excited State[[:space:]]+[1-5]:/{c++} END{if (c!=5) exit 1}' "${JOB}_tddft.log"
