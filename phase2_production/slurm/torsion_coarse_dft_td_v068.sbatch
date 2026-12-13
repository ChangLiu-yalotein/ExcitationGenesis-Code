#!/bin/bash
#SBATCH --job-name=eg_c80_dt
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=24G
#SBATCH --time=08:00:00
#SBATCH --array=1-80
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.err
set -euo pipefail
NAME=$(sed -n "${SLURM_ARRAY_TASK_ID}p" /home/h3/yali862c/ExcitationGenesis/phase2_production/staging/torsion80_v068/names.txt)
ROOT=/home/h3/yali862c/ExcitationGenesis
PY=/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python3
SRC=/data/horse/ws/yali862c-eg_phase2_20261212/mechanism_v068/torsion_coarse/${NAME}
DFT=/data/horse/ws/yali862c-eg_phase2_20261212/mechanism_v068/torsion_dft/${NAME}
TD=/data/horse/ws/yali862c-eg_phase2_20261212/mechanism_v068/torsion_tddft/${NAME}
if [[ -z "${NAME}" || ! -f "${SRC}/run.log" || ! -f "${SRC}/record.json" ]]; then
  echo "missing finished PM6 source for ${NAME}" >&2
  exit 1
fi
if [[ -e "${DFT}/${NAME}_dft.log" || -e "${TD}/${NAME}_tddft.log" ]]; then
  echo "refusing to overwrite ${NAME}" >&2
  exit 1
fi
"${PY}" - "${SRC}" << 'PY'
import json, sys
from pathlib import Path
sys.path.insert(0, "/home/h3/yali862c/ExcitationGenesis/release_v0.6.7")
from eg_audit import final_opt, gjf, text, theta, wrap
source = Path(sys.argv[1])
record = json.loads((source / "record.json").read_text())
indices = record["gaussian_torsion_indices_1based"]
initial, last = gjf(text(source / "input.gjf")), final_opt(text(source / "run.log"))
if initial["z"] != last["z"]:
    raise SystemExit("PM6 element order changed")
dev = abs(wrap(float(theta(last["xyz"], indices)) - float(theta(initial["xyz"], indices))))
print(json.dumps({"name": source.name, "pm6_periodic_deviation_deg": dev, "training_eligible": False}))
if dev > 0.2:
    raise SystemExit(f"PM6 angle drifted by {dev}")
PY
mkdir -p "${DFT}/scratch" "${DFT}/lmod_cache" "${DFT}/xdg"
export GAUSS_SCRDIR="${DFT}/scratch" LMOD_CACHE_DIR="${DFT}/lmod_cache" XDG_CACHE_HOME="${DFT}/xdg"
"${PY}" "${ROOT}/release_v0.6.7/prepare_dft_torsion_v067.py" "${SRC}" "${DFT}"
module --ignore_cache load Gaussian/16.C.01
cd "${DFT}"
g16 < "${NAME}_dft.gjf" > "${NAME}_dft.log"
grep -q "Stationary point found" "${NAME}_dft.log"
grep -q "Normal termination" "${NAME}_dft.log"
"${PY}" - "${DFT}" "${NAME}" << 'PY'
import json, sys
from pathlib import Path
sys.path.insert(0, "/home/h3/yali862c/ExcitationGenesis/release_v0.6.7")
from eg_audit import final_opt, gjf, text, theta, wrap
work, name = Path(sys.argv[1]), sys.argv[2]
gjf_path, log_path = work / f"{name}_dft.gjf", work / f"{name}_dft.log"
freeze = next(line for line in gjf_path.read_text().splitlines() if line.startswith("D "))
indices = [int(part) for part in freeze.split()[1:5]]
initial, last = gjf(text(gjf_path)), final_opt(text(log_path))
if initial["z"] != last["z"]:
    raise SystemExit("DFT element order changed")
dev = abs(wrap(float(theta(last["xyz"], indices)) - float(theta(initial["xyz"], indices))))
print(json.dumps({"name": name, "dft_periodic_deviation_deg": dev, "training_eligible": False}))
if dev > 0.2:
    raise SystemExit(f"DFT angle drifted by {dev}")
PY
if [[ -e "${TD}/${NAME}_tddft.log" || -e "${TD}/${NAME}_tddft.chk" ]]; then
  echo "refusing to overwrite TDDFT ${NAME}" >&2
  exit 1
fi
mkdir -p "${TD}/scratch" "${TD}/lmod_cache" "${TD}/xdg"
export GAUSS_SCRDIR="${TD}/scratch" LMOD_CACHE_DIR="${TD}/lmod_cache" XDG_CACHE_HOME="${TD}/xdg"
cp "${DFT}/${NAME}_dft.chk" "${TD}/${NAME}_tddft.chk"
sha256sum "${DFT}/${NAME}_dft.chk" "${DFT}/${NAME}_dft.log" "${TD}/${NAME}_tddft.chk" > "${TD}/checkpoint_sha256.txt"
cat > "${TD}/${NAME}_tddft.gjf" << GJ
%mem=16GB
%nprocshared=16
%chk=${TD}/${NAME}_tddft.chk
#p CAM-B3LYP/ChkBasis TD(NStates=5,Root=1) Geom=AllCheck Guess=TCheck IOp(6/8=3) IOp(9/40=4) NoSymm

${NAME} CAM-B3LYP five states after an angle-held B3LYP checkpoint

GJ
cd "${TD}"
g16 < "${NAME}_tddft.gjf" > "${NAME}_tddft.log"
grep -q "Normal termination" "${NAME}_tddft.log"
awk '/Excited State[[:space:]]+[1-5]:/{c++} END{if (c!=5) exit 1}' "${NAME}_tddft.log"
