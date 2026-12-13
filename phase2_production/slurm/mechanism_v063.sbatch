#!/bin/bash
#SBATCH --job-name=eg_mech_v063
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --array=1-4
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.err
set -euo pipefail
module load Gaussian/16.C.01
OUT=/data/horse/ws/yali862c-eg_phase2_20261212/mechanism_v063/D330_A709
if [[ "${SLURM_ARRAY_TASK_ID}" == "1" ]]; then
  if [[ -e "${OUT}/manifest.json" ]]; then
    echo "refusing to overwrite ${OUT}" >&2
    exit 1
  fi
  mkdir -p "${OUT}"
  /software/rapids/r23.10/Anaconda3/2023.07-2/bin/python \
    /home/h3/yali862c/ExcitationGenesis/release_v0.6.3/prepare_mechanism_pilot.py \
    "${OUT}"
fi
for _try in $(seq 1 30); do
  [[ -f "${OUT}/manifest.json" ]] && break
  sleep 2
done
[[ -f "${OUT}/manifest.json" ]] || { echo "manifest was not written" >&2; exit 1; }
NAME=$(/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python - << PY
import json
from pathlib import Path
rows = json.loads(Path("${OUT}/manifest.json").read_text())
print(Path(rows[${SLURM_ARRAY_TASK_ID}-1]["folder"]).name)
PY
)
WORK=${OUT}/${NAME}
mkdir -p "${WORK}/scratch"
export GAUSS_SCRDIR="${WORK}/scratch"
cd "${WORK}"
g16 < "${NAME}.gjf" > "${NAME}.log"
grep -q "Stationary point found" "${NAME}.log"
