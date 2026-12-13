#!/bin/bash
#SBATCH --job-name=eg_tors_dft
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=24G
#SBATCH --time=08:00:00
#SBATCH --array=1-9
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.err
set -euo pipefail
LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" << 'LIST'
D330_A709_a000 1
D191_A709_a000 2
D330_A711_a000 3
D330_A709_a090 5
D191_A709_a090 6
D348_A709_a090 7
D218_A709_a090 8
D348_A711_a090 9
D218_A711_a090 10
LIST
)
read -r NAME TASK <<< "${LINE}"
SRC=/data/horse/ws/yali862c-eg_phase2_20261212/mechanism_v066/torsion10/${TASK}
WORK=/data/horse/ws/yali862c-eg_phase2_20261212/mechanism_v067/torsion_dft/${NAME}
if [[ -e "${WORK}/${NAME}_dft.log" || -e "${WORK}/${NAME}_dft.chk" || -e "${WORK}/${NAME}_dft.gjf" ]]; then
  echo "refusing to overwrite ${WORK}" >&2
  exit 1
fi
mkdir -p "${WORK}/scratch" "${WORK}/lmod_cache" "${WORK}/xdg"
export GAUSS_SCRDIR="${WORK}/scratch" LMOD_CACHE_DIR="${WORK}/lmod_cache" XDG_CACHE_HOME="${WORK}/xdg"
/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python3 \
  /home/h3/yali862c/ExcitationGenesis/release_v0.6.7/prepare_dft_torsion_v067.py "${SRC}" "${WORK}"
module --ignore_cache load Gaussian/16.C.01
cd "${WORK}"
g16 < "${NAME}_dft.gjf" > "${NAME}_dft.log"
grep -q "Stationary point found" "${NAME}_dft.log"
grep -q "Normal termination" "${NAME}_dft.log"
