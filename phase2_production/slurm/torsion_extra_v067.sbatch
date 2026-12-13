#!/bin/bash
#SBATCH --job-name=eg_tors_x
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=03:00:00
#SBATCH --array=1-7
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.err
set -euo pipefail
LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" << 'LIST'
D191_A711_a000_repair
D330_A711_a090
D191_A711_a090
D348_A709_a000
D218_A709_a000
D348_A711_a000
D218_A711_a000
LIST
)
STAGE=/home/h3/yali862c/ExcitationGenesis/phase2_production/staging/torsion_extra_v067/${LINE}
WORK=/data/horse/ws/yali862c-eg_phase2_20261212/mechanism_v067/torsion_extra/${LINE}
if [[ -e "${WORK}/run.log" || -e "${WORK}/run.chk" || -e "${WORK}/input.gjf" ]]; then
  echo "refusing to overwrite ${WORK}" >&2
  exit 1
fi
mkdir -p "${WORK}/scratch" "${WORK}/lmod_cache" "${WORK}/xdg"
cp "${STAGE}/input.gjf" "${STAGE}/record.json" "${WORK}/"
export GAUSS_SCRDIR="${WORK}/scratch" LMOD_CACHE_DIR="${WORK}/lmod_cache" XDG_CACHE_HOME="${WORK}/xdg"
module --ignore_cache load Gaussian/16.C.01
cd "${WORK}"
# The staged chk path points at HOME. Retarget it to this immutable attempt.
sed -i "s|^%chk=.*|%chk=${WORK}/run.chk|" input.gjf
g16 < input.gjf > run.log
grep -q "Stationary point found" run.log
grep -q "Normal termination" run.log
