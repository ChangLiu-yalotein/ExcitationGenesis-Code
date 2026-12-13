#!/bin/bash
#SBATCH --job-name=eg_tors80
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=03:00:00
#SBATCH --array=1-80
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.err
set -euo pipefail
STAGE=/home/h3/yali862c/ExcitationGenesis/phase2_production/staging/torsion80_v068
NAME=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "${STAGE}/names.txt")
WORK=/data/horse/ws/yali862c-eg_phase2_20261212/mechanism_v068/torsion_coarse/${NAME}
if [[ -z "${NAME}" || ! -f "${STAGE}/${NAME}/input.gjf" ]]; then
  echo "missing staged input for task ${SLURM_ARRAY_TASK_ID}" >&2
  exit 1
fi
if [[ -e "${WORK}/run.log" || -e "${WORK}/input.gjf" || -e "${WORK}/run.chk" ]]; then
  echo "refusing to overwrite ${WORK}" >&2
  exit 1
fi
mkdir -p "${WORK}/scratch" "${WORK}/lmod_cache" "${WORK}/xdg"
cp "${STAGE}/${NAME}/input.gjf" "${STAGE}/${NAME}/record.json" "${WORK}/"
export GAUSS_SCRDIR="${WORK}/scratch" LMOD_CACHE_DIR="${WORK}/lmod_cache" XDG_CACHE_HOME="${WORK}/xdg"
module --ignore_cache load Gaussian/16.C.01
cd "${WORK}"
sed -i "s|^%chk=.*|%chk=${WORK}/run.chk|" input.gjf
g16 < input.gjf > run.log
grep -q "Stationary point found" run.log
grep -q "Normal termination" run.log
