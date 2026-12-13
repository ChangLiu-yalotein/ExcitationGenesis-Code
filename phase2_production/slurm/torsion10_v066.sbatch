#!/bin/bash
#SBATCH --job-name=eg_tors10
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=03:00:00
#SBATCH --array=1-10
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.err
set -euo pipefail
ROOT=/home/h3/yali862c/ExcitationGenesis
WORK=/data/horse/ws/yali862c-eg_phase2_20261212/mechanism_v066/torsion10/${SLURM_ARRAY_TASK_ID}
mkdir -p "${WORK}/scratch" "${WORK}/lmod_cache" "${WORK}/xdg"
export GAUSS_SCRDIR="${WORK}/scratch" LMOD_CACHE_DIR="${WORK}/lmod_cache" XDG_CACHE_HOME="${WORK}/xdg"
PY=/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python3
"${PY}" "${ROOT}/release_v0.6.6/prepare_torsion10.py" "${SLURM_ARRAY_TASK_ID}" "${WORK}" \
  "${ROOT}/phase2_production/reports/gaussian_binding_v066.json"
module --ignore_cache load Gaussian/16.C.01
cd "${WORK}"
g16 < input.gjf > run.log
grep -q "Stationary point found" run.log
grep -q "Normal termination" run.log
