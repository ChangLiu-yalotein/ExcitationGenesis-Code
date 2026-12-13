#!/bin/bash
#SBATCH --job-name=eg_before_pm6
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.err
set -euo pipefail
module load Gaussian/16.C.01
MOL=$(sed -n "${SLURM_ARRAY_TASK_ID}p" /data/horse/ws/yali862c-eg_phase2_20261212/quantum_v04/before_pm6/batch.txt)
WORK=/data/horse/ws/yali862c-eg_phase2_20261212/quantum_v04/before_pm6/${MOL}
mkdir -p "${WORK}/scratch" "${WORK}/lmod_cache"
export GAUSS_SCRDIR="${WORK}/scratch"
export LMOD_CACHE_DIR="${WORK}/lmod_cache"
cd "${WORK}"
g16 < "${MOL}_pm6.gjf" > "${MOL}_pm6.log"
grep -q "Normal termination" "${MOL}_pm6.log"
grep -q "Stationary point found" "${MOL}_pm6.log"
