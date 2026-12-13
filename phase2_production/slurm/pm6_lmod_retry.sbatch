#!/bin/bash
#SBATCH --job-name=eg_pm6_lmod
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --array=1-6
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.err
set -euo pipefail
MOL=$(sed -n "${SLURM_ARRAY_TASK_ID}p" /home/h3/yali862c/ExcitationGenesis/phase2_production/reports/v06_pm6_lmod_retry.txt)
SRC=/data/horse/ws/yali862c-eg_phase2_20261212/quantum_v05/pm6/${MOL}
WORK=/data/horse/ws/yali862c-eg_phase2_20261212/quantum_v06/pm6_lmod/${MOL}
mkdir -p "${WORK}/scratch" "${WORK}/lmod_cache" "${WORK}/xdg"
export GAUSS_SCRDIR="${WORK}/scratch" LMOD_CACHE_DIR="${WORK}/lmod_cache" XDG_CACHE_HOME="${WORK}/xdg"
module --ignore_cache load Gaussian/16.C.01
cp "${SRC}/${MOL}_pm6.gjf" "${WORK}/${MOL}_pm6.gjf"
sed -i "s|%chk=.*|%chk=${WORK}/${MOL}_pm6.chk|" "${WORK}/${MOL}_pm6.gjf"
cd "${WORK}"
g16 < "${MOL}_pm6.gjf" > "${MOL}_pm6.log"
grep -q "Normal termination" "${MOL}_pm6.log"
grep -q "Stationary point found" "${MOL}_pm6.log"
