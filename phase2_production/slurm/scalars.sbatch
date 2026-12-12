#!/bin/bash
#SBATCH --job-name=eg_scalars
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=08:00:00
#SBATCH --array=0-39%6
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.err
set -euo pipefail
export TMPDIR=/data/horse/ws/yali862c-eg_phase2_20261212/tmp
export XDG_CACHE_HOME="${TMPDIR}/cache"
mkdir -p "${TMPDIR}" "${XDG_CACHE_HOME}"
PY=/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python
"${PY}" /home/h3/yali862c/ExcitationGenesis/phase2_production/scripts/extract_scalars.py "${SLURM_ARRAY_TASK_ID}" 40
