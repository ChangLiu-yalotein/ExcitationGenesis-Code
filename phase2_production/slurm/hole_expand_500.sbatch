#!/bin/bash
#SBATCH --job-name=eg_hole_500
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=08:00:00
#SBATCH --array=0-499%8
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.err
set -euo pipefail
export TMPDIR=/data/horse/ws/yali862c-eg_phase2_20261212/tmp
export GAUSS_SCRDIR="${TMPDIR}/gauss500_${SLURM_ARRAY_TASK_ID}"
export OMP_STACKSIZE=512M
mkdir -p "${GAUSS_SCRDIR}"
ulimit -s unlimited || true
module load Gaussian/16.C.01
PY=/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python
export HOLE_MANIFEST=/data/horse/ws/yali862c-eg_phase2_20261212/hole_expand/manifest_500.txt
"${PY}" /home/h3/yali862c/ExcitationGenesis/phase2_production/scripts/hole_expand_one.py "${SLURM_ARRAY_TASK_ID}"
