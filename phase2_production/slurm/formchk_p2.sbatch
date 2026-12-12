#!/bin/bash
#SBATCH --job-name=eg_formchk_p2
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A.err
set -euo pipefail
export TMPDIR=/data/horse/ws/yali862c-eg_phase2_20261212/tmp
export GAUSS_SCRDIR="${TMPDIR}/gauss"
export XDG_CACHE_HOME="${TMPDIR}/cache"
mkdir -p "${GAUSS_SCRDIR}" "${XDG_CACHE_HOME}"
module load Gaussian/16.C.01
PY=/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python
"${PY}" /home/h3/yali862c/ExcitationGenesis/phase2_production/scripts/formchk_pilot.py
