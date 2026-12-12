#!/bin/bash
#SBATCH --job-name=eg_genome
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A.err
set -euo pipefail
export TMPDIR=/data/horse/ws/yali862c-eg_phase2_20261212/tmp
export XDG_CACHE_HOME="${TMPDIR}/cache"
mkdir -p "${TMPDIR}" "${XDG_CACHE_HOME}"
PY=/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python
"${PY}" /home/h3/yali862c/ExcitationGenesis/phase2_production/scripts/chemical_genome.py
