#!/bin/bash
#SBATCH --job-name=eg_context
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A.err
set -euo pipefail
export TMPDIR=/data/horse/ws/yali862c-eg_phase2_20261212/tmp
mkdir -p "${TMPDIR}"
PY=/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python
"${PY}" /home/h3/yali862c/ExcitationGenesis/phase2_production/scripts/scalar_coverage.py
"${PY}" /home/h3/yali862c/ExcitationGenesis/phase2_production/scripts/context_atlas.py
