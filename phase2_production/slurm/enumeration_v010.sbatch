#!/bin/bash
#SBATCH --job-name=eg_enum
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A.err
set -euo pipefail
export TMPDIR=/data/horse/ws/yali862c-eg_phase2_20261212/tmp
mkdir -p "${TMPDIR}"
cd /home/h3/yali862c/ExcitationGenesis/release_v0.1.0
PY=/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python
OUT=/data/horse/ws/yali862c-eg_phase2_20261212/enumeration_v010
if [[ -e "${OUT}" ]]; then
  echo "output exists, refusing to overwrite ${OUT}" >&2
  exit 3
fi
"${PY}" run.py --out "${OUT}"
"${PY}" screen_candidates.py "${OUT}"
cp "${OUT}/summary.json" "${OUT}/agent_screen.json" /home/h3/yali862c/ExcitationGenesis/phase2_production/reports/
