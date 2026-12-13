#!/bin/bash
#SBATCH --job-name=eg_graph_v065
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%j.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%j.err
set -euo pipefail
ROOT=/home/h3/yali862c/ExcitationGenesis
WS=/data/horse/ws/yali862c-eg_phase2_20261212
OUT=${WS}/enumeration_v062/graph_audit_v065.jsonl
if [[ -e "${OUT}" ]]; then
  echo "refusing to overwrite ${OUT}" >&2
  exit 1
fi
PY=/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python3
"${PY}" -c 'import rdkit'
"${PY}" "${ROOT}/release_v0.6.5/eg_graph_audit.py" \
  --parents "${ROOT}/release_v0.1.0/results/parents.jsonl" \
  --candidates "${WS}/enumeration_v062/candidates.jsonl" \
  --out "${OUT}"
