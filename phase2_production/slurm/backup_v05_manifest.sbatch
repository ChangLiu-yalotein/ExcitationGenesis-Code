#!/bin/bash
#SBATCH --job-name=eg_v05_manifest
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=02:00:00
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%j.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%j.err
set -euo pipefail
WS=/data/horse/ws/yali862c-eg_phase2_20261212
OUT=/home/h3/yali862c/ExcitationGenesis/phase2_production/reports/v05_backup_manifest.sha256
TMP=${OUT}.partial
: > "${TMP}"
# The running DFT/TDDFT task is still writing EGV04B_004. Leave it out.
find "${WS}/quantum_v05" "${WS}/enumeration_v05" -type f \
  ! -path '*/EGV04B_004/*' \
  -print0 | sort -z | xargs -0 sha256sum >> "${TMP}"
mv "${TMP}" "${OUT}"
wc -l "${OUT}"
