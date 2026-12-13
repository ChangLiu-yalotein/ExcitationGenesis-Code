#!/bin/bash
#SBATCH --job-name=eg_feat_v06
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%j.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%j.err
set -euo pipefail
OUT=/data/horse/ws/yali862c-eg_phase2_20261212/features_v06
mkdir -p "${OUT}"
/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python /home/h3/yali862c/ExcitationGenesis/release_v0.6/extract_scalars.py "${OUT}"
find "${OUT}" -type f ! -name '*.json' -print | grep -q . && { echo "non-json feature leaked" >&2; exit 1; }
find "${OUT}" -type f -name '*.json' | wc -l
