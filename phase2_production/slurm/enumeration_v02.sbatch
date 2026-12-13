#!/bin/bash
#SBATCH --job-name=eg_enum_v02
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%j.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%j.err
set -euo pipefail
cd /home/h3/yali862c/ExcitationGenesis/release_v0.2
/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python enumerate_v02.py \
  /home/h3/yali862c/ExcitationGenesis/release_v0.1.0/results/fragments.jsonl \
  /data/horse/ws/yali862c-eg_phase2_20261212/enumeration_v02 \
  10000
cp /data/horse/ws/yali862c-eg_phase2_20261212/enumeration_v02/summary.json \
  /home/h3/yali862c/ExcitationGenesis/phase2_production/reports/enumeration_v02_summary.json
