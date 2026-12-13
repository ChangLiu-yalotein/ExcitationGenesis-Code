#!/bin/bash
#SBATCH --job-name=eg_enum_v04
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%j.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%j.err
set -euo pipefail
cd /home/h3/yali862c/ExcitationGenesis/release_v0.4
/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python enumerate_v04.py \
  /home/h3/yali862c/ExcitationGenesis/release_v0.1.0/results/fragments.jsonl \
  /data/horse/ws/yali862c-eg_phase2_20261212/enumeration_v04
cp /data/horse/ws/yali862c-eg_phase2_20261212/enumeration_v04/summary.json \
  /home/h3/yali862c/ExcitationGenesis/phase2_production/reports/enumeration_v04_summary.json
