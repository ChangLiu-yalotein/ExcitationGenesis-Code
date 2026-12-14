#!/bin/bash
#SBATCH --job-name=eg_wave_rest
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%j.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%j.err
set -euo pipefail
/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python3 \
  /home/h3/yali862c/ExcitationGenesis/phase2_production/scripts/run_wave_rest_v074.py
