#!/bin/bash
#SBATCH --job-name=eg_pm6_v05_prep
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=03:00:00
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%j.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%j.err
set -euo pipefail
cd /home/h3/yali862c/ExcitationGenesis/release_v0.5
/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python prepare_pm6_500.py
N=$(wc -l < /data/horse/ws/yali862c-eg_phase2_20261212/quantum_v05/pm6/batch.txt)
sbatch --parsable --array=1-${N} /home/h3/yali862c/ExcitationGenesis/phase2_production/slurm/pm6_v05.sbatch | tee /home/h3/yali862c/ExcitationGenesis/phase2_production/reports/v05_pm6_job.txt
cp /data/horse/ws/yali862c-eg_phase2_20261212/quantum_v05/pm6/selection.json /home/h3/yali862c/ExcitationGenesis/phase2_production/reports/v05_pm6_selection.json
