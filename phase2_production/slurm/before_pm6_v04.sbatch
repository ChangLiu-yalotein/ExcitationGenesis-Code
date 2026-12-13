#!/bin/bash
#SBATCH --job-name=eg_before_prep
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%j.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%j.err
set -euo pipefail
cd /home/h3/yali862c/ExcitationGenesis/release_v0.4
/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python prepare_before.py
N=$(wc -l < /data/horse/ws/yali862c-eg_phase2_20261212/quantum_v04/before_pm6/batch.txt)
sbatch --parsable --array=1-${N}%4 /home/h3/yali862c/ExcitationGenesis/phase2_production/slurm/before_pm6_run.sbatch | tee /home/h3/yali862c/ExcitationGenesis/phase2_production/reports/v04_before_job.txt
