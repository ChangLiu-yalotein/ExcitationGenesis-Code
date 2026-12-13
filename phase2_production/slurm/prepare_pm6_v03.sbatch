#!/bin/bash
#SBATCH --job-name=eg_v03_prep
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%j.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%j.err
set -euo pipefail
cd /home/h3/yali862c/ExcitationGenesis/release_v0.3
/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python prepare_pm6_v03.py
N=$(wc -l < /data/horse/ws/yali862c-eg_phase2_20261212/quantum_v03/pm6_batch.txt)
PM6=$(sbatch --parsable --array=1-${N}%6 /home/h3/yali862c/ExcitationGenesis/phase2_production/slurm/pm6_v03.sbatch)
printf 'pm6_v03 %s count %s\n' "$PM6" "$N" | tee /home/h3/yali862c/ExcitationGenesis/phase2_production/reports/v03_job_ids.txt
cp /data/horse/ws/yali862c-eg_phase2_20261212/quantum_v03/pm6_selection.json \
  /home/h3/yali862c/ExcitationGenesis/phase2_production/reports/pm6_v03_selection.json
