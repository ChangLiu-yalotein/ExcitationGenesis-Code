#!/bin/bash
#SBATCH --job-name=eg_v02_prep
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%j.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%j.err
set -euo pipefail
cd /home/h3/yali862c/ExcitationGenesis/release_v0.2
/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python prepare_quantum_batch.py
PM6=$(sbatch --parsable --array=1-20%4 /home/h3/yali862c/ExcitationGenesis/phase2_production/slurm/pm6_v02.sbatch)
DFT=$(sbatch --parsable --dependency=afterok:${PM6} --array=1-4%2 /home/h3/yali862c/ExcitationGenesis/phase2_production/slurm/dft_v02.sbatch)
TDDFT=$(sbatch --parsable --dependency=afterok:${DFT} --array=1-4%2 /home/h3/yali862c/ExcitationGenesis/phase2_production/slurm/tddft_v02.sbatch)
printf 'pm6 %s\ndft %s\ntddft %s\n' "$PM6" "$DFT" "$TDDFT" | tee /home/h3/yali862c/ExcitationGenesis/phase2_production/reports/v02_job_ids.txt
