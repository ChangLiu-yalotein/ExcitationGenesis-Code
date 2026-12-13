#!/bin/bash
#SBATCH --job-name=eg_ref104523
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%j.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%j.err
set -euo pipefail
OUT=/data/horse/ws/yali862c-eg_phase2_20261212/mechanism_v070/P2_ref104523
if [[ -e "${OUT}" ]]; then
  echo "refusing to overwrite ${OUT}" >&2
  exit 1
fi
/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python3 \
  /home/h3/yali862c/ExcitationGenesis/release_v0.6.7/prepare_fixed_core.py \
  --plan /home/h3/yali862c/ExcitationGenesis/phase2_production/reports/p2_p3_core_plan_v066.json \
  --panel P2 \
  --reference-cell 00 \
  --reference-gjf /data/horse/ws/yali862c-eg_phase2_20261212/mechanism_v064/D330_A709_dft/dihedral_p0/dihedral_p0_dft.gjf \
  --reference-log /data/horse/ws/yali862c-eg_phase2_20261212/mechanism_v064/D330_A709_dft/dihedral_p0/dihedral_p0_dft.log \
  --seeds 8 \
  --out "${OUT}"
echo "prepared only; no Gaussian submitted for the 104.523 reference"
