#!/bin/bash
#SBATCH --job-name=eg_formchk_v02
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%j.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%j.err
set -euo pipefail
module load Gaussian/16.C.01
BASE=/data/horse/ws/yali862c-eg_phase2_20261212/quantum_v02
for MOL in EGV02_001 EGV02_002 EGV02_003 EGV02_004; do
  formchk "${BASE}/dft/${MOL}/${MOL}_dft.chk" "${BASE}/dft/${MOL}/${MOL}_dft.fchk"
  formchk "${BASE}/tddft/${MOL}/${MOL}_tddft.chk" "${BASE}/tddft/${MOL}/${MOL}_tddft.fchk"
done
