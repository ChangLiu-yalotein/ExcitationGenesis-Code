#!/bin/bash
#SBATCH --job-name=eg_tddft_v02
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=24G
#SBATCH --time=08:00:00
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.err
set -euo pipefail
module load Gaussian/16.C.01
LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" /data/horse/ws/yali862c-eg_phase2_20261212/quantum_v02/pm6_batch.txt)
MOL=${LINE%% *}
DFT=/data/horse/ws/yali862c-eg_phase2_20261212/quantum_v02/dft/${MOL}
WORK=/data/horse/ws/yali862c-eg_phase2_20261212/quantum_v02/tddft/${MOL}
mkdir -p "${WORK}/scratch"
export GAUSS_SCRDIR="${WORK}/scratch"
grep -q "Normal termination" "${DFT}/${MOL}_dft.log"
cp "${DFT}/${MOL}_dft.chk" "${WORK}/${MOL}_tddft.chk"
cat > "${WORK}/${MOL}_tddft.gjf" << GJ
%mem=24GB
%nprocshared=16
%chk=${WORK}/${MOL}_tddft.chk
#p CAM-B3LYP/ChkBasis TD(NStates=5,Root=1) Geom=AllCheck Guess=TCheck IOp(6/8=3) IOp(9/40=4) NoSymm

${MOL} - TD-DFT from the B3LYP optimized checkpoint

GJ
cd "${WORK}"
g16 < "${MOL}_tddft.gjf" > "${MOL}_tddft.log"
grep -q "Normal termination" "${MOL}_tddft.log"
