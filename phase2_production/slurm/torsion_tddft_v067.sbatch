#!/bin/bash
#SBATCH --job-name=eg_tors_td
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=24G
#SBATCH --time=08:00:00
#SBATCH --array=1-9
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.err
set -euo pipefail
NAME=$(sed -n "${SLURM_ARRAY_TASK_ID}p" << 'LIST'
D330_A709_a000
D191_A709_a000
D330_A711_a000
D330_A709_a090
D191_A709_a090
D348_A709_a090
D218_A709_a090
D348_A711_a090
D218_A711_a090
LIST
)
SRC=/data/horse/ws/yali862c-eg_phase2_20261212/mechanism_v067/torsion_dft/${NAME}
WORK=/data/horse/ws/yali862c-eg_phase2_20261212/mechanism_v067/torsion_tddft/${NAME}
if [[ -e "${WORK}/${NAME}_tddft.log" || -e "${WORK}/${NAME}_tddft.chk" || -e "${WORK}/${NAME}_tddft.gjf" ]]; then
  echo "refusing to overwrite ${WORK}" >&2
  exit 1
fi
grep -q "Stationary point found" "${SRC}/${NAME}_dft.log"
grep -q "Normal termination" "${SRC}/${NAME}_dft.log"
mkdir -p "${WORK}/scratch" "${WORK}/lmod_cache" "${WORK}/xdg"
export GAUSS_SCRDIR="${WORK}/scratch" LMOD_CACHE_DIR="${WORK}/lmod_cache" XDG_CACHE_HOME="${WORK}/xdg"
module --ignore_cache load Gaussian/16.C.01
cp "${SRC}/${NAME}_dft.chk" "${WORK}/${NAME}_tddft.chk"
sha256sum "${SRC}/${NAME}_dft.chk" "${SRC}/${NAME}_dft.log" "${WORK}/${NAME}_tddft.chk" > "${WORK}/checkpoint_sha256.txt"
cat > "${WORK}/${NAME}_tddft.gjf" << GJ
%mem=16GB
%nprocshared=16
%chk=${WORK}/${NAME}_tddft.chk
#p CAM-B3LYP/ChkBasis TD(NStates=5,Root=1) Geom=AllCheck Guess=TCheck IOp(6/8=3) IOp(9/40=4) NoSymm

${NAME} CAM-B3LYP five states from the constrained B3LYP checkpoint

GJ
cd "${WORK}"
g16 < "${NAME}_tddft.gjf" > "${NAME}_tddft.log"
grep -q "Normal termination" "${NAME}_tddft.log"
awk '/Excited State[[:space:]]+[1-5]:/{c++} END{if (c!=5) exit 1}' "${NAME}_tddft.log"
