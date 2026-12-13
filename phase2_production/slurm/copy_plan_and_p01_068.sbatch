#!/bin/bash
#SBATCH --job-name=eg_p01_068
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%j.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%j.err
set -euo pipefail
ROOT=/home/h3/yali862c/ExcitationGenesis
WS=/data/horse/ws/yali862c-eg_phase2_20261212
cp -n "${ROOT}/phase2_production/reports/p2_p3_core_plan_v066.json" "${WS}/p2_p3_core_plan_v066.json"
MOL=EGV03_068
DFT=${WS}/quantum_v05/dft/${MOL}
TD=${WS}/quantum_v05/tddft/${MOL}
PM6=${WS}/quantum_v03/pm6/${MOL}
OUT=${ROOT}/phase2_production/reports/quantum_features_p01
if [[ -e "${DFT}/${MOL}_dft.fchk" || -e "${TD}/${MOL}_tddft.fchk" || -e "${OUT}/${MOL}.json" ]]; then
  echo "refusing to overwrite ${MOL}" >&2
  exit 1
fi
grep -q "Normal termination" "${PM6}/${MOL}_pm6.log"
grep -q "Normal termination" "${DFT}/${MOL}_dft.log"
grep -q "Normal termination" "${TD}/${MOL}_tddft.log"
mkdir -p "${DFT}/lmod_cache" "${DFT}/xdg" "${OUT}"
export LMOD_CACHE_DIR="${DFT}/lmod_cache" XDG_CACHE_HOME="${DFT}/xdg"
module --ignore_cache load Gaussian/16.C.01
formchk "${DFT}/${MOL}_dft.chk" "${DFT}/${MOL}_dft.fchk"
formchk "${TD}/${MOL}_tddft.chk" "${TD}/${MOL}_tddft.fchk"
/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python3 \
  "${ROOT}/release_v0.6.6/extract_p01_quantum.py" "${MOL}" \
  "${DFT}/${MOL}_dft.fchk" "${TD}/${MOL}_tddft.fchk" "${TD}/${MOL}_tddft.log" "${OUT}"
