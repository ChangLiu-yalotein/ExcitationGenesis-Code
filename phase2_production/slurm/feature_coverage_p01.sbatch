#!/bin/bash
#SBATCH --job-name=eg_feat_p01
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --array=1-3
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.err
set -euo pipefail
LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" << 'LIST'
EGV04B_001 /data/horse/ws/yali862c-eg_phase2_20261212/quantum_v04/before_pm6/EGV04B_001 /data/horse/ws/yali862c-eg_phase2_20261212/quantum_v05/dft/EGV04B_001 /data/horse/ws/yali862c-eg_phase2_20261212/quantum_v05/tddft/EGV04B_001
EGV03_008 /data/horse/ws/yali862c-eg_phase2_20261212/quantum_v03/pm6/EGV03_008 /data/horse/ws/yali862c-eg_phase2_20261212/quantum_v04/dft/EGV03_008 /data/horse/ws/yali862c-eg_phase2_20261212/quantum_v04/tddft/EGV03_008
EGV04B_002 /data/horse/ws/yali862c-eg_phase2_20261212/quantum_v04/before_pm6/EGV04B_002 /data/horse/ws/yali862c-eg_phase2_20261212/quantum_v05/dft/EGV04B_002 /data/horse/ws/yali862c-eg_phase2_20261212/quantum_v05/tddft/EGV04B_002
LIST
)
read -r MOL PM6 DFT TD <<< "${LINE}"
WORK=/home/h3/yali862c/ExcitationGenesis/phase2_production/reports/feature_coverage_p01
OUT=${WORK}/${MOL}.json
if [[ -e "${OUT}" || -e "${DFT}/${MOL}_dft.fchk" || -e "${TD}/${MOL}_tddft.fchk" ]]; then
  echo "refusing to overwrite existing fchk or coverage for ${MOL}" >&2
  exit 1
fi
grep -q "Normal termination" "${PM6}/${MOL}_pm6.log"
grep -q "Normal termination" "${DFT}/${MOL}_dft.log"
grep -q "Normal termination" "${TD}/${MOL}_tddft.log"
mkdir -p "${WORK}" "${DFT}/lmod_cache" "${DFT}/xdg"
export LMOD_CACHE_DIR="${DFT}/lmod_cache"
export XDG_CACHE_HOME="${DFT}/xdg"
module --ignore_cache load Gaussian/16.C.01
formchk "${DFT}/${MOL}_dft.chk" "${DFT}/${MOL}_dft.fchk"
formchk "${TD}/${MOL}_tddft.chk" "${TD}/${MOL}_tddft.fchk"
/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python3 \
  /home/h3/yali862c/ExcitationGenesis/release_v0.6.5/feature_coverage_p01.py \
  "${MOL}" "${PM6}/${MOL}_pm6.log" "${DFT}/${MOL}_dft.fchk" \
  "${TD}/${MOL}_tddft.log" "${TD}/${MOL}_tddft.fchk" "${OUT}"
