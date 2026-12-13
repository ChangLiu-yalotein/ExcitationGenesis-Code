#!/bin/bash
#SBATCH --job-name=eg_dft_parse
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=24G
#SBATCH --time=12:00:00
#SBATCH --array=1-2
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.err
set -euo pipefail
LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" /home/h3/yali862c/ExcitationGenesis/phase2_production/reports/v06_dft_parse_retry.txt)
MOL=${LINE%%$'\t'*}
SRC=${LINE#*$'\t'}
PM6=/data/horse/ws/yali862c-eg_phase2_20261212/${SRC}/${MOL}
WORK=/data/horse/ws/yali862c-eg_phase2_20261212/quantum_v06/dft/${MOL}
TD=/data/horse/ws/yali862c-eg_phase2_20261212/quantum_v06/tddft/${MOL}
mkdir -p "${WORK}/scratch" "${WORK}/lmod_cache" "${WORK}/xdg" "${TD}/scratch" "${TD}/lmod_cache" "${TD}/xdg"
export GAUSS_SCRDIR="${WORK}/scratch" LMOD_CACHE_DIR="${WORK}/lmod_cache" XDG_CACHE_HOME="${WORK}/xdg"
module --ignore_cache load Gaussian/16.C.01
/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python - << PY
import sys
sys.path.insert(0, "/home/h3/yali862c/ExcitationGenesis/release_v0.6")
from geometry_from_log import last_orientation, write_opt_gjf
from pathlib import Path
log = Path("${PM6}/${MOL}_pm6.log").read_text(errors="replace")
if "Stationary point found" not in log:
    raise SystemExit("pm6 has no stationary point")
atoms = last_orientation(log)
write_opt_gjf(Path("${WORK}/${MOL}_dft.gjf"), atoms, "${MOL}", "${WORK}/${MOL}_dft.chk",
              "#p B3LYP/6-31G(d) Opt SCF=Converge=8 NoSymm MaxDisk=80GB",
              "${MOL} DFT from the last PM6 orientation", 16, "24GB")
PY
cd "${WORK}"
g16 < "${MOL}_dft.gjf" > "${MOL}_dft.log"
grep -q "Stationary point found" "${MOL}_dft.log"
export GAUSS_SCRDIR="${TD}/scratch" LMOD_CACHE_DIR="${TD}/lmod_cache" XDG_CACHE_HOME="${TD}/xdg"
cp "${WORK}/${MOL}_dft.chk" "${TD}/${MOL}_tddft.chk"
cat > "${TD}/${MOL}_tddft.gjf" << GJ
%mem=24GB
%nprocshared=16
%chk=${TD}/${MOL}_tddft.chk
#p CAM-B3LYP/ChkBasis TD(NStates=5,Root=1) Geom=AllCheck Guess=TCheck IOp(6/8=3) IOp(9/40=4) NoSymm

${MOL} TD-DFT from the B3LYP optimized checkpoint

GJ
cd "${TD}"
g16 < "${MOL}_tddft.gjf" > "${MOL}_tddft.log"
grep -q "Normal termination" "${MOL}_tddft.log"
awk '/Excited State[[:space:]]+[1-5]:/{c++} END{if (c!=5) exit 1}' "${MOL}_tddft.log"
