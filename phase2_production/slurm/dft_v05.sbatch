#!/bin/bash
#SBATCH --job-name=eg_dft_v05
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=24G
#SBATCH --time=12:00:00
#SBATCH --array=1-80
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.err
set -euo pipefail
LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" /home/h3/yali862c/ExcitationGenesis/phase2_production/reports/v05_dft_all.txt)
MOL=${LINE%%$'\t'*}
SRC=${LINE#*$'\t'}
PM6=/data/horse/ws/yali862c-eg_phase2_20261212/${SRC}/${MOL}
WORK=/data/horse/ws/yali862c-eg_phase2_20261212/quantum_v05/dft/${MOL}
TD=/data/horse/ws/yali862c-eg_phase2_20261212/quantum_v05/tddft/${MOL}
mkdir -p "${WORK}/scratch" "${WORK}/lmod_cache" "${TD}/scratch" "${TD}/lmod_cache"
export GAUSS_SCRDIR="${WORK}/scratch"
export LMOD_CACHE_DIR="${WORK}/lmod_cache"
module load Gaussian/16.C.01
grep -q "Stationary point found" "${PM6}/${MOL}_pm6.log"
/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python - << PY
from pathlib import Path
log = Path("${PM6}/${MOL}_pm6.log").read_text(errors="replace")
blocks = log.split("Standard orientation:")
table = blocks[-1].split("Rotational constants")[0].splitlines()
atoms = []
for line in table:
    parts = line.split()
    if len(parts) == 6 and parts[0].isdigit():
        atoms.append((int(parts[1]), float(parts[3]), float(parts[4]), float(parts[5])))
symbols = {1:"H",6:"C",7:"N",8:"O",9:"F",16:"S",17:"Cl",35:"Br",34:"Se"}
lines = ["%mem=24GB","%nprocshared=16",f"%chk=${WORK}/${MOL}_dft.chk","#p B3LYP/6-31G(d) Opt SCF=Converge=8 NoSymm MaxDisk=80GB","","${MOL} DFT from a stationary PM6 geometry","","0 1"]
for z,x,y,coordz in atoms:
    lines.append(f"{symbols[z]:2s}  {x:12.6f}  {y:12.6f}  {coordz:12.6f}")
lines.extend(["",""])
Path("${WORK}").mkdir(parents=True, exist_ok=True)
Path("${WORK}/${MOL}_dft.gjf").write_text("\n".join(lines))
PY
cd "${WORK}"
g16 < "${MOL}_dft.gjf" > "${MOL}_dft.log"
grep -q "Stationary point found" "${MOL}_dft.log"
export GAUSS_SCRDIR="${TD}/scratch"
export LMOD_CACHE_DIR="${TD}/lmod_cache"
mkdir -p "${TD}"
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
