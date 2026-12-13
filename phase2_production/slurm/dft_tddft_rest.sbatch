#!/bin/bash
#SBATCH --job-name=eg_dft_td_rest
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=24G
#SBATCH --time=08:00:00
#SBATCH --array=5-20%4
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.err
set -euo pipefail
module load Gaussian/16.C.01
LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" /data/horse/ws/yali862c-eg_phase2_20261212/quantum_v02/pm6_batch.txt)
MOL=${LINE%% *}
PM6=/data/horse/ws/yali862c-eg_phase2_20261212/quantum_v02/pm6/${MOL}
DFT=/data/horse/ws/yali862c-eg_phase2_20261212/quantum_v02/dft/${MOL}
TD=/data/horse/ws/yali862c-eg_phase2_20261212/quantum_v02/tddft/${MOL}
grep -q "Stationary point found" "${PM6}/${MOL}_pm6.log"
mkdir -p "${DFT}/scratch" "${TD}/scratch"
export GAUSS_SCRDIR="${DFT}/scratch"
/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python - << PY
from pathlib import Path
log = Path("${PM6}/${MOL}_pm6.log").read_text(errors="replace")
if "Stationary point found" not in log or "Normal termination" not in log:
    raise SystemExit("PM6 geometry is not a stationary point")
blocks = log.split("Standard orientation:")
table = blocks[-1].split("Rotational constants")[0].splitlines()
atoms = []
for line in table:
    parts = line.split()
    if len(parts) == 6 and parts[0].isdigit():
        atoms.append((int(parts[1]), float(parts[3]), float(parts[4]), float(parts[5])))
symbols = {1:"H",6:"C",7:"N",8:"O",9:"F",16:"S",17:"Cl",35:"Br",34:"Se"}
lines = [
    "%mem=24GB", "%nprocshared=16",
    f"%chk=${DFT}/${MOL}_dft.chk",
    "#p B3LYP/6-31G(d) Opt SCF=Converge=8 NoSymm MaxDisk=80GB",
    "", f"${MOL}: optimization from the PM6 geometry of a V0.2 candidate", "", "0 1",
]
for z,x,y,coordz in atoms:
    lines.append(f"{symbols[z]:2s}  {x:12.6f}  {y:12.6f}  {coordz:12.6f}")
lines.extend(["", ""])
Path("${DFT}/${MOL}_dft.gjf").write_text("\n".join(lines))
PY
cd "${DFT}"
g16 < "${MOL}_dft.gjf" > "${MOL}_dft.log"
grep -q "Normal termination" "${MOL}_dft.log"
grep -q "Stationary point found" "${MOL}_dft.log"
export GAUSS_SCRDIR="${TD}/scratch"
cp "${DFT}/${MOL}_dft.chk" "${TD}/${MOL}_tddft.chk"
cat > "${TD}/${MOL}_tddft.gjf" << GJ
%mem=24GB
%nprocshared=16
%chk=${TD}/${MOL}_tddft.chk
#p CAM-B3LYP/ChkBasis TD(NStates=5,Root=1) Geom=AllCheck Guess=TCheck IOp(6/8=3) IOp(9/40=4) NoSymm

${MOL} - TD-DFT from the B3LYP optimized checkpoint

GJ
cd "${TD}"
g16 < "${MOL}_tddft.gjf" > "${MOL}_tddft.log"
grep -q "Normal termination" "${MOL}_tddft.log"
awk '/Excited State/{c++} END{if (c<5) exit 1}' "${MOL}_tddft.log"
