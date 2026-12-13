#!/bin/bash
#SBATCH --job-name=eg_mech_dft
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=24G
#SBATCH --time=08:00:00
#SBATCH --array=1-3
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.err
set -euo pipefail
module load Gaussian/16.C.01
BASE=/data/horse/ws/yali862c-eg_phase2_20261212/mechanism_v063/D330_A709
OUT=/data/horse/ws/yali862c-eg_phase2_20261212/mechanism_v064/D330_A709_dft
NAME=$(sed -n "${SLURM_ARRAY_TASK_ID}p" << 'LIST'
dihedral_p0
dihedral_p30
dihedral_m30
LIST
)
WORK=${OUT}/${NAME}
if [[ -e "${WORK}/${NAME}_dft.log" ]]; then
  echo "refusing to overwrite ${WORK}" >&2
  exit 1
fi
mkdir -p "${WORK}/scratch"
/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python - << PY
import json
from pathlib import Path
import sys
sys.path.insert(0, "/home/h3/yali862c/ExcitationGenesis/release_v0.6.3")
from geometry_tables import SYMBOLS, orientation_tables
name = "${NAME}"
log = Path("${BASE}") / name / f"{name}.log"
text = log.read_text(errors="replace")
if "Stationary point found" not in text or "Normal termination" not in text:
    raise SystemExit(f"{name} PM6 log is not a finished optimization")
tables = orientation_tables(text)
if not tables:
    raise SystemExit("no orientation table")
last = sorted(tables[-1], key=lambda row: row[0])
if [row[0] for row in last] != list(range(1, len(last) + 1)):
    raise SystemExit("center numbers are not the input order")
record = json.loads((Path("${BASE}") / name / "record.json").read_text())
freeze = "D " + " ".join(str(i) for i in record["atoms_1based"]) + " F"
work = Path("${WORK}")
lines = [
    "%mem=16GB",
    "%nprocshared=16",
    f"%chk={work / (name + '_dft.chk')}",
    "#p B3LYP/6-31G(d) Opt=ModRedundant SCF=Converge=8 NoSymm",
    "",
    f"D330_A709 DFT from frozen PM6 geometry {name}",
    "",
    "0 1",
]
for _center, atomic_number, x, y, z in last:
    lines.append(f"{SYMBOLS[atomic_number]:2s}  {x:14.8f}  {y:14.8f}  {z:14.8f}")
lines.extend(["", freeze, ""])
(work / f"{name}_dft.gjf").write_text("\n".join(lines) + "\n", encoding="utf8")
PY
export GAUSS_SCRDIR="${WORK}/scratch"
cd "${WORK}"
g16 < "${NAME}_dft.gjf" > "${NAME}_dft.log"
grep -q "Stationary point found" "${NAME}_dft.log"
grep -q "Normal termination" "${NAME}_dft.log"
