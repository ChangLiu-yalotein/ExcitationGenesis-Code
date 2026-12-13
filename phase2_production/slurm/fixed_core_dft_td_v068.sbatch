#!/bin/bash
#SBATCH --job-name=eg_core_dft
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=24G
#SBATCH --time=08:00:00
#SBATCH --array=1-4
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.err
set -euo pipefail
CELL=$(sed -n "${SLURM_ARRAY_TASK_ID}p" << 'LIST'
00
10
01
11
LIST
)
ROOT=/home/h3/yali862c/ExcitationGenesis
PY=/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python3
BASE=/data/horse/ws/yali862c-eg_phase2_20261212/mechanism_v067/P2_ref74523
PM6=${BASE}/${CELL}/pm6_attempt1
DFT=${BASE}/${CELL}/dft_attempt1
TD=${BASE}/${CELL}/tddft_attempt1
if [[ -e "${DFT}/dft.log" || -e "${TD}/tddft.log" ]]; then
  echo "refusing to overwrite ${CELL}" >&2
  exit 1
fi
mkdir -p "${DFT}/scratch" "${DFT}/lmod_cache" "${DFT}/xdg"
export GAUSS_SCRDIR="${DFT}/scratch" LMOD_CACHE_DIR="${DFT}/lmod_cache" XDG_CACHE_HOME="${DFT}/xdg"
"${PY}" "${ROOT}/release_v0.6.8/prepare_fixed_core_dft_v068.py" "${PM6}" "${DFT}"
module --ignore_cache load Gaussian/16.C.01
cd "${DFT}"
g16 < dft.gjf > dft.log
grep -q "Stationary point found" dft.log
grep -q "Normal termination" dft.log
"${PY}" - "${BASE}" "${CELL}" << 'PY'
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, "/home/h3/yali862c/ExcitationGenesis/release_v0.6.7")
from eg_audit import final_opt, gjf, text
base, cell = Path(sys.argv[1]), sys.argv[2]
work = base/cell/"dft_attempt1"
initial, last = gjf(text(work/"dft.gjf")), final_opt(text(work/"dft.log"))
if initial["z"] != last["z"]:
    raise SystemExit("element order changed")
idx = np.array([int(line.split()[1]) for line in (work/"dft.gjf").read_text().splitlines() if line.startswith("X ")]) - 1
if len(idx) != 23:
    raise SystemExit("freeze list is not 23 atoms")
ref = np.load(base/"reference_core_A.npy")
q = last["xyz"][idx]
d1 = np.linalg.norm(initial["xyz"][idx][:, None] - initial["xyz"][idx][None, :], axis=-1)
d2 = np.linalg.norm(q[:, None] - q[None, :], axis=-1)
internal = float(np.max(np.abs(d1 - d2)))
xc, yc = q - q.mean(0), ref - ref.mean(0)
u, _, vt = np.linalg.svd(xc.T @ yc)
delta = np.eye(3)
delta[-1, -1] = np.linalg.det(u @ vt)
err = np.linalg.norm(xc @ (u @ delta @ vt) - yc, axis=1)
print({"cell": cell, "internal_A": internal, "max_rigid_vs_reference_A": float(err.max())})
if internal > 1e-3 or float(err.max()) > 1e-3:
    raise SystemExit("fixed core did not survive DFT")
PY
mkdir -p "${TD}/scratch" "${TD}/lmod_cache" "${TD}/xdg"
export GAUSS_SCRDIR="${TD}/scratch" LMOD_CACHE_DIR="${TD}/lmod_cache" XDG_CACHE_HOME="${TD}/xdg"
cp "${DFT}/dft.chk" "${TD}/tddft.chk"
sha256sum "${DFT}/dft.chk" "${DFT}/dft.log" "${TD}/tddft.chk" > "${TD}/checkpoint_sha256.txt"
cat > "${TD}/tddft.gjf" << GJ
%mem=16GB
%nprocshared=16
%chk=${TD}/tddft.chk
#p CAM-B3LYP/ChkBasis TD(NStates=5,Root=1) Geom=AllCheck Guess=TCheck IOp(6/8=3) IOp(9/40=4) NoSymm

P2 ${CELL} fixed-core CAM-B3LYP five states from the constrained B3LYP checkpoint

GJ
cd "${TD}"
g16 < tddft.gjf > tddft.log
grep -q "Normal termination" tddft.log
awk '/Excited State[[:space:]]+[1-5]:/{c++} END{if (c!=5) exit 1}' tddft.log
