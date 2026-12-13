#!/bin/bash
#SBATCH --job-name=eg_pm6_retry
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --array=0-3%2
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.err
set -euo pipefail
MOLS=(EGV03_030 EGV03_039 EGV03_048 EGV03_086)
MOL=${MOLS[$SLURM_ARRAY_TASK_ID]}
SRC=/data/horse/ws/yali862c-eg_phase2_20261212/quantum_v03/pm6/${MOL}
WORK=/data/horse/ws/yali862c-eg_phase2_20261212/quantum_v04/pm6_retry1/${MOL}
mkdir -p "${WORK}/scratch" "${WORK}/lmod_cache"
export GAUSS_SCRDIR="${WORK}/scratch"
export LMOD_CACHE_DIR="${WORK}/lmod_cache"
module load Gaussian/16.C.01
if [[ "${MOL}" == "EGV03_030" || "${MOL}" == "EGV03_086" ]]; then
  sed "s|%chk=.*|%chk=${WORK}/${MOL}_pm6.chk|" "${SRC}/${MOL}_pm6.gjf" > "${WORK}/${MOL}_pm6.gjf"
else
  /software/rapids/r23.10/Anaconda3/2023.07-2/bin/python - << PY
import json, sys
from pathlib import Path
sys.path.insert(0, "/home/h3/yali862c/ExcitationGenesis/release_v0.3")
from atom_identity import identify_and_embed, write_gjf
ident = json.loads(Path("${SRC}/atom_identity.json").read_text())
mol, records, method = identify_and_embed(ident["mapped_product"], seed=907)
write_gjf(Path("${WORK}/${MOL}_pm6.gjf"), mol, "${MOL}", "#p PM6 Opt(MaxCycles=60) SCF=(XQC,MaxCycle=256) NoSymm", "One recovery attempt after PM6 nonconvergence", "${WORK}/${MOL}_pm6.chk", 8, "16GB")
Path("${WORK}/recovery.json").write_text(json.dumps({"seed": 907, "method": method, "reason": "previous PM6 optimization did not reach a stationary point"}, indent=2)+"\n")
PY
fi
cd "${WORK}"
g16 < "${MOL}_pm6.gjf" > "${MOL}_pm6.log"
grep -q "Normal termination" "${MOL}_pm6.log"
grep -q "Stationary point found" "${MOL}_pm6.log"
