#!/bin/bash
#SBATCH --job-name=eg_pm6_v074
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --array=1-1000%40
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.err
set -euo pipefail
PY=/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python3
MANIFEST=/home/h3/yali862c/ExcitationGenesis/phase2_production/reports/production_manifest_v074.jsonl
WS=/data/horse/ws/yali862c-eg_phase2_20261212/quantum_v074/pm6
LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "${MANIFEST}")
MOL=$(${PY} -c 'import json,sys; print(json.loads(sys.argv[1])["mol_id"])' "${LINE}")
WORK=${WS}/${MOL}
if [[ -e "${WORK}/${MOL}_pm6.log" ]]; then
  echo "existing log kept for ${MOL}"
  exit 0
fi
mkdir -p "${WORK}/scratch" "${WORK}/lmod_cache" "${WORK}/xdg"
"${PY}" - "${LINE}" "${WORK}" "${MOL}" << 'PY'
import json, sys
from pathlib import Path
sys.path.insert(0, "/home/h3/yali862c/ExcitationGenesis/release_v0.3")
from atom_identity import identify_and_embed, write_gjf
row = json.loads(sys.argv[1])
work, mol_id = Path(sys.argv[2]), sys.argv[3]
mol, records, method = identify_and_embed(row["mapped_product"])
write_gjf(work / f"{mol_id}_pm6.gjf", mol, mol_id, "#p PM6 Opt", f"PM6 optimization for {mol_id}", str(work / f"{mol_id}_pm6.chk"), 8, "16GB")
(work / "atom_identity.json").write_text(json.dumps({
    "id": mol_id,
    "candidate_id": row["candidate_id"],
    "enumeration_version": "enumeration_v062",
    "op": row["op"],
    "parent": row["parent"],
    "fixed": row["fixed"],
    "edit_group_id": row["edit_group_id"],
    "after": row["after"],
    "mapped_product": row["mapped_product"],
    "conformer_method": method,
    "gaussian_atoms": records,
    "training_eligible": False,
}, indent=2) + "\n")
print(method, mol.GetNumAtoms())
PY
export GAUSS_SCRDIR="${WORK}/scratch" LMOD_CACHE_DIR="${WORK}/lmod_cache" XDG_CACHE_HOME="${WORK}/xdg"
module --ignore_cache load Gaussian/16.C.01
cd "${WORK}"
g16 < "${MOL}_pm6.gjf" > "${MOL}_pm6.log"
grep -q "Normal termination" "${MOL}_pm6.log"
