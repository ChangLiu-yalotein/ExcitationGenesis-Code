#!/bin/bash
#SBATCH --job-name=eg_core_pm6
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=03:00:00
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
BASE=/data/horse/ws/yali862c-eg_phase2_20261212/mechanism_v067/P2_ref74523
SRC=${BASE}/${CELL}
WORK=${BASE}/${CELL}/pm6_attempt1
python3 - "${BASE}/manifest.json" "${CELL}" << 'PY'
import json, sys
report = json.loads(open(sys.argv[1]).read())
row = report["cells"][sys.argv[2]]
if not report.get("all_four_prepared") or row["status"] != "INPUT_READY_REVIEW_REQUIRED":
    raise SystemExit("refusing an uncertified fixed-core cell")
if len(row["core_indices_1based"]) != 23:
    raise SystemExit("core atom count is not 23")
PY
if [[ -e "${WORK}/pm6.log" || -e "${WORK}/pm6.chk" ]]; then
  echo "refusing to overwrite ${WORK}" >&2
  exit 1
fi
mkdir -p "${WORK}/scratch" "${WORK}/lmod_cache" "${WORK}/xdg"
cp "${SRC}/pm6.gjf" "${SRC}/record.json" "${WORK}/"
export GAUSS_SCRDIR="${WORK}/scratch" LMOD_CACHE_DIR="${WORK}/lmod_cache" XDG_CACHE_HOME="${WORK}/xdg"
module --ignore_cache load Gaussian/16.C.01
cd "${WORK}"
sed -i "s|^%chk=.*|%chk=${WORK}/pm6.chk|" pm6.gjf
grep -c '^X ' pm6.gjf | grep -qx 23
g16 < pm6.gjf > pm6.log
grep -q "Stationary point found" pm6.log
grep -q "Normal termination" pm6.log
