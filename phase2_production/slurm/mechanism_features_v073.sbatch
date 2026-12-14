#!/bin/bash
#SBATCH --job-name=eg_feat_v073
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%j.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%j.err
set -euo pipefail
PY=/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python3
WS=/data/horse/ws/yali862c-eg_phase2_20261212
OUT=/home/h3/yali862c/ExcitationGenesis/phase2_production/reports/mechanism_features_v073
mkdir -p "${OUT}" "${WS}/mechanism_v067/P2_ref74523/formchk_lmod"
export LMOD_CACHE_DIR="${WS}/mechanism_v067/P2_ref74523/formchk_lmod"
export XDG_CACHE_HOME="${LMOD_CACHE_DIR}/xdg"
mkdir -p "${XDG_CACHE_HOME}"
module --ignore_cache load Gaussian/16.C.01
for cell in 00 10 01 11; do
  for kind in dft tddft; do
    src="${WS}/mechanism_v067/P2_ref74523/${cell}/${kind}_attempt1/${kind}.chk"
    dst="${src%.chk}.fchk"
    if [[ ! -s "${dst}" ]]; then
      formchk "${src}" "${dst}"
    fi
  done
done
"${PY}" - << 'PY'
import json, subprocess, sys
from pathlib import Path
ws = Path("/data/horse/ws/yali862c-eg_phase2_20261212")
out = Path("/home/h3/yali862c/ExcitationGenesis/phase2_production/reports/mechanism_features_v073")
py = "/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python3"
script = "/home/h3/yali862c/ExcitationGenesis/release_v0.6.6/extract_p01_quantum.py"
jobs = []
for ang in (90, 270):
    for mol in ("D330_A709","D191_A709","D330_A711","D191_A711","D348_A709","D218_A709","D348_A711","D218_A711"):
        name = f"{mol}_a{ang:03d}"
        dft = next(ws.glob(f"mechanism_v*/torsion_dft/{name}/{name}_dft.fchk"))
        td = next(ws.glob(f"mechanism_v*/torsion_tddft/{name}/{name}_tddft.fchk"))
        log = next(ws.glob(f"mechanism_v*/torsion_tddft/{name}/{name}_tddft.log"))
        jobs.append((name, dft, td, log))
cells = {"00":"D330_A709","10":"D191_A709","01":"D330_A711","11":"D191_A711"}
for cell, mol in cells.items():
    name = f"{mol}_relax74523"
    jobs.append((name, ws/f"mechanism_v070/p2_relax74523/{cell}/{name}_dft.fchk", ws/f"mechanism_v070/p2_relax74523_tddft/{cell}/{name}_tddft.fchk", ws/f"mechanism_v070/p2_relax74523_tddft/{cell}/{name}_tddft.log"))
    jobs.append((f"{mol}_fixed74523", ws/f"mechanism_v067/P2_ref74523/{cell}/dft_attempt1/dft.fchk", ws/f"mechanism_v067/P2_ref74523/{cell}/tddft_attempt1/tddft.fchk", ws/f"mechanism_v067/P2_ref74523/{cell}/tddft_attempt1/tddft.log"))
failed = []
for name, dft, td, log in jobs:
    if (out / f"{name}.json").exists():
        print("exists", name)
        continue
    result = subprocess.run([py, script, name, str(dft), str(td), str(log), str(out)], text=True, capture_output=True)
    print(result.stdout.strip())
    if result.returncode:
        failed.append({"name": name, "stderr": result.stderr[-500:]})
        print(result.stderr, file=sys.stderr)
summary = {"schema":"eg-mechanism-features-v073","training_eligible":False,"requested":len(jobs),"failed":failed,"full_xy":"NOT_CERTIFIED","nto":"NOT_COMPUTED"}
(out/"summary.json").write_text(json.dumps(summary, indent=2)+"\n")
if failed:
    raise SystemExit(f"{len(failed)} extractions failed")
PY
