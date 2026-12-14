#!/bin/bash
#SBATCH --job-name=eg_wave_v074
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=03:00:00
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%j.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%j.err
set -euo pipefail
PY=/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python3
ROOT=/home/h3/yali862c/ExcitationGenesis
WS=/data/horse/ws/yali862c-eg_phase2_20261212
"${PY}" "${ROOT}/release_v0.7.4/test_wave_payload.py"
"${PY}" - << 'PY'
import json, subprocess
from pathlib import Path
ws = Path("/data/horse/ws/yali862c-eg_phase2_20261212")
out = ws / "wave_payload_v074"
py = "/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python3"
script = "/home/h3/yali862c/ExcitationGenesis/release_v0.7.4/extract_wave_payload.py"
pilot = [
    ("D191_A711_a090",
     ws/"mechanism_v067/torsion_dft/D191_A711_a090/D191_A711_a090_dft.fchk",
     ws/"mechanism_v067/torsion_tddft/D191_A711_a090/D191_A711_a090_tddft.fchk",
     ws/"mechanism_v067/torsion_tddft/D191_A711_a090/D191_A711_a090_tddft.log"),
    ("D191_A711_fixed74523",
     ws/"mechanism_v067/P2_ref74523/11/dft_attempt1/dft.fchk",
     ws/"mechanism_v067/P2_ref74523/11/tddft_attempt1/tddft.fchk",
     ws/"mechanism_v067/P2_ref74523/11/tddft_attempt1/tddft.log"),
    ("D218_A711_a090",
     ws/"mechanism_v067/torsion_dft/D218_A711_a090/D218_A711_a090_dft.fchk",
     ws/"mechanism_v067/torsion_tddft/D218_A711_a090/D218_A711_a090_tddft.fchk",
     ws/"mechanism_v067/torsion_tddft/D218_A711_a090/D218_A711_a090_tddft.log"),
]
def run(calc, dft, td, log):
    for label, fchk, extra in (("b3lyp", dft, []), ("cam_b3lyp", td, ["--td-log", str(log), "--roots", "5"])):
        dest = out / calc / label
        if (dest / "catalog.json").exists():
            print("exists", dest)
            continue
        subprocess.run([py, script, "--fchk", str(fchk), "--out", str(dest), *extra], check=True)
for item in pilot:
    for path in item[1:]:
        if not path.is_file():
            raise SystemExit(f"missing certified source {path}")
    run(*item)
rest = []
for ang in (90, 270):
    for mol in ("D330_A709","D191_A709","D330_A711","D191_A711","D348_A709","D218_A709","D348_A711","D218_A711"):
        name = f"{mol}_a{ang:03d}"
        dfts=list(ws.glob(f"mechanism_v067/torsion_dft/{name}/{name}_dft.fchk"))
        tds=list(ws.glob(f"mechanism_v067/torsion_tddft/{name}/{name}_tddft.fchk"))
        logs=list(ws.glob(f"mechanism_v067/torsion_tddft/{name}/{name}_tddft.log"))
        if not (len(dfts)==len(tds)==len(logs)==1):
            raise SystemExit(f"source not unique for {name}")
        rest.append((name, dfts[0], tds[0], logs[0]))
cells = {"00":"D330_A709","10":"D191_A709","01":"D330_A711","11":"D191_A711"}
for cell, mol in cells.items():
    name = f"{mol}_relax74523"
    rest.append((name,
        ws/f"mechanism_v070/p2_relax74523/{cell}/{name}_dft.fchk",
        ws/f"mechanism_v070/p2_relax74523_tddft/{cell}/{name}_tddft.fchk",
        ws/f"mechanism_v070/p2_relax74523_tddft/{cell}/{name}_tddft.log"))
    rest.append((f"{mol}_fixed74523",
        ws/f"mechanism_v067/P2_ref74523/{cell}/dft_attempt1/dft.fchk",
        ws/f"mechanism_v067/P2_ref74523/{cell}/tddft_attempt1/tddft.fchk",
        ws/f"mechanism_v067/P2_ref74523/{cell}/tddft_attempt1/tddft.log"))
for item in rest:
    run(*item)
print(json.dumps({"schema":"eg-wave-payload-v074","pilot":[p[0] for p in pilot],"records":len(rest),"nto":"NOT_COMPUTED","training_eligible":False}))
PY
