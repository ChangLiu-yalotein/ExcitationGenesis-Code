#!/bin/bash
#SBATCH --job-name=eg_v05_baidu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=08:00:00
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%j.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%j.err
set -euo pipefail
# Retired by V0.7.6. New Genesis archives go to Quark through release_v0.7.6/upload_quark.py.
echo "Baidu incremental upload is retired. Use release_v0.7.6/upload_quark.py." >&2
exit 1
export BAIDUPCS_GO_CONFIG_DIR=/home/h3/yali862c/.local/state/excitationnexus-baidu-auth/.config/BaiduPCS-Go
BAIDU=/home/h3/yali862c/software/baidupcs-v4.0.2-test/BaiduPCS-Go-v4.0.2-linux-amd64/BaiduPCS-Go
ROOT=/data/horse/ws/yali862c-eg_phase2_20261212
STAGE=${ROOT}/backup_v05_20261213/files
MANIFEST=/home/h3/yali862c/ExcitationGenesis/phase2_production/reports/v05_backup_manifest.sha256
REMOTE=/HPC_molecule_backup/ExcitationGenesis/v05_closeout_20261213
mkdir -p "${STAGE}"
/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python - << PY
import os
from pathlib import Path
manifest = Path("${MANIFEST}")
stage = Path("${STAGE}")
linked = 0
for line in manifest.read_text().splitlines():
    if not line.strip():
        continue
    path = line.split("  ", 1)[1]
    if "EGV04B_004" in path:
        raise SystemExit("running molecule leaked into manifest")
    src = Path(path)
    rel = src.relative_to("${ROOT}")
    dest = stage / rel
    dest.parent.mkdir(parents=True, exist_ok=True)
    if not dest.exists():
        os.link(src, dest)
        linked += 1
print("linked", linked)
PY
"${BAIDU}" upload "${STAGE}" "${REMOTE}"
"${BAIDU}" ls "${REMOTE}" > /home/h3/yali862c/ExcitationGenesis/phase2_production/reports/v05_baidu_ls.txt
