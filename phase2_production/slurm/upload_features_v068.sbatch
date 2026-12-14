#!/bin/bash
#SBATCH --job-name=eg_feat_v068
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=02:00:00
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%j.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%j.err
set -euo pipefail
# Retired by V0.7.6. New Genesis archives go to Quark through release_v0.7.6/upload_quark.py.
echo "Baidu incremental upload is retired. Use release_v0.7.6/upload_quark.py." >&2
exit 1
ROOT=/home/h3/yali862c/ExcitationGenesis
WS=/data/horse/ws/yali862c-eg_phase2_20261212
SRC=${WS}/features_v068
ARCH=${WS}/features_v068_packages/eg_features_v068.tar
rm -rf "${SRC}"
mkdir -p "${SRC}/p01" "$(dirname "${ARCH}")"
cp "${ROOT}/phase2_production/reports/quantum_features_p01/"*.json "${SRC}/p01/"
cp "${ROOT}/phase2_production/reports/p01_oscillator_dipole_check_v067.json" \
   "${ROOT}/phase2_production/reports/mechanism_geometry_v068.json" \
   "${ROOT}/phase2_production/reports/torsion10_independent_v067.json" \
   "${ROOT}/phase2_production/reports/torsion_extra_independent_partial_v067.json" \
   "${SRC}/"
/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python - << 'PY'
import sys
from pathlib import Path
sys.path.insert(0, "/home/h3/yali862c/ExcitationGenesis/release_v0.6")
from package_policy import reject_raw_quantum
root = Path("/data/horse/ws/yali862c-eg_phase2_20261212/features_v068")
files = [path for path in root.rglob("*") if path.is_file()]
if not files:
    raise SystemExit("no features")
for path in files:
    reject_raw_quantum(path, str(path.relative_to(root)))
print("checked", len(files))
PY
tar -C "${SRC}" -cf "${ARCH}" .
sha256sum "${ARCH}" | tee "${ROOT}/phase2_production/reports/features_v068.sha256"
AUTH_SRC=/home/h3/yali862c/.local/state/excitationnexus-baidu-auth/.config/BaiduPCS-Go/pcs_config.json
HOME_COPY=${WS}/features_v068_packages/auth_home
mkdir -p "${HOME_COPY}/.config/BaiduPCS-Go"
cp "${AUTH_SRC}" "${HOME_COPY}/.config/BaiduPCS-Go/pcs_config.json"
export HOME="${HOME_COPY}"
BAIDU=/home/h3/yali862c/software/baidupcs-v4.0.2-test/BaiduPCS-Go-v4.0.2-linux-amd64/BaiduPCS-Go
"${BAIDU}" mkdir /HPC_molecule_backup/ExcitationGenesis/features_v068 || true
"${BAIDU}" upload "${ARCH}" "${ROOT}/phase2_production/reports/features_v068.sha256" /HPC_molecule_backup/ExcitationGenesis/features_v068
"${BAIDU}" ls /HPC_molecule_backup/ExcitationGenesis/features_v068 > "${ROOT}/phase2_production/reports/features_v068_baidu_ls.txt"
