#!/bin/bash
#SBATCH --job-name=eg_v05_tarup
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
STAGE=/data/horse/ws/yali862c-eg_phase2_20261212/backup_v05_20261213/files
ARCH=/data/horse/ws/yali862c-eg_phase2_20261212/backup_v05_20261213/v05_finished.tar
REMOTE=/HPC_molecule_backup/ExcitationGenesis/v05_closeout_20261213
if [ ! -d "${STAGE}/quantum_v05" ]; then
  echo "hardlink stage missing" >&2
  exit 1
fi
find "${STAGE}" -type f -name 'EGV04B_004*' -print | grep -q . && { echo "running molecule present" >&2; exit 1; }
tar -C "${STAGE}" --exclude='fort.7' -cf "${ARCH}" .
sha256sum "${ARCH}" | tee /home/h3/yali862c/ExcitationGenesis/phase2_production/reports/v05_finished_tar.sha256
"${BAIDU}" upload "${ARCH}" "${REMOTE}"
"${BAIDU}" ls "${REMOTE}" > /home/h3/yali862c/ExcitationGenesis/phase2_production/reports/v05_baidu_ls.txt
