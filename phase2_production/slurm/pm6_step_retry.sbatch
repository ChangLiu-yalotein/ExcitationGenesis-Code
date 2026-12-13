#!/bin/bash
#SBATCH --job-name=eg_pm6_steps
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --array=1-7
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.err
set -euo pipefail
MOL=$(sed -n "${SLURM_ARRAY_TASK_ID}p" /home/h3/yali862c/ExcitationGenesis/phase2_production/reports/v06_pm6_step_retry.txt)
SRC=/data/horse/ws/yali862c-eg_phase2_20261212/quantum_v05/pm6/${MOL}
WORK=/data/horse/ws/yali862c-eg_phase2_20261212/quantum_v06/pm6_steps/${MOL}
mkdir -p "${WORK}/scratch" "${WORK}/lmod_cache" "${WORK}/xdg"
export GAUSS_SCRDIR="${WORK}/scratch" LMOD_CACHE_DIR="${WORK}/lmod_cache" XDG_CACHE_HOME="${WORK}/xdg"
module --ignore_cache load Gaussian/16.C.01
/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python - << PY
import sys
sys.path.insert(0, "/home/h3/yali862c/ExcitationGenesis/release_v0.6")
from geometry_from_log import last_orientation, write_opt_gjf
from pathlib import Path
text = Path("${SRC}/${MOL}_pm6.log").read_text(errors="replace")
if "Number of steps exceeded" not in text:
    raise SystemExit("not an optimization-step failure")
atoms = last_orientation(text)
write_opt_gjf(
    Path("${WORK}/${MOL}_pm6.gjf"), atoms, "${MOL}", "${WORK}/${MOL}_pm6.chk",
    "#p PM6 Opt(MaxCycles=512,CalcFC) NoSymm",
    "${MOL} one PM6 restart from the last orientation after the step limit",
    8, "16GB")
PY
cd "${WORK}"
g16 < "${MOL}_pm6.gjf" > "${MOL}_pm6.log"
grep -q "Normal termination" "${MOL}_pm6.log"
grep -q "Stationary point found" "${MOL}_pm6.log"
