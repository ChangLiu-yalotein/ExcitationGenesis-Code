#!/bin/bash
#SBATCH --job-name=eg_hole_gate
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:20:00
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A.err
set -euo pipefail
PY=/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python
"${PY}" /home/h3/yali862c/ExcitationGenesis/phase2_production/scripts/gate_expand_hole.py
