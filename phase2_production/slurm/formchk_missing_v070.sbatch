#!/bin/bash
#SBATCH --job-name=eg_formchk_v070
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=06:00:00
#SBATCH --array=0-5
#SBATCH --output=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.out
#SBATCH --error=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/%x_%A_%a.err
set -euo pipefail
LIST=/home/h3/yali862c/ExcitationGenesis/phase2_production/reports/formchk_missing_v070.txt
LOG=/home/h3/yali862c/ExcitationGenesis/phase2_production/logs/formchk_missing_v070_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}.tsv
module load Gaussian/16.C.01
: > "${LOG}"
n=0
ok=0
fail=0
while IFS= read -r chk; do
  [[ -n "${chk}" ]] || continue
  if (( n % 6 != SLURM_ARRAY_TASK_ID )); then
    n=$((n+1))
    continue
  fi
  n=$((n+1))
  fchk="${chk%.chk}.fchk"
  if [[ -s "${fchk}" ]]; then
    printf 'SKIP\t%s\n' "${chk}" >> "${LOG}"
    continue
  fi
  if formchk "${chk}" "${fchk}"; then
    ok=$((ok+1))
    printf 'OK\t%s\n' "${fchk}" >> "${LOG}"
  else
    fail=$((fail+1))
    rm -f "${fchk}"
    printf 'FAIL\t%s\n' "${chk}" >> "${LOG}"
  fi
done < "${LIST}"
printf 'DONE ok=%s fail=%s\n' "${ok}" "${fail}"
