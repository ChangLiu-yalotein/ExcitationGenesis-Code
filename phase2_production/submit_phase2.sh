#!/bin/bash
# Submit the Phase 2 production jobs. Does not submit new Gaussian SCF/TDDFT jobs.
set -euo pipefail
ROOT=/home/h3/yali862c/ExcitationGenesis
mkdir -p "${ROOT}/phase2_production/logs" "${ROOT}/phase2_production/reports" "${ROOT}/phase2_production/gates"
mkdir -p /data/horse/ws/yali862c-eg_phase2_20261212/tmp
cd "${ROOT}"
GENOME=$(sbatch --parsable phase2_production/slurm/genome.sbatch)
SCALARS=$(sbatch --parsable phase2_production/slurm/scalars.sbatch)
PROV=$(sbatch --parsable phase2_production/slurm/provenance.sbatch)
FORMCHK=$(sbatch --parsable phase2_production/slurm/formchk_p2.sbatch)
cat > "${ROOT}/OVERNIGHT_STATUS.md" << EOF
# ExcitationGenesis Phase 2.0 overnight status

Submitted from commit $(git rev-parse HEAD).

Writable workspace: /data/horse/ws/yali862c-eg_phase2_20261212
The older density workspace is mounted read-only and is not used for new files.

| Job | Slurm ID | State |
| --- | --- | --- |
| Chemical genome, edit registry, atlas counts | ${GENOME} | submitted |
| S1-S5 scalar extraction, 40 chunks, 6 at a time | ${SCALARS} | submitted |
| Provenance cap-8/cap-64 audit | ${PROV} | submitted |
| P2 TDDFT formchk and gated Multiwfn | ${FORMCHK} | submitted |
| New Gaussian SCF/TDDFT | none | blocked until provenance_audit.py writes the gate |

Running ExcitationNexus jobs were not cancelled or modified.
Historical Baidu uploads already in the queue were not duplicated.
EOF
echo "GENOME ${GENOME}"
echo "SCALARS ${SCALARS}"
echo "PROV ${PROV}"
echo "FORMCHK ${FORMCHK}"
