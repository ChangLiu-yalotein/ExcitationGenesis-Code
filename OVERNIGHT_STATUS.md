# ExcitationGenesis Phase 2.0 overnight status

Submitted from commit dd6624f1b039734db279a091306e3dad3476c127.

Writable workspace: /data/horse/ws/yali862c-eg_phase2_20261212
The older density workspace is mounted read-only and is not used for new files.

| Job | Slurm ID | State |
| --- | --- | --- |
| Chemical genome, edit registry, atlas counts | 43497437 | submitted |
| S1-S5 scalar extraction, 40 chunks, 6 at a time | 43497438 | submitted |
| Provenance cap-8/cap-64 audit | 43497439 | submitted |
| P2 TDDFT formchk and gated Multiwfn | 43497440 | submitted |
| New Gaussian SCF/TDDFT | none | blocked until provenance_audit.py writes the gate |

Running ExcitationNexus jobs were not cancelled or modified.
Historical Baidu uploads already in the queue were not duplicated.
