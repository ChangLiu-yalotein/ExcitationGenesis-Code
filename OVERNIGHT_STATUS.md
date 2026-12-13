# ExcitationGenesis Phase 2.2 status

Updated after the ten-hour check. All Phase 2.1 Slurm jobs had already finished; none were still running.

Writable workspace: `/data/horse/ws/yali862c-eg_phase2_20261212`

| Branch | State |
| --- | --- |
| Chemical genome V1 | Finished, job 43497437, exit 0. 1,917 genes and 21,856 occurrences. |
| S1-S5 scalars | Finished, job 43497438, 40/40 chunks, exit 0. Coverage audit is submitted separately. |
| Provenance | Finished, job 43497439. One cross-fragment case, D183_A711. 161 legacy mismatches. |
| P2 formchk | Finished, job 43497440. Four CAM-B3LYP fchks. |
| P2 hole-electron | Finished, job 43497471. Twenty outputs exist. Parser v1 read them as null. |
| 100/500 expansion | Blocked by job 43497472. Not resubmitted. |
| Same-site quartet atlas | Finished, job 43497473. Two complete Tier C quartets. P2 and P3 pilot interactions match. |
| New Gaussian SCF/TDDFT | Not submitted. |

Phase 2.2 parser `multiwfn_hole_electron_v2` rereads the existing twenty outputs and does not rerun them. The historical 0.05 gate still fails. Reparsed S1 interactions are about -0.160 Å for D and +0.118 eV for Coulomb, against historical -0.090 Å and -0.039 eV. The Coulomb sign difference is a protocol discrepancy, not a state assignment.

Grid qualities 1 and 3 are a separate P2 S1 job. Context responses for the certified F/OMe edits are a separate job. Neither job expands excited-state analysis to 100 molecules.

Submitted 2026-12-13: eg_context 43504588 (2 CPU, 8 GB, 1 h) and eg_grid_p2 43504589 (4 CPU, 16 GB, 3 h).
