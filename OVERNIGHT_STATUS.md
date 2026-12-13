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

## V0.3 submitted 2026-12-13

V0.2 pilot QA, read from the Gaussian logs rather than from Normal termination alone:

- PM6 20/20 stationary points, charge 0, multiplicity 1.
- DFT 4/4 stationary points, B3LYP/6-31G(d). The other 16 were not calculated yet.
- TDDFT 4/4, CAM-B3LYP, five roots each.
- All 20 PM6 inputs were regenerated from the canonical SMILES with ETKDGv3 seed 531 and match the submitted coordinates.
- Atom maps: 10 PROVEN_UNIQUE, 10 SYMMETRY_EQUIVALENT. None were assigned by distance. Archive overlap remains UNKNOWN.
- The four finished high-fidelity molecules are all port migrations (move), so they do not yet form an edit-response series.

S1 of the finished TDDFT molecules: EGV02_001 5.3225 eV, EGV02_002 4.2377 eV, EGV02_003 3.4480 eV, EGV02_004 3.8467 eV.

Submitted jobs:

- 43507608 eg_dft_td_rest, array 5-20, at most 4 at once. Each task runs its own DFT then TDDFT.
- 43507609 eg_formchk_v02 for EGV02_001-004.
- 43507610 eg_enum_v03, cap 50000, partner-major assembly.
- 43507611 eg_v03_prep, which queued 43507616 eg_pm6_v03, array 1-100, at most 6 at once.

V0.3 code is in release_v0.3. The frozen 0.1.0 package was not edited. Torsion, fixed-core, D213_A711, hallucination, and Baidu upload were not submitted in this round.
