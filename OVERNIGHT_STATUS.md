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

## V0.4 submitted 2026-12-13

The V0.3 queue is empty. PM6 success is 96/100. The four failures are EGV03_030, EGV03_039, EGV03_048 and EGV03_086. 030 and 086 failed while loading the Gaussian module. 039 did not reach a stationary point and then aborted in l9999. 048 stopped with an SCF convergence failure.

Submitted once each, with no further automatic retries:

- 43507762 eg_pm6_retry, four tasks, at most two at once. Module-cache failures use a private LMOD cache. Nonconverged jobs use one new conformer seed and SCF=XQC.
- 43507763 eg_dft_v04, 24 existing stationary PM6 molecules, four of each of the six edit classes, then CAM-B3LYP with five roots.
- 43507764 prepares four unedited before endpoints. Only two edits in the successful PM6 set occur with two different partners.
- 43507765 eg_enum_v04. Independent quotas: add 6000, delete 5000, replace 7000, swap 7000, move 5000, bridge 6000, sidechain 8000, hetero O-to-S 6000. Shortfalls are kept.

Baidu upload is blocked because BaiduPCS-Go is not logged in. Torsion and fixed-core jobs are blocked because the historical P2 Gaussian atom order is not certified. No local quantum files were deleted.

## V0.5 submitted 2026-12-13

All 44 finished DFT/TDDFT jobs passed root-level QA: stationary B3LYP/6-31G(d) geometries, charge 0, multiplicity 1, and CAM-B3LYP roots exactly 1 through 5. Registry: phase2_production/reports/v05_quantum_registry.json.

Both context panels have the same parent-side edit and different partners. They are context-dependent contrasts, not strict double-edit quartets.

Submitted without an artificial concurrency cap:

- 43509015 eg_dft_v05, array 1-80. 72 original PM6, 4 recovered PM6, and 4 unedited before endpoints. Each task uses its own scratch and LMOD cache.
- 43509016 prepares up to 500 new PM6 inputs from the V0.4 library and submits them as one array.
- 43509017 eg_enum_v05. Class quotas sum to 100000 and each class is split equally between D and A. Shortfalls stay empty.

Baidu remains blocked because the client is not logged in. Torsion and fixed-core jobs remain blocked: the historical P2 Gaussian atom order is still not certified. No local quantum files were deleted.

## V0.5 closeout 2026-12-13

The running calculation was left alone: `43509015_80`, molecule `EGV04B_004`, B3LYP optimization then CAM-B3LYP with five roots. It is not part of this closeout.

Checked from the logs, not from the queue state alone:

- PM6 `43509099`: 389/402 have both Normal termination and a stationary point. Seven stopped because the optimization step limit was reached: EGV05_0039, 0057, 0063, 0167, 0265, 0364, 0392. Six never started Gaussian because concurrent jobs collided on the shared Lmod cache: EGV05_0081, 0188, 0201, 0272, 0285, 0308.
- DFT/TDDFT `43509015`: 77 finished molecules have a stationary B3LYP/6-31G(d) geometry and CAM-B3LYP roots 1 through 5. EGV03_039 and EGV03_048 failed before Gaussian because atomic number 16 in the PM6 coordinate table was parsed as the letter S.
- Enumeration `43509515` finished in 9 min 42 s with exit 0. It wrote 52,080 unique candidates, not 100,000. Add and port migration filled their quotas. Heteroatom edits remained 258 and side-chain edits 7,723, the same ceilings as V0.4. Donor-side products 27,096, acceptor-side 24,984.

`archive_overlap` is still UNKNOWN against the 76,992 historical molecules. Registry: `phase2_production/reports/v05_closeout.json`.

BaiduPCS-Go is not logged in: the username is `-` and the quota is 0 bytes. No upload was started and no workspace file was deleted. Checksum job `43513513` is writing `v05_backup_manifest.sha256` for the finished V0.5 files, excluding the still-running `EGV04B_004` directories.
