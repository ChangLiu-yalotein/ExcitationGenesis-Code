# ExcitationGenesis Phase 0 historical archive audit

Date: 2026-12-12. Read-only. No Gaussian job was submitted. No historical file was modified or deleted.

## Workspace

- New audit files: `/data/horse/ws/yali862c-yali862c_density_phase1_20261108/ExcitationGenesis/phase0_audit`
- That workspace was expired on 2026-12-08. It was extended on 2026-12-12. Remaining time after extension: 30 days, expiration 2027-01-11, extensions left: 9.
- Account: `p_carbonnanostructure`. Filesystem: horse.
- `TMPDIR` and `XDG_CACHE_HOME` for this audit were pointed at the workspace `tmp` directory.
- Home was not used for new project output.

## What the large libraries actually are

These are different collections. They must not be added together.

| Collection | Count | What was checked |
| --- | ---: | --- |
| `full_xy_pass_ids.txt` | 76992 | ID list. Every ID parses as `D<number>_A<number>`. 309 donors, 354 acceptors. |
| K234 feature directories | 76992 molecules | Directory count is 76994 because `baidu_receipts` and `baidu_tars` are also directories. This is not a byte-level recount of every CHK. |
| K234 array split | 70000 + 6992 | This is the same 76992 list, not a second chemical library. |
| H7316 / f1753 / Q1160 / REST18387 census | 7274 / 1066 / 1160 / 18387 | Taken from `four_batch_census.json`, finished 2026-11-24. Not re-counted from disk today. |
| PM6 success file `all_pm6_success_ids_18647.txt` | 18647 | Local index only. The 12 pilot IDs are not in this file. |

The Nov 24 census says REST18387 still had 9145 PM6, 9235 DFT and 9877 TDDFT targets unfinished. That census is stale until those directories are recounted.

## Pilot 12

Eleven molecules match the v31 route and have S1-S5 excitation JSON, a normal-termination TDDFT log, PM6/DFT/TDDFT CHK, DFT FCHK, transition-dipole output, and `k234 passed: true`.

Routes, checked from the Gaussian input of each of those eleven:

- DFT: `#p B3LYP/6-31G(d) Opt SCF=Converge=8 NoSymm MaxDisk=80GB`
- TDDFT: `#p CAM-B3LYP/ChkBasis TD(NStates=5,Root=1) Geom=AllCheck Guess=TCheck IOp(6/8=3) IOp(9/40=4) NoSymm`

CHK files are marked `PRESENT_UNVERIFIED` because the audit did not open the binary checkpoint. The TDDFT logs are `VERIFIED` by `Normal termination of Gaussian`.

`D213_A711` is not in `full_xy_pass_ids.txt`. Its workspace contains an empty `pm6` directory. The pipeline log says atom provenance matching failed (20 atoms unmatched) and then refused the calculation. There is no CHK, FCHK, LOG, or excitation JSON to reuse. P1 is therefore not a complete quartet. P2 and P3 are complete at the ID and file level checked here.

## ID-graph cycles

On the 76992 full-XY IDs:

- donor edits at fixed acceptor: 9,431,028 pairs
- acceptor edits at fixed donor: 10,759,943 pairs
- complete 2x2 ID cycles: 1,141,069,850
- donor pairs with at least one complete cycle: 47,541 of 47,586

These cycles overlap. They are not 1.14 billion independent experiments, and they are not yet classified as backbone, substituent, linker, or side-chain edits. Chemical identity for the whole library was not recomputed. Sidecar SMILES were read only for the pilot molecules that have a sidecar.

## What can be reused without new Gaussian

For the eleven complete pilot molecules: S1-S5 scalar excitation labels, oscillator strengths, the stored hole/electron indexes, fragment and IFCT fields in `excitation.json`, K234 density/HOMO/LUMO/ESP channel inventory, and the existing CHK/FCHK.

Lowest-root energies are not automatically the same electronic state. In P2 the stored S1 oscillator strengths are not interchangeable (for example D330_A709 S1 f=0.014 and D191_A711 S1 f=0.0001). No same-state interaction is reported in this audit.

## Minimum new CPU work

Do not resubmit the eleven complete molecules.

The only missing pilot calculation is `D213_A711`, and it should not be submitted until the donor/acceptor atom mapping is fixed. A blind resubmit will hit the same provenance refusal.

Global torsion scans, flexible-side-chain ensembles, solvent, and fixed-core controls were not shown to exist for these twelve molecules. Those remain the candidates for new CPU time after the scalar atlas is stratified.

## Not done

- No fresh checksum of the 76,992 checkpoints.
- No recount of REST18387 completion after 2026-11-24.
- No chemical-edit classification of the full ID graph.
- No same-state tracking across the pilot quartets.
- At the end of the audit, `squeue -u yali862c` showed 86 jobs. A running array named `rest18387_cubes` (job 43168702) is still producing cubes, so the 2026-11-24 REST cube counts are a lower bound, not the live coverage. No job was cancelled or submitted.
