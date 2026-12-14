# Overnight status, 2026-12-14

`training_eligible` remains false. Root order is not state tracking. Same-angle fixed-core contrasts are not a pure-electronic decomposition. Completed Gaussian jobs were not resubmitted.

## Finished mechanism calculations

The queue no longer holds ExcitationGenesis mechanism arrays. The four running `liu-speedup` jobs belong to the first project and were left untouched.

- `43523447` finished. All 96 torsion points passed termination, held-angle, unique S1-S5, and length-gauge checks. The 24 root-order quartets are in `phase2_production/reports/mechanism_analysis_v070.json`, with the point table in `torsion_v070_after_43523447.json`.
- `43525618` finished. P2 condition B keeps the shared dihedral 74.52313083991307° and releases the other Cartesian core constraints.
- `43525619` finished. Exact 0° restarts for `D191_A711` and the four P3 near-zero endpoints.
- `43525620` prepared the 104.523° P2 fixed-core inputs only. No Gaussian job was submitted for that reference.
- `43525621` and `43525622` finished. The unfiltered `production_1000_v068_unfiltered_DO_NOT_SUBMIT.json` must not be submitted.

## 24 torsion quartets

I(S1) below is the root-order interaction of the lowest vertical excitation, in eV. The 180° rows sit on both sides of ±180°. Their raw spreads of about 359.90° are a branch cut; the circular spreads are about 0.10°.

| Panel | Nominal | Raw spread / deg | I(E0) / eV | I(S1) / eV | I(f, S1) |
| --- | ---: | ---: | ---: | ---: | ---: |
| P2 | 0 | 0.04972 | -0.3353 | +0.4921 | +0.0219 |
| P2 | 30 | 0.05006 | -0.0019 | +0.2813 | -0.0033 |
| P2 | 60 | 0.00077 | +0.0276 | +0.3029 | +0.0023 |
| P2 | 90 | 0.00021 | -0.0036 | +0.4326 | +0.0018 |
| P2 | 120 | 0.00014 | -0.0170 | +0.3806 | -0.0125 |
| P2 | 150 | 0.05004 | -0.1152 | +0.4045 | -0.0149 |
| P2 | 180 | 359.89972 | -0.0330 | -0.1379 | +0.0063 |
| P2 | 210 | 0.10021 | -0.0709 | +0.2187 | -0.0026 |
| P2 | 240 | 0.05027 | +0.0015 | +0.2573 | -0.0137 |
| P2 | 270 | 0.00022 | -0.0035 | +0.4328 | +0.0019 |
| P2 | 300 | 0.00036 | +0.0278 | +0.3020 | +0.0023 |
| P2 | 330 | 0.04983 | +0.3254 | +0.1719 | +0.0748 |
| P3 | 0 | 0.09991 | +0.0215 | +0.2391 | +0.0044 |
| P3 | 30 | 0.10031 | +0.2882 | +0.1097 | +0.0661 |
| P3 | 60 | 0.00024 | +0.0189 | +0.0096 | -0.0025 |
| P3 | 90 | 0.00019 | +0.0154 | -0.0053 | +0.0002 |
| P3 | 120 | 0.00045 | +0.0541 | +0.0836 | +0.0070 |
| P3 | 150 | 0.05004 | -0.0131 | +0.2651 | -0.0212 |
| P3 | 180 | 359.90022 | +0.0039 | +0.0054 | +0.0013 |
| P3 | 210 | 0.09989 | +0.0527 | -0.3574 | -0.0499 |
| P3 | 240 | 0.00026 | -0.0215 | -0.0814 | -0.0098 |
| P3 | 270 | 0.00017 | +0.0154 | -0.0068 | +0.0002 |
| P3 | 300 | 0.00019 | +0.0040 | +0.0017 | +0.0101 |
| P3 | 330 | 0.04989 | +0.2388 | -0.2357 | -0.0843 |

## Same angle, 74.52313083991307°

Both arms use this exact reference dihedral. `D330_A709` did not move under condition B because its fixed-core geometry was already stationary under that dihedral.

| Condition | I(E0) / eV | I(S1) / eV | I(f, S1) |
| --- | ---: | ---: | ---: |
| A, shared 23-atom core | +0.0119 | +0.0031 | -0.0002 |
| B, dihedral only | +0.0134 | +0.0020 | +0.0001 |

Delta I(S1) = I_dihedral_relaxed - I_fixed = -0.0011 eV. This is a response difference at one reference angle and one conformer branch. It is not a unique electronic-versus-geometry decomposition, and it does not by itself explain the near-0° interaction of +0.4921 eV.

## Exact 0° sensitivity

Every tested S1 shift is at most 0.0004 eV. P2 I(S1) changes from +0.4921 eV to +0.4917 eV, and I(E0) from -0.3353 eV to -0.3357 eV. The -0.335 eV ground-state interaction is therefore not explained by the 0.05° offset. P3 exact-0 spread is 0.00011°, and I(S1) stays +0.2390 eV.

## History overlap

The specified 76,992 historical IDs have complete connectivity coverage: 54,671 consistent recorded graphs and 22,321 stereo-unresolved or variant records. Source errors: 0. Full JSONL files remain on the workspace (`history_overlap_v068`, about 353 MB) and are not committed.

Of 52,097 candidates, the product graphs split as 51,866 with no match in that scope, 165 exact recorded-graph matches, and 66 connectivity matches with unresolved or different stereo. There are 6,515 edit groups, all with more than one partner. A graph match is not protocol compatibility.

## 1000-molecule gate

Blocked. Excluding the backup tree, 1,127 GJF directories exist and only 20 have `provenance.json`. A 20-hash list was generated and then deleted, because it is not an all-attempt index. `select_production.py` was not run. No PM6 production array was submitted.

## Three failed DFT tasks

- `43509015_15`, `EGV03_039`: DFT input was never written. The v05 extractor expected Standard orientation. This PM6 log has only Input orientation, so a distance-matrix line beginning with element `S` was parsed as an atomic number. The DFT directory has no completed calculation.
- `43509015_24`, `EGV03_048`: the same Input-orientation parser failure.
- `43509015_80`, `EGV04B_004`: B3LYP reached step 432 of 432, then link 9999 terminated. The 42 MB checkpoint remains at `quantum_v05/dft/EGV04B_004/EGV04B_004_dft.chk`. TDDFT was not started. The checkpoint was not overwritten.

The two missing DFT stages were not resubmitted in this sync. They still need new inputs from `final_opt` in `release_v0.6.7/eg_audit.py`, written beside the finished PM6 logs.

## Feature extraction

`43563080` completed with exit 0. All 447 DFT and TDDFT checkpoints that lacked a nonempty FCHK now have one. Backup copies were excluded, and the original CHK files were only read. NTO, hole-electron, Full XY, and fragment CT are still not certified: a formatted checkpoint is not a verified response matrix.

## Workspace

- `eg_phase2_20261212`: created Sat Dec 12 21:03:14 2026, expires Mon Jan 11 19:03:11 2027, about 28 days 12 hours remaining, 10 extensions available.
- Scratch `/data/horse`: 23P, 15P used, 7.4P free.
- Raw CHK, FCHK, LOG, and GJF stay on the workspace. No new Baidu upload was made in this sync. The existing `features_v068` package is unchanged.
