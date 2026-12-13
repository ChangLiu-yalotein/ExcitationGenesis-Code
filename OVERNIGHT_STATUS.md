# Overnight status, 2026-12-13

`training_eligible` remains false. Root order is not state tracking. Fixed-core contrasts are not a pure-electronic decomposition.

## Jobs left running

- `43523447`: 80-point B3LYP plus CAM-B3LYP. Not resubmitted. At this report, 16 tasks had completed and 64 were still running.
- `43520532`: historical overlap. Still running. Its unfiltered `production_1000_v068.json`, if created, is moved aside by `43525622` and must not be submitted.
- `43509015_80`: `EGV04B_004`. Still running.
- `43520530_2`: finished. `D218_A711` near 0 degrees now has a normal TDDFT termination.

## New jobs

- `43525618`: P2 condition B, four endpoints. Dihedral-only relaxation from the finished shared-core geometries. The fixed-core jobs are condition A and were not repeated. The old `D330_A709` 74.523 degree job was not reused, because it did not start from that fixed-core geometry.
- `43525619`: exact 0 degree restarts for `D191_A711` and the four P3 near-zero endpoints. Existing calculations were kept.
- `43525620`: prepared the 104.523 degree P2 core inputs only. No Gaussian job was submitted for that reference.
- `43525621`: waits for `43523447`, then writes `torsion_v070_after_43523447.json`.

## Interactions already admitted

These use only endpoints with normal termination, a held dihedral, one S1-S5 block, and a length-gauge check. Angles are the actual final values.

| Panel | Nominal | Angle spread | I(E0) / eV | I(S1) / eV | I(f, S1) |
| --- | --- | --- | --- | --- | --- |
| P2 | 0 | 0.0497 deg | -0.3353 | +0.4921 | +0.0219 |
| P2 | 90 | 0.00021 deg | -0.0036 | +0.4326 | +0.0018 |
| P3 | 0 | 0.0999 deg | +0.0215 | +0.2391 | +0.0044 |
| P3 | 90 | 0.00019 deg | +0.0154 | -0.0053 | +0.0002 |

P2 90 degree S1 oscillator strengths are 0.0007, 0.0008, 0.0001, and 0.0020. P2 near 0 degrees is not strictly coplanar. P3 near 0 degrees lies at about ±0.05 degrees, so its interaction is also not a strict coplanar result.

The shared 74.52313083991307 degree core gives I(S1)=+0.0031 eV. Condition B is the comparison still running.

## Not delivered

- Full 96-point DFT/TDDFT table.
- NTO, hole-electron, Full XY, and fragment CT. No verified X/Y masks were available, and the certified Multiwfn path needs a DFT fchk that these mechanism directories do not have.
- Historical coverage and the V069 shortlist. `select_production.py` passed its five local tests, but it was not run.
- Baidu upload beyond the existing `features_v068` package.
- Workspace expiry was not re-queried. The scratch filesystem had about 7.4P free.

Snapshot: `phase2_production/reports/torsion_v070_snapshot.json`.
