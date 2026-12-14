# V0.7.3 status, 2026-12-14

`training_eligible` remains false. Root order is not electronic-state identity. The 1000-molecule list was not submitted.

## Direction

The recomputed 90 and 270 degree quartets already use F to OMe and A709 to A711:

- P2: D330 to D191. I = y(D191_A711) - y(D191_A709) - y(D330_A711) + y(D330_A709).
- P3: D348 to D218, with the same acceptor order.

At 90 degrees, P2 gives I(S1)=+0.4326 eV and I(S2)=+0.4652 eV, so I(S1+S2)=+0.8978 eV. P3 gives I(S1)=-0.0053 eV and I(S2)=+0.0034 eV, so I(S1+S2)=-0.0019 eV. The two lowest roots add rather than cancel, which a pure S1/S2 label swap inside one closed subspace would not do. This is still a root-order statement. The 270 degree pattern is the same sign structure. Original records were not overwritten. See `direction_standardized_v073.json`.

## D191_A711

The fixed-core S1 root is 2.511 eV. The independent 90 degree torsion root is 2.8794 eV. The difference is +0.3684 eV. These are different constraints, not one continuous path.

`43563670` is the first hop of both directions for all four P2 endpoints: 74.523 to 80 degrees from the finished dihedral-only geometries, and 90 to 85 degrees from the finished nominal-90 geometries. Eight DFT optimizations and their TDDFT follow-ups are in that array. The next angles wait for these optimized geometries. The 24-step budget is not all submitted at once, because later steps would not be continuations.

## Reuse

`EGV03_039` and `EGV03_048` already have normal B3LYP stationary points and normal CAM-B3LYP TDDFT terminations under `quantum_v06`. Lineage marks both geometry handoffs verified. They were not recomputed. `EGV04B_004` remains the unfinished step-432 checkpoint and was not restarted.

## Features

`43563671` extracts the certified scalar and orbital channel for the 16 torsion endpoints at 90 and 270 degrees, the four dihedral-only 74.523 degree endpoints, and the four fixed-core endpoints. It converts the eight fixed-core checkpoints that the earlier suffix filter missed. NTO, hole-electron, Full XY, and K234 are not claimed by this extractor.

## Not done

No independent acceptor-family quartet was submitted. No 1000-molecule PM6 array was submitted. The D/J Coulomb discrepancy remains uncertified and is not used as a mechanism result.
