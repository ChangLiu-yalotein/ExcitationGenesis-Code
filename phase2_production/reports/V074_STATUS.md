# V0.7.4 status

Baseline before this round: `fac670d560f7821e66ed2608ecfc8c6d71555374`.

`training_eligible` remains false. NTO cubes, hole-electron indices, and Full XY are not certified.

## Jobs left running

| Job | What | State at submission of the follow-up |
| --- | --- | --- |
| 43563822 | P2 hop 2, 80 to 85 and 85 to 80, 8 tasks | running |
| 43563823 | P2 hop 3, afterok 43563822 | pending on the whole hop-2 array |
| 43563825 | PM6 `EGV074_0001` to `EGV074_1000`, array `%40` | running |
| 43563970 | wave-payload continuation plus bulk FCHK arrays | resubmitted after 43563931 was cancelled |
| 43563989 | Multiwfn NTO eigenvalues, states 1-5, three CAM-B3LYP logs | running; the log path is repeated after every return |

The four `liu-speedup-2` jobs were not changed.

## Wave payload

Job `43563824` failed after the three requested pilots because 270 degree files are under `mechanism_v068`, not `mechanism_v067`. The six catalogs below were written and were not recomputed.

| Record | Level | Atoms | Basis | Alpha MO coefficients | SCF density | AO to atom | Printed X/Y |
| --- | --- | --- | --- | --- | --- | --- | --- |
| D191_A711 90 deg | B3LYP | 42 | 439 | 192721 | 96580 | 439 | none, DFT FCHK |
| D191_A711 90 deg | CAM-B3LYP | 42 | 439 | 192721 | 96580 | 439 | S1 2064/978 through S5, 33418 pairs, exact_xy false |
| D191_A711 fixed 74.523 | B3LYP | 42 | 439 | 192721 | 96580 | 439 | none |
| D191_A711 fixed 74.523 | CAM-B3LYP | 42 | 439 | 192721 | 96580 | 439 | S1 2.511 eV, 3191/2219 |
| D218_A711 90 deg | B3LYP | 42 | 443 | 196249 | 98346 | 443 | none |
| D218_A711 90 deg | CAM-B3LYP | 42 | 443 | 196249 | 98346 | 443 | S1 2.6544 eV, 1945/893, 34782 pairs |

MO order and packed density order are unchanged. Printed rows are sparse masks. `sum_squares_X` is about 0.50, not a certified complete response. Excited-state density blocks stay raw.

## NTO and hole-electron

`43563932` runs Multiwfn main function 18, subfunction 6, states 1-5, on the three CAM-B3LYP logs. That can produce printed NTO eigenvalues only.

Hole-electron analysis was not started. It needs Multiwfn 18/1 and a real-space grid. Until that grid exists, D, Sr, Sm, H_CT, t, HDI, EDI, and J stay uncertified. The historical Coulomb discrepancy, -0.03906 eV versus +0.118462 eV, stays isolated.

## Production gate

`attempt_index_v074.json`: 1143 non-backup GJF directories joined, 0 unjoined, 522 attempted enumeration IDs, 514 unique hashes. `select_production.py` wrote 1000 records in 225 edit groups. `before_protocol_reuse` is still `UNVERIFIED`, so these PM6 runs are not training data and do not reuse a historical Gaussian checkpoint.

## Not submitted

- Independent acceptor panel. The certified atlas has one same-site acceptor pair, A709/A711, and two complete historical quartets. Both quartets share that pair. No new Gaussian panel was invented.
- EGV04B_004 restart. The B3LYP opt stopped at step 432 with maximum force 0.018834 versus 0.000450, then link 9999. The checkpoint is not a stationary point. A blind restart was not submitted.
- 104.523 degree second core.
- Baidu upload. Raw wavefunctions stay on WS.

## Rotation

Hop 2 and hop 3 still rotate the distance-separated side inherited from the finished previous hop. Certified chemical topology has not replaced that rule yet.


`43563931` was cancelled. It pre-created output directories, and the extractor refuses an existing directory. `43563932` sent the log path before the Multiwfn menu and hit end-of-file. Neither wrote a certified NTO or a new catalog.

## First real NTO eigenvalue

`D191_A711` at 90 degrees, CAM-B3LYP lowest root, Multiwfn 18/6 from job `43563971` before it stopped on the second state:

- Highest NTO pair: 0.998845
- Sum of the printed eigenvalues: 1.000194
- Top-pair coverage of that sum: 0.99865
- Excitation coefficient square sum: 0.500117
- De-excitation square sum: -0.000118

This is one root, not a tracked state, and not a hole-electron analysis. The raw log is `nto_D191_A711_a090_s1_multiwfn.log`.
