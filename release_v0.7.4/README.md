# V0.7.4 Wave payload extraction (read-only)

Purpose: eliminate the current scalar-only output bottleneck. Export actually present FCHK numerical arrays and signed, sparse Gaussian printed amplitudes per root. Does not launch Gaussian, edit CHK, assign electronic-state identity, or certify scientific labels.

## Run

Python 3.10+ and NumPy. Extract this package into a new release folder in HOME. Test:

```bash
python test_wave_payload.py
```

Use the actual, matched, completed DFT and TDDFT files from a certified attempt registry. Do not select the first wildcard match. Each output must be a new directory on WS:

```bash
python extract_wave_payload.py --fchk "$DFT_FCHK" --out "$WS/wave_payload_v074/$CALC_ID/b3lyp"
python extract_wave_payload.py --fchk "$TD_FCHK" --td-log "$TD_LOG" --roots 5 --out "$WS/wave_payload_v074/$CALC_ID/cam_b3lyp"
```

Do the first 3 actual records concurrently (D191_A711 90°, D191_A711 fixed 74.523°, D218_A711 90°), cross-check against the mature Nexus reader and independently verify actual geometry, charge/multiplicity, method, basis, checkpoint ancestry, restricted closed-shell convention and root identity. If compatible, extend to the 24 mechanism records and all eligible FCHK stages; new protocols require their own scientific QA. No automatic task submission is provided.

## Output

- `wave_payload.npz`: actual FCHK numerical fields (native ordering, bohr coordinates, hartree orbital energies; MO and packed matrix storage is unchanged), AO-to-atom and AO-to-shell maps when shell records are available. Each printed root contains signed X-like and Y-like rows, independent sparse masks as occupied/virtual 1-based Gaussian indices, and original coefficient tokens. Explicit printed zeros are preserved. Missing rows are not observed zeroes. A failed arrow parse does not invalidate the independent FCHK payload.
- `catalog.json`: source hashes, field dimensions and dtypes, missing fields, printed coverage and sums of squares, clear non-certified status. A failed printed response has an explicit reason.

The native FCHK coefficient ordering, shell ordering, packed density interpretation, overlap, SCF density physical checks and source geometry must be verified before derived populations, NTO or fragment CT. Overlap is stored only if actually present; reconstruct using existing validated first-project algorithm if not. `Excited state densities` and `ETran` numeric arrays are preserved without interpretation. Do not treat them as certified transition densities. This script uses no threshold or spin normalization assumption. To feed `response_bounds.py`, verify the actual printed coefficient threshold and precision first and build independent masks from sparse indices. Gaussian arrow conventions must be checked against the first-project parser. It deliberately refuses unsupported arrow/index conventions and repeated roots. This is not exact Full XY.

## Tests and limitations

Five synthetic fixture tests passed locally. No live Gaussian FCHK/LOG pairs were available in the local sample archives; real-data compatibility and scientific QA remain on the server. Original sample `printed_xy.npz` records already preserve sparse X/Y indices and weights, with `exact_xy=false`; use them as a compatibility reference, not as the new endpoint's response. This package preserves raw numerical payloads rather than pretending to calculate NTO, K234, densities or atom-pair Omega. Use the existing Nexus mature algorithms for these derived fields after verification. Do not recompute wavefunctions merely to run this extractor.

Large NPZ payloads stay WS. Only QA-passed, selected derived features go to Baidu, per AGENTS.md. Do not transfer raw checkpoints or use this as a training-admission gate. Preserve original sources and failure records.
