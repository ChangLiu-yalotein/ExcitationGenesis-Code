# ExcitationGenesis V0.6.7 Fixed-Core Preparation & Binding Audit

## Scope
Read-only source audit and new input preparation. No Slurm submissions, no changes to historical files, no uploads. Python >=3.10, NumPy, RDKit; tested with RDKit 2025.09.4. `eg_audit.py` is the previously validated chronological Gaussian geometry reader. The bundled core plan comes from the actual V0.6.6 P2/P3 frozen molecular graphs. No historical Gaussian logs or checkpoints are bundled.

## 1. Offline regression
```
python test_fixed_core.py
```
Eight actual P2/P3 graph cells were initialized with RDKit and fixed-core MMFF94s. All passed the provisional severe-clash/bond-length checks, had zero core displacement in memory, and had one core assignment in the re-perceived input graph. Eight changed-element negative controls rejected. These are **demo** results, not DFT geometry certification. See `test_results.txt`.

## 2. Recheck server input bindings
Use the exact existing plan and report. Run only on stopped/immutable files:
```
ROOT=/home/h3/yali862c/ExcitationGenesis
WS=/data/horse/ws/yali862c-eg_phase2_20261212
python audit_binding.py \
 --plan "$ROOT/phase2_production/reports/p2_p3_core_plan_v066.json" \
 --binding "$ROOT/phase2_production/reports/gaussian_binding_v066.json" \
 --out "$WS/p2_p3_binding_independent_v067.json"
```
Enumerates automorphisms with uniquify=False, checks heavy bond types and hydrogen counts, checks sidecar core role, compares old core and torsion indices. Fails closed for ambiguous core assignments or cap. Geometry-perceived bonds are an independent cross-check and may conservatively reject legitimate inputs; investigate such cases, don't relax or relabel automatically. Does not certify optimized output or checkpoint.

## 3. Prepare one shared DFT-derived reference core for P2
Example uses previously converged 74.523-degree constrained B3LYP reference. Verify this is the intended stopped job, actual method/basis, charge/spin, and reference geometry before proceeding. This is a **conditional fixed-core experiment at one chosen geometry**, not a fully relaxed reference. Use a separate output directory for another reference, e.g. 104.523 degrees or an independently certified relaxed structure.
```
REF="$WS/mechanism_v064/D330_A709_dft/dihedral_p30"
python prepare_fixed_core.py \
 --plan "$ROOT/phase2_production/reports/p2_p3_core_plan_v066.json" \
 --panel P2 --reference-cell 00 \
 --reference-gjf "$REF/dihedral_p30_dft.gjf" \
 --reference-log "$REF/dihedral_p30_dft.log" \
 --seeds 8 --out "$WS/mechanism_v067/P2_ref74523"
```
If the exact paths differ, supply the actual files. Source reference GJF must be explicit Cartesian, with a matching first orientation and a single normally terminated stationary optimization; ambiguous reference graph is rejected. Initial geometry binding uses full heavy graph connectivity plus bond types and attached H counts, and reports candidate core assignments. It does not certify electronic protocol solely from the route. Validate source job independently.

Each cell is freshly constructed from its mapped graph, with explicit H, aligned to reference, core snapped to identical coordinates, then independently relaxed with fixed-point MMFF94s (UFF only if MMFF not parameterized). This creates a *new* mapped geometry protocol; do not overwrite or pretend to reproduce the historical atom order. Different seeds are compared only within one molecule. Every trial is logged. A passing cell yields `pm6.gjf`, `coordinates_A.npy`, `record.json`; `manifest.json` binds all four to one reference core. New Gaussian indices are 1-based and recorded. A provisional geometry gate checks convergence, core displacement <1e-6 A, gross bond lengths and severe contacts (nonbonded graph distance >=3 and distance <0.60 sum vdW radii; graph distance 2 and distance <0.85 A); these are screening thresholds, not a proof of lack of strain. Inspect all four before submission. A failed cell means no complete panel. Do not silently drop it.

## 4. Server calculation
After reviewing the four real inputs, run all four new PM6 constrained optimizations in separate directories. Preserve `X i F` for each of the 23 common heavy atoms. After QA, promote final coordinates to the same constrained B3LYP/6-31G(d) protocol, then vertical CAM-B3LYP/ChkBasis TDDFT. Verify common-core internal distance matrices AND common-core coordinates after proper rigid alignment across cells; check geometry and nonbonded contacts again after Gaussian. Never change the reference per endpoint. Use new checkpoint copies and independent Lmod/scratch. Source and derived arrays live in WS; only checked compact features may go to Baidu. No raw Gaussian files in the download ZIP.

A different reference coordinate set defines a separate intervention. For scientific interpretation compare against full relaxed same-protocol endpoints and test reference sensitivity. Do not call the difference pure electronic contribution. No automatic training eligibility.
