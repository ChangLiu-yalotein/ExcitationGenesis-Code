# ExcitationGenesis V0.6.6: P2/P3 graph-core plan

Read-only planning module. Input: frozen V0.1.0 `results/parents.jsonl`. No Gaussian submissions, no wavefunction extraction, no training certification. Requires RDKit; tested with 2025.09.4 locally. Reuse the bundled V0.6.5 graph reconstruction functions unchanged.

```bash
ROOT=/home/h3/yali862c/ExcitationGenesis
WS=/data/horse/ws/yali862c-eg_phase2_20261212
python test_panel_plan.py "$ROOT/release_v0.1.0/results/parents.jsonl"
python panel_plan.py --parents "$ROOT/release_v0.1.0/results/parents.jsonl" --out "$WS/p2_p3_core_plan_v066.json"
```

`p2_p3_core_plan.json` is the actual local output for the original frozen parents. It gives the common heavy-atom graph after removing F/OMe substituents, preserving both attachment site and assembly port. It includes a D-to-A ordered homologous torsion map, full graph hashes and all enumerated anchor/site-preserving mappings. The two panels have 23 heavy core atoms each; the O-bridged and S-bridged cores are **separate**. This is a declared common core, not a general maximum-common-substructure solver. No historical Gaussian atom numbers are inferred. Graph maps (including A-side +10000 namespace) must be joined to independently certified atom identities, never used directly in Gaussian constraints. Neighbor selection is deterministic and any symmetry alternatives/ties are explicitly recorded.

## Server next steps
1. Reconstruct the frozen parent graph on the actual historical GJF/sidecar. Confirm identical canonical structure, element identity, graph adjacency, explicit-H parent, port and edit site. If graph/atom mapping cannot be certified, generate fresh mapped inputs. Preserve old results.
2. Bind the four graph-map numbers per endpoint to verified Gaussian indices. Recompute the signed dihedral from actual coordinates. The prior 74.523/104.523/134.523 degree D330_A709 pilot used its own atom choice, so only reuse its angles after demonstrating the correspondence (possibly a shift/sign change). Never round them to 60/90/120 degrees.
3. For each panel, use a single reference geometry for the 23 common heavy atoms; keep all four endpoint-specific substituents present. Independently relax the noncore atoms, inspect clashes and strain, check frozen coordinates in a common rigid frame. Use a second reference core as a sensitivity control if needed. Do not equate this conditional contrast with a pure electronic effect.
4. After the approved DFT/TDDFT protocol and graph-to-geometry mapping pass, compute shared 30-degree grid across all four endpoints; retain off-grid pilot points separately. Separate constrained ground-state potential energy from vertical excitation energy. Preserve independent branches, calculate I(theta) only for four valid endpoints under the same protocol and angle definition.
5. Store raw wavefunctions/logs/GJF in WS; only QA-approved derived data uploaded to Baidu. All test jobs use their actual task count; formal production arrays share max concurrent 1000. No repeated tests of an already accepted protocol.

Local tests: 8/8 graph endpoints; 2/2 negative controls; deterministic repeat; 23 heavy atoms for each core. Server geometry binding and Gaussian validation are not performed by this package.
