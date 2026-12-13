# ExcitationGenesis V0.6.5 | Graph reconstruction audit

Read-only source audit. Requires Python 3 and RDKit; tested with RDKit 2025.09.4. No Gaussian submissions, no changes to historical candidates or input files. Output paths must be new.

## Run on Dresden

```bash
ROOT=/home/h3/yali862c/ExcitationGenesis
WS=/data/horse/ws/yali862c-eg_phase2_20261212
python eg_graph_audit.py \
  --parents "$ROOT/release_v0.1.0/results/parents.jsonl" \
  --candidates "$WS/enumeration_v062/candidates.jsonl" \
  --out "$WS/enumeration_v062/graph_audit_v065.jsonl"
```

Run only after candidate generation has ended. Save stdout as a lightweight report. Use the same frozen parent version that produced the candidate data. The local test used the original V0.1.0 archive supplied by the research team, not the live Dresden WS.

Optional regression test on frozen V0.1.0 data:

```bash
python test_graph_audit.py "$ROOT/release_v0.1.0/results"
```

Checks: actual mapped parent graph, allowed parent role, attachment port, held parent flag, before/after graph reconstruction, one interfragment single bond with expected maps, fixed partner graph integrity, positive unique atom maps, product canonical identity, duplicate output graph detection. Independently reconstructs both before and after without importing production enumerators.

Output `RECONSTRUCTED_DA_GRAPH` means the recorded graph can be reconstructed from these specific inputs. It does NOT certify edit-rule semantics, stereochemical intention of a transformation, historical novelty, actual Gaussian atom order/geometry, synthetic accessibility, or electronic donor/acceptor behavior. All training_eligible fields remain false. Rejected/unverified rows must be investigated, not deleted. A mismatch may be a parser/convention incompatibility; compare RDKit versions and source records before calling it a chemical error. Historical lookup, quantum registry and mechanism calculations are separate tasks.

Local validation: 288/288 real V0.1.0 candidates reconstructed, covering all six original operations, 48 each; 7/7 deliberately corrupted records rejected. No V0.6.2 live dataset was available locally, so its counts are not independently measured yet.
