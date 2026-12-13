# ExcitationGenesis V0.6.8 | Historical graph overlap and conditional response bounds

Base project commit: `075ae4de617e8f5cf26cc899e01aba3aea301dca`.
Independent read-only analysis utilities; no Gaussian submission, no changes to old records or Baidu assets. Python 3.10+ with RDKit and NumPy. Keep code in HOME; full metadata indices and candidate overlap outputs in WS.

## 1. Historical graph overlap

Prepare an authoritative expected-ID list (one `D<number>_A<number>` per line), e.g. the 76,992-ID historical full_xy index. Confirm the ID count and scope first. Do not construct missing historical graphs from the current D/A library and treat them as authoritative.

Prepare a list of existing lightweight JSON files (one absolute file path per line) by using the historical asset index. Supported records contain `molecule_id` and at least one of `combined_smiles`, `canonical_smiles`, `smiles`. Examples: original PM6 sidecar with combined SMILES, `structure_records.json`, `source_pm6.json`. TDDFT sidecars without a SMILES field are not sufficient. Do not download wavefunctions or CUBEs. Prefer the actual original structure metadata; if a field was reconstructed or stereochemistry assigned from geometry, preserve its provenance. Source paths and file SHA256 are stored. Supply only authorized, relevant files; this utility does not recursively crawl the cluster.

```bash
python test_history_match.py
python eg_history_match.py \
  --expected-ids /actual/path/full_xy_pass_ids.txt \
  --metadata-list /actual/path/history_metadata_paths.txt \
  --candidates "$WS/enumeration_v062/candidates.jsonl" \
  --out "$WS/history_overlap_v068"
```

The first two paths are placeholders that Codex must resolve from actual existing indices. Output directory must not already exist. A failed/interrupted run must be kept separate; use a new directory for the next attempt.

Outputs: `history_index.jsonl`, `candidate_overlap.jsonl`, `edit_groups.jsonl`, `summary.json`. Exact recorded graph matches are separate from connectivity-only matches, source stereo differences, contradictory graph identities, and missing metadata. Atom maps are stripped for molecular identity; isotopes and formal charge are retained. Stereo-specific canonicalization is separate from connectivity canonicalization. No global novelty claim is made. `NO_MATCH_IN_COMPLETE_ID_SCOPE` is only relative to the supplied list and recorded metadata; no reuse eligibility is inferred. `NO_MATCH_IN_PARTIAL_INDEX` must not be interpreted as a new molecule. Before/after edges are grouped by parent, operation, mapped edited component and old/new port. Lost routes in old globally deduplicated enumerations cannot be recovered by this grouping. Edit semantics, quantum method, conformer and atom-order compatibility require separate checks.

Optional real data test:
```bash
EG_FROZEN_ZIP=/path/to/frozen_genesis.zip EG_SAMPLE_ZIP=/path/to/nexus_samples.zip python test_history_match.py
```
Actual local replay: 288/288 frozen candidates processed, one recorded exact before-match, 287 before and 288 after unmatched in an intentionally partial index. Two actual sample IDs covered, including one with stereo differences across metadata fields; one deliberately absent ID. No claim about the full 76,992-ID archive.

## 2. Conditional printed-response bounds

Do not treat incomplete printed amplitudes as exact Full XY. A useful separate screening channel can be assessed if the actual Gaussian output threshold, precision, root block, active orbital range, X/Y arrow convention, and spin convention are independently validated. Export separate X, Y, mask_X, mask_Y arrays using the existing validated parser; boolean masks identify entries explicitly printed (not the union of X and Y entries). Arrays must share the same occupied-virtual indexing and unprinted entries must be zero-filled. Keep matrix convention metadata with the NPZ. This script does not read or certify Gaussian logs.

```bash
python test_response_bounds.py
python response_bounds.py --npz /actual/path/root1_printed_xy.npz \
  --threshold 0.0001 --rounding 0.000005 \
  --out /actual/new/path/root1_response_bounds.json
```

The two values above are illustrative for a verified threshold of 1e-4 and coefficients rounded to five decimal places; change if actual formatting or threshold differs. Do not use the calculation if those assumptions cannot be proven. For each matrix the conditional Frobenius error bound is sqrt(n_missing*tau^2+n_printed*eps^2). For X+Y the triangle inequality gives the sum of the two bounds; singular-value errors are bounded by that Frobenius bound. Normalized singular weights are reported with conservative intervals if the norm lower bound is positive. These are mathematical bounds in the supplied coefficient convention only. Not a certified full TDDFT transition density, exact NTO, or atom-pair CT. The code does not perform spin adaptation or AO basis transformation. No synthetic tests are evidence for physical response accuracy.

Tested locally: 100 random matrix cases verify bounds against known dense matrices; empty data and incorrect masks also checked. No real Genesis response NPZ was available for this utility.

## 3. Next server deliverables

- Full history index coverage, conflict IDs, before/after overlap, real edit group counts, missing metadata list, and source scope. Never equate incomplete index with novelty.
- P01 exact-or-approx response recovery: independently validate the actual Gaussian parser, convention, and checkpoint extraction route. Compare original and lower threshold if necessary, with identical geometry/protocol and state matching. Exact and approximate data must remain distinct.
- Original CHK/FCHK/LOG/GJF and large raw assets remain WS-only. Upload only scientifically accepted compact features. Do not modify Topic I.
