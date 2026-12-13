#!/usr/bin/env python3
"""Deterministic stand-in for the chemist review step.

This does not call a language model and does not assign quantum properties.
GRAPH_ONLY means the port and edit grammar accepted the graph. It is not a
synthetic route and not a novelty claim.
"""
from __future__ import annotations

import json
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent
GRAMMAR = json.loads((ROOT / "contracts/grammar.json").read_text())
OPS = {"add", "delete", "replace", "swap", "move", "bridge"}


def records(path: Path):
    with path.open(encoding="utf8") as handle:
        for line in handle:
            if line.strip():
                yield json.loads(line)


def main() -> None:
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("replay", type=Path)
    args = parser.parse_args()
    accepted = args.replay / "accepted_graph.jsonl"
    report_path = args.replay / "agent_screen.json"
    counts = Counter()
    reasons = Counter()
    n_in = 0
    n_ok = 0
    with accepted.open("w", encoding="utf8") as handle:
        for row in records(args.replay / "candidates.jsonl"):
            n_in += 1
            op = row.get("op")
            reason = None
            if op not in OPS or op not in GRAMMAR:
                reason = "op_not_in_frozen_grammar"
            elif not row.get("mapped_product") or not row.get("edited_side"):
                reason = "missing_port_map"
            elif row.get("evidence") != "GRAPH_ONLY":
                reason = "evidence_not_graph_only"
            elif row.get("score") is not None:
                reason = "test_score_must_stay_empty"
            if reason:
                reasons[reason] += 1
                continue
            counts[op] += 1
            n_ok += 1
            handle.write(json.dumps({
                "id": row["id"],
                "op": op,
                "parent": row["parent"],
                "fixed": row["fixed"],
                "evidence": "GRAPH_ONLY",
                "synthesis": "NOT_REVIEWED",
                "quantum": "NOT_COMPUTED",
                "side_seen_in_V3": row.get("side_seen_in_V3"),
                "archive_overlap": row.get("archive_overlap"),
                "decision": "PASS_GRAPH",
            }, ensure_ascii=False) + "\n")
    payload = {
        "role": "Rule screen replacing repetitive structure inspection. Not an autonomous chemist and not a latent-space generator.",
        "grammar_version": GRAMMAR["version"],
        "candidates_in": n_in,
        "pass_graph": n_ok,
        "by_operation": dict(counts),
        "rejected": dict(reasons),
        "hallucination_engine": "Not run. No latent-space model has been trained.",
        "accepted": str(accepted),
    }
    report_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf8")
    print(json.dumps(payload, indent=2))


if __name__ == "__main__":
    main()
