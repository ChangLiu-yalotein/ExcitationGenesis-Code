#!/usr/bin/env python3
"""Replay the V0.5 PM6 selection and record every embedding failure.

This does not write Gaussian inputs and does not touch the live batch.
"""
from __future__ import annotations

import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, "/home/h3/yali862c/ExcitationGenesis/release_v0.3")
from atom_identity import identify_and_embed

CANDIDATES = Path("/data/horse/ws/yali862c-eg_phase2_20261212/enumeration_v04/candidates.jsonl")
EXCLUDED = Path("/home/h3/yali862c/ExcitationGenesis/phase2_production/reports/v05_excluded_smiles.json")
REPORT = Path("/home/h3/yali862c/ExcitationGenesis/phase2_production/reports/v05_pm6_embed_failures.json")
TARGET = 500


def choose():
    excluded = set(json.loads(EXCLUDED.read_text()))
    pools = defaultdict(list)
    seen = set()
    for line in CANDIDATES.read_text(encoding="utf8").splitlines():
        row = json.loads(line)
        if row["after"] in excluded or row["after"] in seen:
            continue
        seen.add(row["after"])
        pools[row["op"]].append(row)
    indexes = {op: 0 for op in pools}
    chosen = []
    ops = sorted(pools)
    while len(chosen) < TARGET:
        progress = False
        for op in ops:
            i = indexes[op]
            if i >= len(pools[op]):
                continue
            indexes[op] = i + 1
            chosen.append(pools[op][i])
            progress = True
            if len(chosen) == TARGET:
                break
        if not progress:
            break
    return chosen


def main():
    failures = []
    prepared = 0
    for row in choose():
        try:
            identify_and_embed(row["mapped_product"])
        except Exception as err:
            failures.append({
                "candidate_id": row.get("id"),
                "op": row.get("op"),
                "parent": row.get("parent"),
                "fixed": row.get("fixed"),
                "heavy_atoms": row.get("heavy_atoms"),
                "stage": "identify_and_embed",
                "exception": type(err).__name__,
                "reason": str(err),
                "seed": 531,
                "force_field": "not reached" if str(err) == "embed failed" else "unknown",
            })
            continue
        prepared += 1
    heavy = [row["heavy_atoms"] for row in failures if isinstance(row["heavy_atoms"], int)]
    summary = {
        "selected": TARGET,
        "prepared": prepared,
        "failed": len(failures),
        "failure_rate": round(len(failures) / TARGET, 4),
        "by_reason": dict(Counter(row["reason"] for row in failures)),
        "by_op": dict(Counter(row["op"] for row in failures)),
        "heavy_atoms": {
            "min": min(heavy) if heavy else None,
            "max": max(heavy) if heavy else None,
            "mean": round(sum(heavy) / len(heavy), 2) if heavy else None,
        },
        "failures": failures,
    }
    REPORT.write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps({k: summary[k] for k in summary if k != "failures"}, indent=2))


if __name__ == "__main__":
    main()
