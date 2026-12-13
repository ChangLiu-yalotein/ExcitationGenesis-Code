#!/usr/bin/env python3
"""Count partner roles in frozen candidate libraries and computed identities."""
from __future__ import annotations

import json
from collections import Counter
from pathlib import Path

WS = Path("/data/horse/ws/yali862c-eg_phase2_20261212")
HOME = Path("/home/h3/yali862c/ExcitationGenesis")
LIBRARIES = {
    "v0.1.0": HOME / "release_v0.1.0/results/candidates.jsonl",
    "v0.2": WS / "enumeration_v02/candidates.jsonl",
    "v0.2_batch": WS / "enumeration_v02_batch/candidates.jsonl",
    "v0.3": WS / "enumeration_v03/candidates.jsonl",
    "v0.4": WS / "enumeration_v04/candidates.jsonl",
    "v0.5": WS / "enumeration_v05/candidates.jsonl",
    "v0.1.0_ws": WS / "enumeration_v010/candidates.jsonl",
}
TREES = ("quantum_v02", "quantum_v03", "quantum_v04", "quantum_v05", "quantum_v06")
ENDPOINTS = (
    "EGV04B_001", "EGV03_008", "EGV04B_002", "EGV03_068",
    "EGV04B_003", "EGV03_017", "EGV04B_004", "EGV03_081",
)


def role(parent: str | None, fixed: str | None) -> str:
    if not parent or not fixed or parent[:1] not in "DA" or fixed[:1] not in "DA":
        return "UNKNOWN"
    return parent[0] + "_" + fixed[0]


def count_library(path: Path) -> dict:
    counts: Counter[str] = Counter()
    total = 0
    if not path.is_file():
        return {"path": str(path), "present": False, "total": 0, "counts": {}}
    with path.open(encoding="utf8") as handle:
        for line in handle:
            if not line.strip():
                continue
            row = json.loads(line)
            counts[role(row.get("parent"), row.get("fixed"))] += 1
            total += 1
    return {
        "path": str(path),
        "present": True,
        "bytes": path.stat().st_size,
        "total": total,
        "counts": dict(counts),
        "hetero": counts["D_A"] + counts["A_D"],
        "same_side": counts["D_D"] + counts["A_A"],
    }


def computed() -> dict:
    by_tree = {}
    endpoints = {}
    outside = {}
    if WS.is_dir():
        for child in WS.iterdir():
            if not child.is_dir() or child.name in TREES:
                continue
            count = sum(1 for _path in child.rglob("atom_identity.json"))
            if count:
                outside[child.name] = count
    for tree in TREES:
        root = WS / tree
        counts: Counter[str] = Counter()
        ids: dict[str, list[str]] = {}
        files = 0
        if root.is_dir():
            for path in root.rglob("atom_identity.json"):
                if "backup" in path.parts:
                    continue
                files += 1
                row = json.loads(path.read_text(encoding="utf8"))
                molecule = str(row.get("id") or path.parent.name)
                label = role(row.get("parent"), row.get("fixed"))
                counts[label] += 1
                ids.setdefault(label, []).append(molecule)
                if molecule in ENDPOINTS:
                    endpoints.setdefault(molecule, []).append({
                        "tree": tree,
                        "path": str(path),
                        "parent": row.get("parent"),
                        "fixed": row.get("fixed"),
                        "op": row.get("op"),
                        "pair_class": label,
                    })
        unique = {label: sorted(set(values)) for label, values in ids.items()}
        by_tree[tree] = {
            "files": files,
            "counts_including_duplicate_files": dict(counts),
            "unique_counts": {label: len(values) for label, values in unique.items()},
            "unique_ids": unique,
        }
    return {
        "by_tree": by_tree,
        "endpoints": endpoints,
        "identity_files_outside_quantum_trees": outside,
        "note": "backup_v05_20261213 repeats quantum_v05 identities. It is not a second chemical set.",
    }


def main():
    report = {
        "schema": "partner-side-audit-v062",
        "libraries": {name: count_library(path) for name, path in LIBRARIES.items()},
        "computed_atom_identity": computed(),
        "decision": {
            "frozen_v03_v05_are_evidence": True,
            "same_side_kept_as_control": True,
            "same_side_not_main_da_training_set": True,
            "do_not_delete_completed_calculations": True,
        },
    }
    out = HOME / "phase2_production/reports/partner_side_audit_v062.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf8")
    print(out)


if __name__ == "__main__":
    main()
