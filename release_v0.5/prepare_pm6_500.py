#!/usr/bin/env python3
"""Select 500 new PM6 molecules from the V0.4 library, balanced by edit class."""
from __future__ import annotations

import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, "/home/h3/yali862c/ExcitationGenesis/release_v0.3")
from atom_identity import identify_and_embed, write_gjf

CANDIDATES = Path("/data/horse/ws/yali862c-eg_phase2_20261212/enumeration_v04/candidates.jsonl")
EXCLUDED = Path("/home/h3/yali862c/ExcitationGenesis/phase2_production/reports/v05_excluded_smiles.json")
OUT = Path("/data/horse/ws/yali862c-eg_phase2_20261212/quantum_v05/pm6")
TARGET = 500


def main():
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
    if len(chosen) < 100:
        raise SystemExit(f"only found {len(chosen)} new molecules")
    lines = []
    failures = []
    for row in chosen:
        mol_id = f"EGV05_{len(lines)+1:04d}"
        try:
            mol, records, method = identify_and_embed(row["mapped_product"])
        except Exception as err:
            failures.append({
                "candidate_id": row.get("id"),
                "op": row.get("op"),
                "parent": row.get("parent"),
                "fixed": row.get("fixed"),
                "after": row.get("after"),
                "mapped_product": row.get("mapped_product"),
                "heavy_atoms": row.get("heavy_atoms"),
                "stage": "identify_and_embed",
                "exception": type(err).__name__,
                "reason": str(err),
            })
            continue
        folder = OUT / mol_id
        folder.mkdir(parents=True, exist_ok=True)
        write_gjf(
            folder / f"{mol_id}_pm6.gjf",
            mol,
            mol_id,
            "#p PM6 Opt",
            f"PM6 optimization for {mol_id}",
            str(folder / f"{mol_id}_pm6.chk"),
            8,
            "16GB",
        )
        (folder / "atom_identity.json").write_text(json.dumps({
            "id": mol_id,
            "enumeration_id": row["id"],
            "op": row["op"],
            "parent": row["parent"],
            "fixed": row["fixed"],
            "before": row["before"],
            "after": row["after"],
            "mapped_product": row["mapped_product"],
            "edited_side": row.get("edited_side"),
            "atom_change": row.get("atom_change"),
            "heavy_atoms": row.get("heavy_atoms"),
            "conformer_method": method,
            "gaussian_atoms": records,
            "archive_overlap": "UNKNOWN",
            "protocol": "PM6 Opt, charge 0, multiplicity 1",
        }, indent=2) + "\n")
        lines.append(mol_id)
    (OUT / "batch.txt").write_text("\n".join(lines) + "\n")
    counts = defaultdict(int)
    for mol_id in lines:
        counts[json.loads((OUT / mol_id / "atom_identity.json").read_text())["op"]] += 1
    (OUT / "embed_failures.jsonl").write_text("".join(json.dumps(row) + "\n" for row in failures))
    summary = {
        "prepared": len(lines),
        "embed_failures": len(failures),
        "failure_reasons": dict(Counter(row["reason"] for row in failures)),
        "by_op": dict(counts),
    }
    (OUT / "selection.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary))


if __name__ == "__main__":
    main()
