#!/usr/bin/env python3
"""Select 100 stratified candidates from the real V0.2 library and write PM6 inputs."""
from __future__ import annotations

import json
from collections import Counter, defaultdict
from pathlib import Path

from atom_identity import identify_and_embed, write_gjf

CANDIDATES = Path("/data/horse/ws/yali862c-eg_phase2_20261212/enumeration_v02/candidates.jsonl")
OLD = Path("/data/horse/ws/yali862c-eg_phase2_20261212/quantum_v02/pm6")
QM = Path("/data/horse/ws/yali862c-eg_phase2_20261212/quantum_v03")
TARGET = 100


def bin_of(heavy: int) -> str:
    if heavy < 30:
        return "S"
    if heavy < 45:
        return "M"
    return "L"


def main():
    done = set()
    for path in OLD.glob("*/provenance.json"):
        row = json.loads(path.read_text(encoding="utf8"))
        done.add(row["mapped_smiles"])
    pools = defaultdict(lambda: defaultdict(list))
    for line in CANDIDATES.read_text(encoding="utf8").splitlines():
        row = json.loads(line)
        if row["after"] in done:
            continue
        pools[bin_of(row["heavy_atoms"])][row["op"]].append(row)
    for bucket in pools.values():
        for rows in bucket.values():
            rows.sort(key=lambda row: (row["heavy_atoms"], row["parent"], row["id"]))
    wanted = {"S": 30, "M": 40, "L": 30}
    chosen = []
    seen_parent = set()
    ops = Counter()
    QM.mkdir(parents=True, exist_ok=True)
    shortfall = {}

    def take(bucket_name: str, limit: int):
        ops_present = sorted(pools[bucket_name])
        if not ops_present:
            shortfall[bucket_name] = limit
            return
        added = 0
        guard = 0
        while added < limit and guard < limit * 20:
            guard += 1
            progress = False
            for op in ops_present:
                rows = pools[bucket_name][op]
                while rows and rows[0]["parent"] in seen_parent and len(chosen) < 60:
                    rows.pop(0)
                if not rows:
                    continue
                row = rows.pop(0)
                try:
                    mol, records, method = identify_and_embed(row["mapped_product"])
                except Exception:
                    continue
                mol_id = f"EGV03_{len(chosen)+1:03d}"
                folder = QM / "pm6" / mol_id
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
                manifest = {
                    "id": mol_id,
                    "enumeration_id": row["id"],
                    "op": row["op"],
                    "parent": row["parent"],
                    "fixed": row["fixed"],
                    "before": row["before"],
                    "after": row["after"],
                    "mapped_product": row["mapped_product"],
                    "edited_side": row["edited_side"],
                    "atom_change": row["atom_change"],
                    "size_bin": bucket_name,
                    "heavy_atoms": row["heavy_atoms"],
                    "side_seen_in_V3": row["side_seen_in_V3"],
                    "archive_overlap": "UNKNOWN",
                    "evidence": "GRAPH_ONLY",
                    "conformer_method": method,
                    "protocol": "PM6 Opt, charge 0, multiplicity 1",
                    "gaussian_atoms": records,
                }
                (folder / "atom_identity.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf8")
                chosen.append(f"{mol_id} {row['op']} {row['parent']} {row['fixed']}")
                seen_parent.add(row["parent"])
                ops[row["op"]] += 1
                added += 1
                progress = True
                if added >= limit or len(chosen) >= TARGET:
                    break
            if not progress:
                break
        if added < limit:
            shortfall[bucket_name] = limit - added

    for name, limit in wanted.items():
        if len(chosen) >= TARGET:
            break
        take(name, min(limit, TARGET - len(chosen)))
    if len(chosen) < TARGET:
        take("S", TARGET - len(chosen))
        take("M", TARGET - len(chosen))
        take("L", TARGET - len(chosen))
    if len(chosen) < 40:
        raise SystemExit(f"only prepared {len(chosen)} molecules")
    (QM / "pm6_batch.txt").write_text("\n".join(chosen) + "\n", encoding="utf8")
    summary = {
        "prepared": len(chosen),
        "by_op": dict(ops),
        "shortfall": shortfall,
        "excluded_existing_v02": len(done),
        "source": str(CANDIDATES),
    }
    (QM / "pm6_selection.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
