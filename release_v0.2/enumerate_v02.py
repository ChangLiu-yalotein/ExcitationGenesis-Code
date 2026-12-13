#!/usr/bin/env python3
"""Production enumeration. Does not modify the frozen 0.1.0 package."""
from __future__ import annotations

import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path("/home/h3/yali862c/ExcitationGenesis/release_v0.1.0")
sys.path.insert(0, str(ROOT))
from eg.chem import dump, key, load_parents, mapped, sm, uid  # noqa: E402
from eg.edits import OPS, assemble, proposals, verify_edit  # noqa: E402


def choose_partners(bank, side, n=8):
    rows = []
    for pid, (mol, port, record) in bank.items():
        if pid[0] != side or record["hold"] or "/" in record["smiles"] or "\\" in record["smiles"]:
            continue
        rows.append((mol.GetNumHeavyAtoms(), int(pid.split(":")[1]), pid))
    rows.sort()
    if not rows:
        raise RuntimeError("no partners for " + side)
    if len(rows) <= n:
        return [item[2] for item in rows]
    step = max(1, len(rows) // n)
    picked = [rows[i * step][2] for i in range(n)]
    return picked


def enumerate_production(fragment_path: Path, out: Path, cap: int = 10000, per_parent: int = 4, per_op: int | None = None):
    bank = {pid: (mol, port, record) for pid, mol, port, record in load_parents()}
    known = {record["port_key"] for _mol, _port, record in bank.values()}
    idx, partners = defaultdict(list), defaultdict(list)
    for record in (json.loads(line) for line in fragment_path.read_text(encoding="utf8").splitlines()):
        if record["hold"] or record["role"] == "whole":
            continue
        if record["role"] == "anchor_core":
            idx[record["parent"]].append(record)
        elif "same_side_r2_arC" in record["compatibility"] and not any(s in record["mapped"] for s in ("/", "\\")):
            partners[record["parent"][0], record["context_r2"]].append(record)
    counterparts = {"D": choose_partners(bank, "A"), "A": choose_partners(bank, "D")}
    seen = set()
    report = Counter()
    out.mkdir(parents=True, exist_ok=True)
    good_path = out / "candidates.jsonl"
    bad_path = out / "rejections.jsonl"
    with good_path.open("w", encoding="utf8") as good, bad_path.open("w", encoding="utf8") as bad:
        quota = per_op if per_op is not None else max(1, cap // (len(OPS) * 2))
        for op, side in ((op, side) for op in OPS for side in "DA"):
            parent_hits = Counter()
            op_count = 0
            other_ids = counterparts["D" if side == "D" else "A"]
            for pid, (mol, port, record) in bank.items():
                if len(seen) >= cap or op_count >= quota:
                    break
                if pid[0] != side or record["hold"] or "/" in record["smiles"] or "\\" in record["smiles"]:
                    continue
                for other in other_ids:
                    if len(seen) >= cap or op_count >= quota or parent_hits[pid] >= per_parent:
                        break
                    fixed_mol, fixed_port, _fixed_record = bank[other]
                    for edited, new_port, meta in proposals(mol, port, idx[pid], op, partners):
                        if len(seen) >= cap or op_count >= quota or parent_hits[pid] >= per_parent:
                            break
                        params = dict(op=op, parent=pid, fixed=other, action=meta, engine="v0.2")
                        try:
                            diff = verify_edit(mapped(mol), port + 1, edited, new_port, op, meta)
                            edited_key = key(edited, __import__("eg.chem", fromlist=["maps"]).maps(edited)[new_port])
                            if edited_key == record["port_key"]:
                                raise ValueError("equivalent port or no change")

                            def product(graph, anchor):
                                if side == "D":
                                    return assemble(graph, anchor, mapped(fixed_mol), fixed_port + 1)
                                return assemble(mapped(fixed_mol), fixed_port + 1, graph, anchor)

                            old = product(mapped(mol), port + 1)
                            new = product(edited, new_port)
                            code = key(new)
                            if code == key(old) or code in seen:
                                raise ValueError("duplicate or unchanged product")
                        except ValueError as err:
                            dump(bad, **params, reason=str(err))
                            report["rejected"] += 1
                            continue
                        seen.add(code)
                        parent_hits[pid] += 1
                        op_count += 1
                        report[side + "_" + op] += 1
                        report["known_anchored_side"] += int(edited_key in known)
                        dump(
                            good,
                            **params,
                            id=uid(code),
                            before=key(old),
                            after=code,
                            edited_side=sm(edited),
                            mapped_product=sm(new),
                            old_map=port + 1,
                            new_map=new_port,
                            atom_change=diff,
                            side_seen_in_V3=edited_key in known,
                            archive_overlap="UNKNOWN",
                            evidence="GRAPH_ONLY",
                            template=None,
                            route=None,
                            score=None,
                            heavy_atoms=new.GetNumHeavyAtoms(),
                        )
    summary = dict(report, total=len(seen), cap=cap, per_parent=per_parent, per_op=quota, partners=counterparts)
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf8")
    return summary


if __name__ == "__main__":
    fragments = Path(sys.argv[1])
    destination = Path(sys.argv[2])
    limit = int(sys.argv[3]) if len(sys.argv) > 3 else 10000
    print(json.dumps(enumerate_production(fragments, destination, limit), indent=2))
