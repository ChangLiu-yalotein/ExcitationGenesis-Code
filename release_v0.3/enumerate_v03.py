#!/usr/bin/env python3
"""V0.3 contextual enumeration.

Stage I collects distinct edited components.
Stage II assembles each edit with every selected partner before the parent
quota can be exhausted by the first partner.
Does not modify the frozen 0.1.0 package.
"""
from __future__ import annotations

import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

from rdkit.Chem import Descriptors

ROOT = Path("/home/h3/yali862c/ExcitationGenesis/release_v0.1.0")
sys.path.insert(0, str(ROOT))
from eg.chem import dump, key, load_parents, mapped, sm, uid  # noqa: E402
from eg.chem import maps as atom_maps  # noqa: E402
from eg.edits import OPS, assemble, proposals, verify_edit  # noqa: E402


def partner_signature(mol) -> tuple:
    hetero = sum(atom.GetAtomicNum() not in (1, 6) for atom in mol.GetAtoms())
    return (
        mol.GetRingInfo().NumRings(),
        hetero,
        int(Descriptors.NumRotatableBonds(mol) > 0),
        mol.GetNumHeavyAtoms() // 8,
    )


def choose_partners(bank, side: str, n: int = 8) -> list[str]:
    rows = []
    for pid, (mol, _port, record) in bank.items():
        if pid[0] != side or record["hold"] or "/" in record["smiles"] or "\\" in record["smiles"]:
            continue
        rows.append((partner_signature(mol), mol.GetNumHeavyAtoms(), int(pid.split(":")[1]), pid))
    rows.sort()
    if not rows:
        raise RuntimeError("no partners for " + side)
    picked = []
    seen = set()
    for sig, _heavy, _num, pid in rows:
        if sig in seen:
            continue
        picked.append(pid)
        seen.add(sig)
        if len(picked) == n:
            return picked
    for _sig, _heavy, _num, pid in rows:
        if pid not in picked:
            picked.append(pid)
        if len(picked) == n:
            break
    return picked


def schedule_pairs(n_edits: int, n_partners: int, per_parent: int) -> list[tuple[int, int]]:
    """Partner-major order so the first partner cannot consume the parent quota."""
    pairs = []
    for partner_i in range(n_partners):
        for edit_i in range(n_edits):
            if len(pairs) >= per_parent:
                return pairs
            pairs.append((edit_i, partner_i))
    return pairs


def enumerate_production(
    fragment_path: Path,
    out: Path,
    cap: int = 50000,
    edits_per_parent: int = 4,
    partners_n: int = 8,
):
    bank = {pid: (mol, port, record) for pid, mol, port, record in load_parents()}
    known = {record["port_key"] for _mol, _port, record in bank.values()}
    idx, partners = defaultdict(list), defaultdict(list)
    for record in (json.loads(line) for line in fragment_path.read_text(encoding="utf8").splitlines()):
        if record["hold"] or record["role"] == "whole":
            continue
        if record["role"] == "anchor_core":
            idx[record["parent"]].append(record)
        elif "same_side_r2_arC" in record["compatibility"] and not any(
            s in record["mapped"] for s in ("/", "\\")
        ):
            partners[record["parent"][0], record["context_r2"]].append(record)
    counterparts = {"D": choose_partners(bank, "A", partners_n), "A": choose_partners(bank, "D", partners_n)}
    seen = set()
    report = Counter()
    partner_used = defaultdict(set)
    out.mkdir(parents=True, exist_ok=True)
    per_parent = edits_per_parent * partners_n
    with (out / "candidates.jsonl").open("w", encoding="utf8") as good, (
        out / "rejections.jsonl"
    ).open("w", encoding="utf8") as bad:
        for op, side in ((op, side) for op in OPS for side in "DA"):
            other_ids = counterparts["A" if side == "D" else "D"]
            for pid, (mol, port, record) in bank.items():
                if len(seen) >= cap:
                    break
                if pid[0] != side or record["hold"] or "/" in record["smiles"] or "\\" in record["smiles"]:
                    continue
                edits = []
                seen_side = set()
                for edited, new_port, meta in proposals(mol, port, idx[pid], op, partners):
                    try:
                        diff = verify_edit(mapped(mol), port + 1, edited, new_port, op, meta)
                        edited_key = key(edited, atom_maps(edited)[new_port])
                        if edited_key == record["port_key"] or edited_key in seen_side:
                            raise ValueError("equivalent port or duplicate component")
                    except ValueError as err:
                        dump(bad, op=op, parent=pid, action=meta, engine="v0.3", stage="component", reason=str(err))
                        report["rejected"] += 1
                        continue
                    seen_side.add(edited_key)
                    edits.append((edited, new_port, meta, diff, edited_key))
                    if len(edits) >= edits_per_parent:
                        break
                if not edits:
                    continue
                for edit_i, partner_i in schedule_pairs(len(edits), len(other_ids), per_parent):
                    if len(seen) >= cap:
                        break
                    edited, new_port, meta, diff, edited_key = edits[edit_i]
                    other = other_ids[partner_i]
                    fixed_mol, fixed_port, _fixed_record = bank[other]
                    params = dict(op=op, parent=pid, fixed=other, action=meta, engine="v0.3")
                    try:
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
                        dump(bad, **params, reason=str(err), stage="assembly")
                        report["rejected"] += 1
                        continue
                    seen.add(code)
                    report[side + "_" + op] += 1
                    report["known_anchored_side"] += int(edited_key in known)
                    partner_used[side + "_" + op].add(other)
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
    summary = dict(
        report,
        total=len(seen),
        cap=cap,
        edits_per_parent=edits_per_parent,
        partners_n=partners_n,
        partners=counterparts,
        partner_coverage={name: sorted(values) for name, values in partner_used.items()},
        distinct_partners_by_edit={name: len(values) for name, values in partner_used.items()},
    )
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf8")
    return summary


if __name__ == "__main__":
    fragments = Path(sys.argv[1])
    destination = Path(sys.argv[2])
    limit = int(sys.argv[3]) if len(sys.argv) > 3 else 50000
    print(json.dumps(enumerate_production(fragments, destination, limit), indent=2))
