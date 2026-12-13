#!/usr/bin/env python3
"""V0.6.2 enumeration. D edits take A partners, and A edits take D partners."""
from __future__ import annotations

import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

from rdkit import Chem

ROOT = Path("/home/h3/yali862c/ExcitationGenesis/release_v0.1.0")
sys.path.insert(0, str(ROOT))
sys.path.insert(0, "/home/h3/yali862c/ExcitationGenesis/release_v0.3")
sys.path.insert(0, "/home/h3/yali862c/ExcitationGenesis/release_v0.4")
sys.path.insert(0, str(Path(__file__).resolve().parent))

from eg.chem import dump, key, load_parents, mapped, sm, uid  # noqa: E402
from eg.chem import maps as atom_maps  # noqa: E402
from eg.edits import OPS, assemble, proposals, verify_edit  # noqa: E402
from enumerate_v03 import choose_partners  # noqa: E402
from grammar_v04 import propose_ring_chalcogen, propose_sidechains  # noqa: E402

QUOTAS = {
    "add": 12000,
    "delete": 10000,
    "replace": 14000,
    "swap": 14000,
    "move": 10000,
    "bridge": 12000,
    "sidechain": 16000,
    "hetero": 12000,
}


def component_edits(mol, port, idx, op, partners, parent_id):
    if op == "sidechain":
        yield from propose_sidechains(mol, port)
        return
    if op == "hetero":
        yield from propose_ring_chalcogen(mol, port)
        return
    for edited, new_port, raw in proposals(mol, port, idx[parent_id], op, partners):
        raw = dict(raw)
        raw["new_port"] = new_port
        yield edited, raw


def enumerate_production(fragment_path: Path, out: Path, quotas: dict | None = None):
    quotas = dict(QUOTAS if quotas is None else quotas)
    bank = {pid: (mol, port, record) for pid, mol, port, record in load_parents()}
    known = {record["port_key"] for _mol, _port, record in bank.values()}
    idx, frag_partners = defaultdict(list), defaultdict(list)
    for record in (json.loads(line) for line in fragment_path.read_text(encoding="utf8").splitlines()):
        if record["hold"] or record["role"] == "whole":
            continue
        if record["role"] == "anchor_core":
            idx[record["parent"]].append(record)
        elif "same_side_r2_arC" in record["compatibility"] and not any(s in record["mapped"] for s in ("/", "\\")):
            frag_partners[record["parent"][0], record["context_r2"]].append(record)
    counterparts = {"D": choose_partners(bank, "A"), "A": choose_partners(bank, "D")}
    seen = set()
    report = Counter()
    pairs = Counter()
    coverage = defaultdict(set)
    out.mkdir(parents=True, exist_ok=True)
    with (out / "candidates.jsonl").open("w", encoding="utf8") as good, (out / "rejections.jsonl").open("w", encoding="utf8") as bad:
        for op, quota in quotas.items():
            made_side = Counter()
            side_quota = quota // 2
            for side in "DA":
                other_ids = counterparts[side]
                if any(other[0] == side for other in other_ids):
                    raise AssertionError("same-side partner selected for " + side)
                for pid, (mol, port, record) in bank.items():
                    if made_side[side] >= side_quota:
                        break
                    if pid[0] != side or record["hold"] or "/" in record["smiles"] or "\\" in record["smiles"]:
                        continue
                    n_edits = 0
                    try:
                        produced_edits = list(component_edits(mol, port, idx, op, frag_partners, pid))
                    except Exception as err:
                        dump(bad, op=op, parent=pid, reason="proposal failed: "+str(err), engine="v0.6.2")
                        report["rejected"] += 1
                        continue
                    for edited, raw in produced_edits:
                        if made_side[side] >= side_quota or n_edits >= 4:
                            break
                        new_port = raw.get("new_port", port + 1)
                        try:
                            if op in OPS:
                                diff = verify_edit(mapped(mol), port + 1, edited, new_port, op, raw)
                            else:
                                Chem.SanitizeMol(edited)
                                if len(Chem.GetMolFrags(edited)) != 1 or Chem.GetFormalCharge(edited):
                                    raise ValueError("illegal extra grammar")
                                diff = {"grammar": op, "detail": {k: raw[k] for k in raw if k != "new_port"}}
                            edited_key = key(edited, atom_maps(edited)[new_port])
                            if edited_key == record["port_key"]:
                                raise ValueError("equivalent port or no change")
                        except (ValueError, KeyError) as err:
                            dump(bad, op=op, parent=pid, reason=str(err), engine="v0.6.2", stage="component")
                            report["rejected"] += 1
                            continue
                        n_edits += 1
                        for other in other_ids:
                            if pid[0] != side or other[0] == side:
                                raise AssertionError(f"assembly {pid} with {other}")
                            if made_side[side] >= side_quota:
                                break
                            fixed_mol, fixed_port, _fixed = bank[other]
                            try:
                                def product(graph, anchor, fixed=fixed_mol, fixed_anchor=fixed_port):
                                    if side == "D":
                                        return assemble(graph, anchor, mapped(fixed), fixed_anchor + 1)
                                    return assemble(mapped(fixed), fixed_anchor + 1, graph, anchor)

                                old = product(mapped(mol), port + 1)
                                new = product(edited, new_port)
                                code = key(new)
                                if code == key(old) or code in seen:
                                    raise ValueError("duplicate or unchanged product")
                            except ValueError as err:
                                dump(bad, op=op, parent=pid, fixed=other, reason=str(err), engine="v0.6.2")
                                report["rejected"] += 1
                                continue
                            seen.add(code)
                            pairs[pid[0] + "_" + other[0]] += 1
                            made_side[side] += 1
                            report[side + "_" + op] += 1
                            coverage[op].add(other)
                            dump(
                                good,
                                op=op,
                                parent=pid,
                                fixed=other,
                                action=raw,
                                engine="v0.6.2",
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
                                heavy_atoms=new.GetNumHeavyAtoms(),
                            )
    produced = {op: sum(report[s + "_" + op] for s in "DA") for op in quotas}
    summary = {
        "total": len(seen),
        "quotas": quotas,
        "side_quota": {op: quotas[op] // 2 for op in quotas},
        "produced_by_class": produced,
        "produced_by_side": {k: v for k, v in report.items() if k[:2] in ("D_", "A_")},
        "shortfall": {op: quotas[op] - produced[op] for op in quotas},
        "partner_coverage": {op: sorted(values) for op, values in coverage.items()},
        "rejected": report["rejected"],
        "counts": {k: v for k, v in report.items() if k != "rejected"},
        "pair_counts": dict(pairs),
        "engine": "v0.6.2",
        "partners": counterparts,
    }
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf8")
    return summary


if __name__ == "__main__":
    summary = enumerate_production(Path(sys.argv[1]), Path(sys.argv[2]))
    print(json.dumps({k: summary[k] for k in ("total", "produced_by_class", "shortfall")}, indent=2))
