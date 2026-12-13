#!/usr/bin/env python3
"""Pick a diverse V0.2 batch and write PM6 inputs. Runs on a writable compute node."""
from __future__ import annotations

import json
from collections import Counter
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem

from enumerate_v02 import enumerate_production

ROOT = Path("/home/h3/yali862c/ExcitationGenesis")
FRAGMENTS = ROOT / "release_v0.1.0/results/fragments.jsonl"
WS = Path("/data/horse/ws/yali862c-eg_phase2_20261212/enumeration_v02_batch")
QM = Path("/data/horse/ws/yali862c-eg_phase2_20261212/quantum_v02")


def embed(smiles: str):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError("unreadable smiles")
    for atom in mol.GetAtoms():
        atom.SetAtomMapNum(0)
    if Chem.GetFormalCharge(mol) != 0:
        raise ValueError("charged")
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = 531
    if AllChem.EmbedMolecule(mol, params) != 0:
        raise ValueError("embed failed")
    AllChem.MMFFOptimizeMolecule(mol, maxIters=200)
    return mol


def write_gjf(path: Path, mol, mol_id: str, smiles: str):
    conf = mol.GetConformer()
    lines = [
        "%mem=16GB",
        "%nprocshared=8",
        f"%chk={path.parent / (mol_id + '_pm6.chk')}",
        "#p PM6 Opt",
        "",
        f"PM6 optimization for {mol_id}",
        "New V0.2 enumeration candidate. Not a historical conformer.",
        "",
        "0 1",
    ]
    for atom in mol.GetAtoms():
        pos = conf.GetAtomPosition(atom.GetIdx())
        lines.append(f"{atom.GetSymbol():2s}  {pos.x:12.6f}  {pos.y:12.6f}  {pos.z:12.6f}")
    lines.extend(["", ""])
    path.write_text("\n".join(lines), encoding="utf8")


def main():
    summary = enumerate_production(FRAGMENTS, WS, cap=240, per_parent=2)
    rows = [json.loads(line) for line in (WS / "candidates.jsonl").read_text(encoding="utf8").splitlines()]
    rows.sort(key=lambda row: (row.get("side_seen_in_V3", True), row["heavy_atoms"], row["id"]))
    chosen = []
    seen_parent = set()
    ops = Counter()
    for row in rows:
        if row["parent"] in seen_parent and len(chosen) < 12:
            continue
        if ops[row["op"]] >= 4:
            continue
        try:
            mol = embed(row["after"])
        except Exception:
            continue
        mol_id = f"EGV02_{len(chosen)+1:03d}"
        folder = QM / "pm6" / mol_id
        folder.mkdir(parents=True, exist_ok=True)
        write_gjf(folder / f"{mol_id}_pm6.gjf", mol, mol_id, row["after"])
        (folder / "provenance.json").write_text(json.dumps({
            "id": mol_id,
            "enumeration_id": row["id"],
            "op": row["op"],
            "parent": row["parent"],
            "fixed": row["fixed"],
            "mapped_smiles": row["after"],
            "side_seen_in_V3": row["side_seen_in_V3"],
            "archive_overlap": "UNKNOWN",
            "evidence": "GRAPH_ONLY",
            "protocol": "PM6 Opt, charge 0, multiplicity 1, ETKDGv3 seed 531",
        }, indent=2) + "\n", encoding="utf8")
        chosen.append(mol_id + " " + row["op"] + " " + row["parent"] + " " + row["fixed"])
        seen_parent.add(row["parent"])
        ops[row["op"]] += 1
        if len(chosen) == 20:
            break
    if len(chosen) < 20:
        raise SystemExit(f"only prepared {len(chosen)} molecules")
    manifest = QM / "pm6_batch.txt"
    manifest.write_text("\n".join(chosen) + "\n", encoding="utf8")
    (QM / "enumeration_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf8")
    print(json.dumps({"prepared": len(chosen), "by_op": dict(ops), "manifest": str(manifest)}, indent=2))


if __name__ == "__main__":
    main()
