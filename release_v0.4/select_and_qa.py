#!/usr/bin/env python3
"""QA the finished V0.2 high-fidelity set and choose the next bounded batches."""
from __future__ import annotations

import json
import re
from collections import defaultdict
from pathlib import Path

FLOATS = re.compile(r"[-+]?\d+\.\d+")

QM2 = Path("/data/horse/ws/yali862c-eg_phase2_20261212/quantum_v02")
QM3 = Path("/data/horse/ws/yali862c-eg_phase2_20261212/quantum_v03/pm6")
REPORTS = Path("/home/h3/yali862c/ExcitationGenesis/phase2_production/reports")
EXCITED = re.compile(r"Excited State\s+(\d+):\s+\S+\s+([0-9.]+) eV\s+([0-9.]+) nm\s+f=([0-9.]+)")


def eigenvalues(text: str, kind: str) -> list[float]:
    vals = []
    token = f"{kind}. eigenvalues"
    for line in text.splitlines():
        if token in line and "Alpha" in line:
            vals.extend(float(x) for x in FLOATS.findall(line.split("--", 1)[-1]))
        elif vals and token not in line:
            break
    return vals


def level(path: Path, kind: str):
    if not path.exists():
        return None
    text = path.read_text(errors="replace")
    tail = text.rsplit("Optimization completed", 1)[-1]
    occ, virt = eigenvalues(tail, "occ"), eigenvalues(tail, "virt")
    return {
        "normal": "Normal termination" in text and "Error termination" not in text,
        "stationary": "Stationary point found" in text,
        "charge_spin": "Charge =  0 Multiplicity = 1" in text,
        "homo_hartree": occ[-1] if occ else None,
        "lumo_hartree": virt[0] if virt else None,
    }


def tddft(path: Path):
    if not path.exists():
        return None
    text = path.read_text(errors="replace")
    return {
        "normal": "Normal termination" in text and "Error termination" not in text,
        "cam": "CAM-B3LYP" in text,
        "roots": [
            {"root": int(a), "energy_eV": float(b), "wavelength_nm": float(c), "oscillator": float(d)}
            for a, b, c, d in EXCITED.findall(text)
        ],
    }


def pm6_ok(folder: Path, mol_id: str) -> bool:
    log = folder / f"{mol_id}_pm6.log"
    if not log.exists():
        return False
    text = log.read_text(errors="replace")
    return "Normal termination" in text and "Stationary point found" in text and "Error termination" not in text


def main():
    rows = []
    for mol_id in [f"EGV02_{i:03d}" for i in range(1, 21)]:
        ident = json.loads((QM2 / "pm6" / mol_id / "provenance.json").read_text())
        item = {
            "id": mol_id,
            "op": ident.get("op"),
            "parent": ident.get("parent"),
            "fixed": ident.get("fixed"),
            "pm6": level(QM2 / "pm6" / mol_id / f"{mol_id}_pm6.log", "pm6"),
            "dft": level(QM2 / "dft" / mol_id / f"{mol_id}_dft.log", "dft"),
            "tddft": tddft(QM2 / "tddft" / mol_id / f"{mol_id}_tddft.log"),
        }
        rows.append(item)
    (REPORTS / "v02_property_table.json").write_text(json.dumps(rows, indent=2) + "\n")

    good = []
    for ident_path in sorted(QM3.glob("*/atom_identity.json")):
        mol_id = ident_path.parent.name
        if not pm6_ok(ident_path.parent, mol_id):
            continue
        ident = json.loads(ident_path.read_text())
        good.append(ident | {"id": mol_id})
    by_op = defaultdict(list)
    for row in good:
        by_op[row["op"]].append(row)
    chosen = []
    while len(chosen) < 24:
        progress = False
        for op in sorted(by_op):
            if by_op[op] and len(chosen) < 24:
                chosen.append(by_op[op].pop(0))
                progress = True
        if not progress:
            break
    (REPORTS / "v04_dft_manifest.txt").write_text("\n".join(row["id"] for row in chosen) + "\n")

    groups = defaultdict(list)
    for row in good:
        groups[(row["op"], row["parent"], json.dumps(row.get("atom_change"), sort_keys=True))].append(row)
    panels = []
    befores = []
    for key, members in sorted(groups.items(), key=lambda kv: -len({m["fixed"] for m in kv[1]})):
        partners = []
        seen_fixed = set()
        for member in members:
            if member["fixed"] in seen_fixed:
                continue
            seen_fixed.add(member["fixed"])
            partners.append(member)
            if len(partners) == 2:
                break
        if len(partners) < 2:
            continue
        panel_id = f"P{len(panels)+1:02d}"
        panels.append({
            "id": panel_id,
            "op": key[0],
            "parent": key[1],
            "partners": [
                {"after_id": m["id"], "fixed": m["fixed"], "before": m["before"], "after": m["after"]}
                for m in partners
            ],
        })
        for m in partners:
            befores.append({
                "id": f"EGV04B_{len(befores)+1:03d}",
                "panel": panel_id,
                "smiles": m["before"],
                "after_id": m["id"],
                "op": m["op"],
                "parent": m["parent"],
                "fixed": m["fixed"],
            })
        if len(panels) == 8:
            break
    (REPORTS / "v04_panels.json").write_text(json.dumps(panels, indent=2) + "\n")
    (REPORTS / "v04_before_manifest.json").write_text(json.dumps(befores, indent=2) + "\n")
    print(json.dumps({
        "v02_tddft_five_roots": sum(row["tddft"] and row["tddft"]["normal"] and len(row["tddft"]["roots"]) == 5 for row in rows),
        "v02_dft_stationary": sum(row["dft"] and row["dft"]["stationary"] for row in rows),
        "pm6_success_pool": len(good),
        "dft_selected": len(chosen),
        "dft_by_op": {op: sum(row["op"] == op for row in chosen) for op in sorted({row["op"] for row in chosen})},
        "panels": len(panels),
        "before_endpoints": len(befores),
    }, indent=2))


if __name__ == "__main__":
    main()
