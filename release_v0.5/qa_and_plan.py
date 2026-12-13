#!/usr/bin/env python3
"""QA the finished high-fidelity batch and write the full-scale manifests."""
from __future__ import annotations

import json
import re
from collections import Counter
from pathlib import Path

ROOT = Path("/data/horse/ws/yali862c-eg_phase2_20261212")
REPORTS = Path("/home/h3/yali862c/ExcitationGenesis/phase2_production/reports")
EXCITED = re.compile(r"Excited State\s+(\d+):\s+\S+\s+([0-9.]+) eV\s+([0-9.]+) nm\s+f=([0-9.]+)")
FLOATS = re.compile(r"[-+]?\d+\.\d+")


def eigenvalues(text: str, kind: str) -> list[float]:
    vals = []
    token = f"{kind}. eigenvalues"
    for line in text.splitlines():
        if token in line and "Alpha" in line:
            vals.extend(float(x) for x in FLOATS.findall(line))
        elif vals and token not in line:
            break
    return vals


def read_opt(path: Path):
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


def read_td(path: Path):
    text = path.read_text(errors="replace")
    roots = [
        {"root": int(a), "energy_eV": float(b), "wavelength_nm": float(c), "oscillator": float(d)}
        for a, b, c, d in EXCITED.findall(text)
    ]
    numbers = [row["root"] for row in roots]
    ordered = [row["energy_eV"] for row in roots] == sorted(row["energy_eV"] for row in roots)
    return {
        "normal": "Normal termination" in text and "Error termination" not in text,
        "cam": "CAM-B3LYP" in text,
        "roots": roots,
        "root_set_1_to_5": numbers == [1, 2, 3, 4, 5],
        "energies_nondecreasing": ordered,
    }


def pm6_stationary(path: Path) -> bool:
    if not path.exists():
        return False
    text = path.read_text(errors="replace")
    return "Normal termination" in text and "Stationary point found" in text and "Error termination" not in text


def main():
    registry = []
    for cohort, root in (("v02", ROOT / "quantum_v02"), ("v04", ROOT / "quantum_v04")):
        dft_root = root / "dft"
        for folder in sorted(p for p in dft_root.iterdir() if p.is_dir()):
            mol = folder.name
            td = root / "tddft" / mol / f"{mol}_tddft.log"
            item = {"id": mol, "cohort": cohort, "dft": read_opt(folder / f"{mol}_dft.log"), "tddft": read_td(td)}
            registry.append(item)
    (REPORTS / "v05_quantum_registry.json").write_text(json.dumps(registry, indent=2) + "\n")
    passed = [
        row for row in registry
        if row["dft"]["normal"] and row["dft"]["stationary"] and row["dft"]["charge_spin"]
        and row["tddft"]["normal"] and row["tddft"]["cam"] and row["tddft"]["root_set_1_to_5"]
    ]

    done = {row["id"] for row in passed if row["id"].startswith("EGV03_")}
    dft_jobs = []
    for folder in sorted((ROOT / "quantum_v03/pm6").glob("EGV03_*")):
        mol = folder.name
        if mol in done:
            continue
        retry = ROOT / "quantum_v04/pm6_retry1" / mol / f"{mol}_pm6.log"
        original = folder / f"{mol}_pm6.log"
        if pm6_stationary(retry):
            dft_jobs.append(f"{mol}\tretry")
        elif pm6_stationary(original):
            dft_jobs.append(f"{mol}\toriginal")
    (REPORTS / "v05_dft_remaining.txt").write_text("\n".join(dft_jobs) + "\n")
    before_jobs = []
    for folder in sorted((ROOT / "quantum_v04/before_pm6").glob("EGV04B_*")):
        mol = folder.name
        if pm6_stationary(folder / f"{mol}_pm6.log"):
            before_jobs.append(mol)
    (REPORTS / "v05_before_dft.txt").write_text("\n".join(before_jobs) + "\n")

    panels = json.loads((REPORTS / "v04_panels.json").read_text())
    signatures = []
    for panel in panels:
        sides = []
        changes = []
        for partner in panel["partners"]:
            ident = json.loads((ROOT / "quantum_v03/pm6" / partner["after_id"] / "atom_identity.json").read_text())
            sides.append(ident.get("edited_side"))
            changes.append(ident.get("atom_change"))
        same_change = changes[0] == changes[1]
        same_side = sides[0] == sides[1]
        signatures.append({
            "id": panel["id"],
            "op": panel["op"],
            "parent": panel["parent"],
            "same_atom_change": same_change,
            "same_edited_side": same_side,
            "relation": "same_parent_edit_different_partner" if same_change and same_side else "NOT_THE_SAME_EDIT",
            "label": "context_dependent_response_contrast",
        })
    (REPORTS / "v05_panel_signatures.json").write_text(json.dumps(signatures, indent=2) + "\n")

    excluded = set()
    for path in (ROOT / "quantum_v03/pm6").glob("*/atom_identity.json"):
        row = json.loads(path.read_text())
        if row.get("after"):
            excluded.add(row["after"])
        if row.get("before"):
            excluded.add(row["before"])
    for path in (ROOT / "quantum_v02/pm6").glob("*/provenance.json"):
        row = json.loads(path.read_text())
        if row.get("mapped_smiles"):
            excluded.add(row["mapped_smiles"])
    (REPORTS / "v05_excluded_smiles.json").write_text(json.dumps(sorted(excluded)) + "\n")
    print(json.dumps({
        "registry": len(registry),
        "qa_passed": len(passed),
        "dft_remaining": len(dft_jobs),
        "before_dft": before_jobs,
        "signatures": signatures,
        "excluded": len(excluded),
    }, indent=2))


if __name__ == "__main__":
    main()
