#!/usr/bin/env python3
"""Scientific QA for the finished V0.2 pilot, including Gaussian atom identity."""
from __future__ import annotations

import json
import re
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem

QM = Path("/data/horse/ws/yali862c-eg_phase2_20261212/quantum_v02")
CANDIDATES = Path("/data/horse/ws/yali862c-eg_phase2_20261212/enumeration_v02_batch/candidates.jsonl")
OUT = Path("/home/h3/yali862c/ExcitationGenesis/phase2_production/reports/v02_scientific_qa.json")
MAPS = Path("/home/h3/yali862c/ExcitationGenesis/phase2_production/reports/v02_atom_maps")
EXCITED = re.compile(
    r"Excited State\s+(\d+):\s+\S+\s+([0-9.]+) eV\s+([0-9.]+) nm\s+f=([0-9.]+)"
)


def eigenvalues(text: str, kind: str) -> list[float]:
    vals = []
    token = f"{kind}. eigenvalues"
    for line in text.splitlines():
        if token in line and "Alpha" in line:
            vals.extend(float(x) for x in line.split("--", 1)[1].split())
        elif vals and token not in line:
            break
    return vals


def legacy_embed(smiles: str):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError("unreadable smiles")
    for atom in mol.GetAtoms():
        atom.SetAtomMapNum(0)
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = 531
    if AllChem.EmbedMolecule(mol, params) != 0:
        raise ValueError("embed failed")
    AllChem.MMFFOptimizeMolecule(mol, maxIters=200)
    return mol


def gjf_rows(path: Path):
    rows = []
    for line in path.read_text(encoding="utf8").splitlines():
        parts = line.split()
        if len(parts) == 4 and parts[0].isalpha():
            try:
                rows.append((parts[0], float(parts[1]), float(parts[2]), float(parts[3])))
            except ValueError:
                continue
    return rows


def atom_records(canonical: str, mapped_smiles: str):
    can = Chem.MolFromSmiles(canonical)
    mapped = Chem.MolFromSmiles(mapped_smiles)
    if can is None or mapped is None:
        raise ValueError("smiles")
    matches = mapped.GetSubstructMatches(can, uniquify=False)
    embedded = legacy_embed(canonical)
    records = []
    n_heavy = can.GetNumAtoms()
    for atom in embedded.GetAtoms():
        record = {"gaussian_index": atom.GetIdx() + 1, "element": atom.GetSymbol()}
        if atom.GetIdx() < n_heavy:
            choices = sorted({mapped.GetAtomWithIdx(match[atom.GetIdx()]).GetAtomMapNum() for match in matches})
            record.update(role="heavy", map_choices=choices, unique=len(choices) == 1)
            if len(choices) == 1:
                record["map"] = choices[0]
        else:
            parent = atom.GetNeighbors()[0]
            parent_choices = sorted(
                {mapped.GetAtomWithIdx(match[parent.GetIdx()]).GetAtomMapNum() for match in matches}
            )
            record.update(
                role="hydrogen",
                parent_gaussian_index=parent.GetIdx() + 1,
                parent_map_choices=parent_choices,
                unique=len(parent_choices) == 1,
            )
        records.append(record)
    status = "PROVEN_UNIQUE" if matches and all(row["unique"] for row in records) else (
        "SYMMETRY_EQUIVALENT" if len(matches) > 1 else "UNRESOLVED"
    )
    return embedded, records, status, len(matches)


def main():
    library = {json.loads(line)["id"]: json.loads(line) for line in CANDIDATES.read_text(encoding="utf8").splitlines()}
    MAPS.mkdir(parents=True, exist_ok=True)
    molecules = []
    for prov_path in sorted(QM.glob("pm6/*/provenance.json")):
        prov = json.loads(prov_path.read_text(encoding="utf8"))
        mol_id = prov["id"]
        row = library[prov["enumeration_id"]]
        embedded, records, status, n_matches = atom_records(row["after"], row["mapped_product"])
        gjf = gjf_rows(prov_path.parent / f"{mol_id}_pm6.gjf")
        conf = embedded.GetConformer()
        coord_ok = len(gjf) == embedded.GetNumAtoms() and all(
            gjf[i][0] == embedded.GetAtomWithIdx(i).GetSymbol()
            and max(abs(gjf[i][k + 1] - conf.GetAtomPosition(i)[k]) for k in range(3)) < 1e-4
            for i in range(len(gjf))
        )
        item = {
            "id": mol_id,
            "op": prov["op"],
            "parent": prov["parent"],
            "fixed": prov["fixed"],
            "heavy_atoms": row["heavy_atoms"],
            "atom_map_status": status,
            "atom_map_matches": n_matches,
            "input_geometry_reproduced": coord_ok,
        }
        for level, route in (("pm6", "PM6"), ("dft", "B3LYP/6-31G(d)")):
            log_path = QM / level / mol_id / f"{mol_id}_{level}.log"
            if not log_path.exists():
                item[level] = None
                continue
            text = log_path.read_text(errors="replace")
            tail = text.rsplit("Optimization completed", 1)[-1]
            occ = eigenvalues(tail, "occ")
            virt = eigenvalues(tail, "virt")
            item[level] = {
                "normal": "Normal termination" in text and "Error termination" not in text,
                "stationary": "Stationary point found" in text,
                "charge_spin": "Charge =  0 Multiplicity = 1" in text,
                "route": route in text,
                "homo_hartree": occ[-1] if occ else None,
                "lumo_hartree": virt[0] if virt else None,
            }
        td_path = QM / "tddft" / mol_id / f"{mol_id}_tddft.log"
        if td_path.exists():
            text = td_path.read_text(errors="replace")
            item["tddft"] = {
                "normal": "Normal termination" in text and "Error termination" not in text,
                "route": "CAM-B3LYP" in text,
                "roots": [
                    {"root": int(a), "energy_eV": float(b), "wavelength_nm": float(c), "oscillator": float(d)}
                    for a, b, c, d in EXCITED.findall(text)
                ],
            }
        else:
            item["tddft"] = None
        (MAPS / f"{mol_id}.json").write_text(
            json.dumps(
                {
                    "id": mol_id,
                    "status": status,
                    "matches": n_matches,
                    "mapped_product": row["mapped_product"],
                    "canonical_input": row["after"],
                    "gaussian_atoms": records,
                },
                indent=2,
            )
            + "\n",
            encoding="utf8",
        )
        molecules.append(item)
    report = {
        "molecules": len(molecules),
        "pm6_passed": sum(bool(row["pm6"] and row["pm6"]["normal"] and row["pm6"]["stationary"]) for row in molecules),
        "dft_present": sum(row["dft"] is not None for row in molecules),
        "dft_passed": sum(bool(row["dft"] and row["dft"]["normal"] and row["dft"]["stationary"]) for row in molecules),
        "tddft_passed": sum(bool(row["tddft"] and row["tddft"]["normal"] and len(row["tddft"]["roots"]) == 5) for row in molecules),
        "geometry_reproduced": sum(row["input_geometry_reproduced"] for row in molecules),
        "maps_unique": sum(row["atom_map_status"] == "PROVEN_UNIQUE" for row in molecules),
        "maps_symmetry": sum(row["atom_map_status"] == "SYMMETRY_EQUIVALENT" for row in molecules),
        "archive_overlap": "UNKNOWN",
        "items": molecules,
    }
    OUT.write_text(json.dumps(report, indent=2) + "\n", encoding="utf8")
    print(json.dumps({k: report[k] for k in report if k != "items"}, indent=2))


if __name__ == "__main__":
    main()
