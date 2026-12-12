#!/usr/bin/env python3
"""Read existing quantum JSON and build the first ExcitationGenesis tables.

Does not run Gaussian and does not write checkpoints or wavefunctions.
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

ROOT = Path("/home/h3/yali862c/ExcitationGenesis")
PATHS = json.loads((ROOT / "config/paths.json").read_text())
OUT = ROOT / "phase1_pilot/extracted"
ANALYSIS = ROOT / "phase1_pilot/analysis"
REPORTS = ROOT / "phase1_pilot/reports"
ATLAS = ROOT / "phase2_atlas"
FIGURES = ROOT / "figures/source_data"

PANELS = {
    "P2": {"y00": "D330_A709", "y10": "D191_A709", "y01": "D330_A711", "y11": "D191_A711",
           "donor_ref": "D330", "donor_edit": "D191", "acceptor_ref": "A709", "acceptor_edit": "A711"},
    "P3": {"y00": "D348_A709", "y10": "D218_A709", "y01": "D348_A711", "y11": "D218_A711",
           "donor_ref": "D348", "donor_edit": "D218", "acceptor_ref": "A709", "acceptor_edit": "A711"},
    "P1": {"y00": "D213_A709", "y10": "D285_A709", "y01": "D213_A711", "y11": "D285_A711",
           "donor_ref": "D213", "donor_edit": "D285", "acceptor_ref": "A709", "acceptor_edit": "A711"},
}
ORDER = ["P2", "P3", "P1"]


def load_ids(path: Path) -> set[str]:
    return {line.strip() for line in path.read_text().splitlines() if line.strip()}


def read_json(path: Path):
    if not path.is_file():
        return None
    return json.loads(path.read_text())


def pointer(mol: str) -> Path | None:
    path = Path(PATHS["workspace_pointers"]) / f"{mol}.txt"
    if not path.is_file():
        return None
    root = Path(path.read_text().strip())
    return root / mol if (root / mol).is_dir() else root


def find(base: Path | None, name: str) -> Path | None:
    if base is None:
        return None
    for rel in (f"pm6/{name}", f"dft/{name}", f"tddft/{name}", name):
        candidate = base / rel
        if candidate.is_file():
            return candidate
    return None


def add_row(rows, **kwargs):
    value = kwargs.get("value")
    if value is None:
        kwargs["status"] = "MISSING"
    else:
        kwargs["status"] = kwargs.get("status") or "PRESENT"
    rows.append(kwargs)


def extract_molecule(mol: str, rows: list[dict]) -> dict:
    base = pointer(mol)
    excitation_path = find(base, f"{mol}_excitation.json")
    properties_path = find(base, f"{mol}_properties.json")
    dft_meta_path = find(base, f"{mol}_metadata.json")
    pm6_path = find(base, f"{mol}_pm6.json")
    sidecar_path = find(base, f"{mol}_sidecar.json")
    td_log = find(base, f"{mol}_tddft.log")
    excitation = read_json(excitation_path) if excitation_path else None
    dft_meta = None
    # DFT and TDDFT each have a metadata file. Prefer the DFT-route record.
    if base is not None:
        for candidate in (base / "dft" / f"{mol}_metadata.json", base / "tddft" / f"{mol}_metadata.json"):
            data = read_json(candidate)
            if isinstance(data, dict) and "homo_ev" in data:
                dft_meta = data
                dft_meta_path = candidate
                break
    pm6 = read_json(pm6_path) if pm6_path else None
    sidecar = read_json(sidecar_path) if sidecar_path else None
    source = "excitation.json"
    if isinstance(excitation, dict):
        for state in excitation.get("excited_states_summary") or []:
            root = state.get("state")
            for key, unit in (("energy_ev", "eV"), ("wavelength_nm", "nm"), ("oscillator_strength", "dimensionless")):
                add_row(rows, molecule=mol, quantity=key, state=root, scope="root_index",
                        value=state.get(key), unit=unit, method=excitation.get("method"),
                        source_file=str(excitation_path), protocol="CAM-B3LYP/6-31G(d) TD nstates=5")
        dipole = excitation.get("transition_dipole_moment_au") or {}
        for key in ("x", "y", "z", "magnitude"):
            add_row(rows, molecule=mol, quantity=f"transition_dipole_{key}", state=excitation.get("root"),
                    scope="analyzed_root", value=dipole.get(key), unit="a.u.",
                    method=excitation.get("method"), source_file=str(excitation_path),
                    protocol="analyzed TD root only")
        hole = excitation.get("hole_electron_analysis") or {}
        for key, unit in (
            ("Sm_index_au", "a.u."), ("Sr_index_au", "a.u."), ("D_index_angstrom", "angstrom"),
            ("H_CT_angstrom", "angstrom"), ("t_index_angstrom", "angstrom"),
            ("HDI", "dimensionless"), ("EDI", "dimensionless"),
        ):
            add_row(rows, molecule=mol, quantity=key, state=excitation.get("root"), scope="analyzed_root",
                    value=hole.get(key), unit=unit, method=excitation.get("method"),
                    source_file=str(excitation_path), protocol="Multiwfn hole-electron on analyzed root")
        dipole_change = (hole.get("dipole_change_from_ground_au") or {}).get("norm")
        add_row(rows, molecule=mol, quantity="dipole_change_norm", state=excitation.get("root"),
                scope="analyzed_root", value=dipole_change, unit="a.u.", method=excitation.get("method"),
                source_file=str(excitation_path), protocol="analyzed root")
        for key, unit in (
            ("hole_on_donor_fraction", "fraction"), ("hole_on_acceptor_fraction", "fraction"),
            ("electron_on_donor_fraction", "fraction"), ("electron_on_acceptor_fraction", "fraction"),
        ):
            add_row(rows, molecule=mol, quantity=key, state=excitation.get("root"), scope="analyzed_root",
                    value=(excitation.get("fragment_analysis") or {}).get(key), unit=unit,
                    method=excitation.get("method"), source_file=str(excitation_path),
                    protocol="fragment population of analyzed root")
        for key in ("Q_D_to_A_au", "Q_A_to_D_au", "net_CT_D_to_A_au"):
            add_row(rows, molecule=mol, quantity=key, state=excitation.get("root"), scope="analyzed_root",
                    value=(excitation.get("ifct_analysis") or {}).get(key), unit="a.u.",
                    method=excitation.get("method"), source_file=str(excitation_path),
                    protocol="IFCT; null is missing, not zero")
        coulomb = excitation.get("exciton_binding_energy") or {}
        for key, unit in (("coulomb_attraction_au", "a.u."), ("coulomb_attraction_eV", "eV"),
                          ("coulomb_attraction_eV_eps3p5_proxy", "eV")):
            add_row(rows, molecule=mol, quantity=key, state=excitation.get("root"), scope="analyzed_root",
                    value=coulomb.get(key), unit=unit, method=excitation.get("method"),
                    source_file=str(excitation_path), protocol="raw Coulomb or screened proxy")
    if isinstance(dft_meta, dict):
        for key, unit in (("homo_ev", "eV"), ("lumo_ev", "eV"), ("homo_lumo_gap_ev", "eV"),
                          ("scf_energy_hartree", "Hartree"), ("dipole_debye", "Debye")):
            add_row(rows, molecule=mol, quantity=f"dft_{key}", state="S0", scope="ground_state",
                    value=dft_meta.get(key), unit=unit, method=dft_meta.get("method"),
                    source_file=str(dft_meta_path), protocol="B3LYP/6-31G(d) optimized SCF")
    if isinstance(pm6, dict):
        orbitals = pm6.get("orbital_energies") or {}
        for key, unit in (("homo_hartree", "Hartree"), ("lumo_hartree", "Hartree"), ("gap_ev", "eV")):
            add_row(rows, molecule=mol, quantity=f"pm6_{key}", state="S0", scope="ground_state_pm6",
                    value=orbitals.get(key), unit=unit, method="PM6", source_file=str(pm6_path),
                    protocol="PM6 SCF; not interchangeable with B3LYP eigenvalues")
    nto_hits = []
    if base is not None and (base / "tddft").is_dir():
        nto_hits = [p.name for p in (base / "tddft").iterdir() if "nto" in p.name.lower() or p.suffix == ".cub"]
    return {
        "molecule": mol,
        "workspace": str(base) if base else "",
        "canonical_smiles": (sidecar or {}).get("canonical_smiles") if isinstance(sidecar, dict) else None,
        "donor_smiles": (sidecar or {}).get("donor_smiles") if isinstance(sidecar, dict) else None,
        "acceptor_smiles": (sidecar or {}).get("acceptor_smiles") if isinstance(sidecar, dict) else None,
        "num_atoms_sidecar": (sidecar or {}).get("num_atoms") if isinstance(sidecar, dict) else None,
        "charge": (dft_meta or {}).get("charge") if isinstance(dft_meta, dict) else None,
        "multiplicity": (dft_meta or {}).get("multiplicity") if isinstance(dft_meta, dict) else None,
        "dft_normal_termination": (dft_meta or {}).get("normal_termination") if isinstance(dft_meta, dict) else None,
        "td_log_present": bool(td_log),
        "properties_json_present": bool(properties_path),
        "n_roots": len((excitation or {}).get("excited_states_summary") or []) if isinstance(excitation, dict) else 0,
        "nto_or_cube_files": nto_hits,
        "source_note": source,
    }


def value_map(rows: list[dict]) -> dict:
    out = {}
    for row in rows:
        if row["status"] != "PRESENT":
            continue
        out[(row["molecule"], row["quantity"], row["state"], row["scope"])] = row["value"]
    return out


def interactions(rows: list[dict]) -> list[dict]:
    lookup = value_map(rows)
    keys = sorted({(row["quantity"], row["state"], row["scope"], row["unit"]) for row in rows})
    result = []
    for panel, spec in PANELS.items():
        for quantity, state, scope, unit in keys:
            endpoints = {}
            missing = []
            for label in ("y00", "y10", "y01", "y11"):
                mol = spec[label]
                key = (mol, quantity, state, scope)
                if key not in lookup:
                    missing.append(label)
                    endpoints[label] = None
                else:
                    endpoints[label] = lookup[key]
            record = {
                "panel": panel, "quantity": quantity, "state": state, "scope": scope, "unit": unit,
                "analysis": "lowest_root" if scope == "analyzed_root" or (scope == "root_index" and state == 1) else scope,
                **{label: endpoints[label] for label in ("y00", "y10", "y01", "y11")},
                "missing_endpoints": ",".join(missing),
            }
            if missing:
                record.update({"delta_d_a0": None, "delta_d_a1": None, "delta_a_d0": None,
                               "delta_a_d1": None, "interaction": None, "status": "INCOMPLETE"})
            else:
                y00, y10, y01, y11 = (endpoints[k] for k in ("y00", "y10", "y01", "y11"))
                record.update({
                    "delta_d_a0": y10 - y00,
                    "delta_d_a1": y11 - y01,
                    "delta_a_d0": y01 - y00,
                    "delta_a_d1": y11 - y10,
                    "interaction": y11 - y10 - y01 + y00,
                    "status": "COMPUTED_NO_ERROR_BAR",
                })
            result.append(record)
    return result


def library_lines():
    comp = Path(PATHS["components"])
    donors = (comp / "donor_60k_EXPANDED_V3.txt").read_text().splitlines()
    acceptors = (comp / "acceptor_60k_EXPANDED_V3.txt").read_text().splitlines()
    return donors, acceptors


def diagnose_d213() -> dict:
    sys.path.insert(0, str(Path(PATHS["origin_mapping"]).parent))
    from pm6_origin_mapping import build_reference_mol
    donors, acceptors = library_lines()
    record = read_json(Path(PATHS["source_records"]) / "D213_A711.json")
    mol = Chem.MolFromMolBlock(record["mol_block"], removeHs=False)
    heavy = Chem.RemoveHs(mol)
    donor = donors[212]
    acceptor = acceptors[710]
    labeled = build_reference_mol(Chem.Mol(mol), donor, acceptor)
    unknown = []
    for atom in labeled.GetAtoms():
        origin = atom.GetProp("origin") if atom.HasProp("origin") else "unset"
        if origin not in {"donor", "acceptor"}:
            unknown.append({
                "index": atom.GetIdx(),
                "symbol": atom.GetSymbol(),
                "degree": atom.GetDegree(),
                "origin": origin,
            })
    labeled_heavy = build_reference_mol(Chem.Mol(heavy), donor, acceptor)
    unknown_heavy = [
        atom.GetIdx() for atom in labeled_heavy.GetAtoms()
        if not atom.HasProp("origin") or atom.GetProp("origin") not in {"donor", "acceptor"}
    ]
    symbols = {}
    for atom in mol.GetAtoms():
        symbols[atom.GetSymbol()] = symbols.get(atom.GetSymbol(), 0) + 1
    return {
        "source_smiles": record.get("smiles"),
        "library_donor": donor,
        "library_acceptor": acceptor,
        "mol_block_atoms": mol.GetNumAtoms(),
        "composition": symbols,
        "unknown_with_explicit_h": unknown,
        "unknown_count_with_explicit_h": len(unknown),
        "unknown_heavy_indices": unknown_heavy,
        "heavy_atom_count": heavy.GetNumAtoms(),
        "conclusion": (
            "The historical refusal happens because build_reference_mol labels only the heavy-atom "
            "substructure match, while this source mol_block still contains explicit hydrogens. "
            "Those hydrogens stay origin=unknown. Removing explicit H before labeling leaves no unknown heavy atom."
            if not unknown_heavy and unknown else
            "Unknown atoms remain after removing explicit hydrogens; this is not only a hydrogen-label issue."
        ),
    }


def parent_key(smiles: str):
    mol = Chem.MolFromSmiles(smiles.replace("[A]", "[*:1]"))
    if mol is None:
        return None
    sites = []
    remove = []
    fluorines = 0
    methoxys = 0
    for atom in mol.GetAtoms():
        if atom.GetSymbol() == "F" and atom.GetDegree() == 1:
            fluorines += 1
            parent = atom.GetNeighbors()[0]
            sites.append(("F", parent.GetIdx()))
            remove.append(atom.GetIdx())
        if atom.GetSymbol() != "O" or atom.GetDegree() != 2:
            continue
        nbrs = list(atom.GetNeighbors())
        methyl = [n for n in nbrs if n.GetSymbol() == "C" and n.GetDegree() == 1 and n.GetTotalNumHs() == 3]
        other = [n for n in nbrs if n not in methyl]
        if len(methyl) == 1 and len(other) == 1 and other[0].GetIsAromatic():
            methoxys += 1
            sites.append(("OMe", other[0].GetIdx()))
            remove.extend([atom.GetIdx(), methyl[0].GetIdx()])
    if fluorines + methoxys == 0:
        return None
    editable = Chem.RWMol(mol)
    for idx in sorted(set(remove), reverse=True):
        editable.RemoveAtom(idx)
    parent = editable.GetMol()
    try:
        Chem.SanitizeMol(parent)
    except Exception:
        return None
    dummy = [atom.GetIdx() for atom in mol.GetAtoms() if atom.GetAtomicNum() == 0]
    if len(dummy) != 1:
        return None
    distances = tuple(sorted(
        len(Chem.GetShortestPath(mol, carbon_idx, dummy[0])) - 1
        for _kind, carbon_idx in sites
    ))
    return {
        "parent": Chem.MolToSmiles(parent, canonical=True),
        "formula": rdMolDescriptors.CalcMolFormula(parent),
        "n_f": fluorines,
        "n_ome": methoxys,
        "site_distance_to_attachment": distances,
    }


def alternative_quartets(full_ids: set[str]) -> list[dict]:
    donors, acceptors = library_lines()
    grouped = {}
    for index, smiles in enumerate(donors, start=1):
        parsed = parent_key(smiles)
        if not parsed:
            continue
        if not ({f"D{index}_A709", f"D{index}_A711"} <= full_ids):
            continue
        grouped.setdefault((parsed["parent"], parsed["site_distance_to_attachment"]), []).append({
            "donor": f"D{index}", "smiles": smiles, **parsed,
        })
    found = []
    for (parent, site), members in grouped.items():
        f_only = [m for m in members if m["n_f"] == 1 and m["n_ome"] == 0]
        ome_only = [m for m in members if m["n_f"] == 0 and m["n_ome"] == 1]
        for left in f_only:
            for right in ome_only:
                found.append({
                    "edit": "single_F_to_OMe_candidate",
                    "parent": parent,
                    "site_distance_to_attachment": list(site),
                    "donor_f": left["donor"],
                    "donor_ome": right["donor"],
                    "acceptors": ["A709", "A711"],
                    "complete_in_full_xy": True,
                    "same_site_by_distance": True,
                })
    return found


def write_csv(path: Path, rows: list[dict]):
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = []
    for row in rows:
        for key in row:
            if key not in fields:
                fields.append(key)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def main():
    for path in (OUT, ANALYSIS, REPORTS, ATLAS / "reports", FIGURES):
        path.mkdir(parents=True, exist_ok=True)
    molecules = []
    for panel in ORDER:
        for label in ("y00", "y10", "y01", "y11"):
            mol = PANELS[panel][label]
            if mol not in molecules:
                molecules.append(mol)
    rows = []
    coverage = [extract_molecule(mol, rows) for mol in molecules]
    inter = interactions(rows)
    diagnosis = diagnose_d213()
    full_ids = load_ids(Path(PATHS["full_xy_ids"]))
    alternatives = alternative_quartets(full_ids)
    write_csv(OUT / "pilot12_quantum_properties.csv", rows)
    write_csv(ANALYSIS / "p2_p3_p1_interactions.csv", inter)
    write_csv(FIGURES / "figure2_interactions.csv", [row for row in inter if row["panel"] in {"P2", "P3"}])
    (ANALYSIS / "d213_a711_diagnosis.json").write_text(json.dumps(diagnosis, indent=2))
    (ATLAS / "chemical_edit_registry" / "pilot_f_ome_alternatives.json").write_text(json.dumps(alternatives, indent=2))
    (OUT / "pilot12_coverage.json").write_text(json.dumps(coverage, indent=2))
    print(json.dumps({
        "rows": len(rows),
        "interactions": len(inter),
        "computed": sum(row["status"] == "COMPUTED_NO_ERROR_BAR" for row in inter),
        "d213_unknown_explicit_h": diagnosis["unknown_count_with_explicit_h"],
        "d213_unknown_heavy": diagnosis["unknown_heavy_indices"],
        "alternative_complete_quartets": len(alternatives),
    }, indent=2))


if __name__ == "__main__":
    main()
