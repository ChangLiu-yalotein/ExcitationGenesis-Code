#!/usr/bin/env python3
"""Build Chemical Genome Library V1 from the frozen D/A parent libraries.

Fragments are structural records. They are not assigned molecular excitation
energies or orbital eigenvalues.
"""
from __future__ import annotations

import json
import sqlite3
import sys
from collections import defaultdict
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import BRICS, Recap
from rdkit.Chem.Scaffolds import MurckoScaffold

ROOT = Path("/home/h3/yali862c/ExcitationGenesis")
sys.path.insert(0, str(ROOT / "phase1_pilot/scripts"))
from chemical_edit import compare_components, core_key  # noqa: E402

ADAPTER = Path(
    "/home/h3/yali862c/ExcitationNexus_Jobs/molecules/3d_gen_results/"
    "all_molecules_calculation/v31_assembly"
)
sys.path.insert(0, str(ADAPTER))
from official_adapter import parent_mol  # noqa: E402

PATHS = json.loads((ROOT / "config/paths.json").read_text())
COMP = Path(PATHS["components"])
WS = Path(PATHS["phase2_ws"]) / "genome"
HOME_REPORT = ROOT / "phase2_production/reports"


def load_library():
    donors = (COMP / "donor_60k_EXPANDED_V3.txt").read_text().splitlines()
    acceptors = (COMP / "acceptor_60k_EXPANDED_V3.txt").read_text().splitlines()
    return donors, acceptors


def terminal_sites(mol: Chem.Mol):
    found = []
    for atom in mol.GetAtoms():
        if atom.GetSymbol() in {"F", "Cl"} and atom.GetDegree() == 1:
            parent = atom.GetNeighbors()[0]
            found.append((atom.GetSymbol(), parent.GetIdx(), [atom.GetIdx()]))
        if atom.GetSymbol() == "O" and atom.GetDegree() == 2:
            neighbors = list(atom.GetNeighbors())
            methyl = [
                item for item in neighbors
                if item.GetSymbol() == "C" and item.GetDegree() == 1 and item.GetTotalNumHs() == 3
            ]
            other = [item for item in neighbors if item not in methyl]
            if len(methyl) == 1 and len(other) == 1 and other[0].GetIsAromatic():
                found.append(("OMe", other[0].GetIdx(), [atom.GetIdx(), methyl[0].GetIdx()]))
        if atom.GetSymbol() == "N" and atom.GetDegree() == 1:
            carbon = atom.GetNeighbors()[0]
            if carbon.GetSymbol() == "C" and carbon.GetDegree() == 2:
                other = [item for item in carbon.GetNeighbors() if item.GetIdx() != atom.GetIdx()]
                if len(other) == 1 and other[0].GetIsAromatic():
                    found.append(("CN", other[0].GetIdx(), [atom.GetIdx(), carbon.GetIdx()]))
    return found


def heterocycles(mol: Chem.Mol):
    rows = []
    for ring in mol.GetRingInfo().AtomRings():
        atoms = [mol.GetAtomWithIdx(index) for index in ring]
        symbols = sorted({atom.GetSymbol() for atom in atoms if atom.GetSymbol() != "C"})
        if not symbols:
            continue
        rows.append((tuple(ring), symbols))
    return rows


def flexible_chains(mol: Chem.Mol):
    rows = []
    seen = set()
    for atom in mol.GetAtoms():
        if atom.GetIsAromatic() or atom.GetSymbol() != "C":
            continue
        if any(item.GetIsAromatic() for item in atom.GetNeighbors()):
            stack = [atom.GetIdx()]
            chain = []
            while stack:
                current = stack.pop()
                if current in seen:
                    continue
                node = mol.GetAtomWithIdx(current)
                if node.GetIsAromatic() or node.GetSymbol() not in {"C", "O", "N"}:
                    continue
                if node.GetSymbol() != "C" and not any(item.GetSymbol() == "C" for item in node.GetNeighbors()):
                    continue
                seen.add(current)
                chain.append(current)
                for neighbor in node.GetNeighbors():
                    if neighbor.GetIdx() not in seen and not neighbor.GetIsAromatic():
                        stack.append(neighbor.GetIdx())
            if len(chain) >= 2:
                rows.append(tuple(sorted(chain)))
    return rows


def bridge_bonds(mol: Chem.Mol):
    rings = mol.GetRingInfo()
    rows = []
    for bond in mol.GetBonds():
        a = bond.GetBeginAtom()
        b = bond.GetEndAtom()
        if not (a.GetIsAromatic() and b.GetIsAromatic()):
            continue
        if rings.NumBondRings(bond.GetIdx()):
            continue
        if bond.GetBondType() == Chem.BondType.SINGLE:
            rows.append((a.GetIdx(), b.GetIdx()))
    return rows


def add_gene(store, seen, kind, key, parent_kind, parent_index, atoms, detail):
    if not key:
        return
    identity = (kind, key)
    if identity not in seen:
        seen[identity] = len(seen) + 1
        store["genes"].append((seen[identity], kind, key))
    store["occurrences"].append((
        seen[identity], parent_kind, parent_index, json.dumps(atoms), json.dumps(detail),
    ))


def fragment_parent(store, seen, kind, index, smiles):
    mol, anchor = parent_mol(smiles)
    try:
        Chem.SanitizeMol(Chem.Mol(mol))
    except Exception as exc:
        store["errors"].append({
            "parent": f"{kind}{index}",
            "method": "sanitize",
            "error": str(exc),
            "brics": "not_run",
            "recap": "not_run",
        })
        return None, {"sanitize_failed": True}
    canonical = Chem.MolToSmiles(mol, canonical=True)
    add_gene(store, seen, "G6_attachment_port", f"{mol.GetAtomWithIdx(anchor).GetSymbol()}", kind, index, [anchor], {"parent_smiles": canonical})
    try:
        scaffold = MurckoScaffold.GetScaffoldForMol(mol)
        add_gene(store, seen, "G1_backbone", Chem.MolToSmiles(scaffold, canonical=True), kind, index, [], {"method": "bemis_murcko"})
    except Exception as exc:
        store["errors"].append({"parent": f"{kind}{index}", "method": "murcko", "error": str(exc)})
    try:
        for piece in BRICS.BRICSDecompose(mol, returnMols=False):
            add_gene(store, seen, "G_brics", piece, kind, index, [], {"method": "brics"})
    except Exception as exc:
        store["errors"].append({"parent": f"{kind}{index}", "method": "brics", "error": str(exc)})
    try:
        tree = Recap.RecapDecompose(mol)
        if tree is not None:
            for leaf in tree.GetLeaves().values():
                add_gene(store, seen, "G_recap", leaf.smiles, kind, index, [], {"method": "recap"})
    except Exception as exc:
        store["errors"].append({"parent": f"{kind}{index}", "method": "recap", "error": str(exc)})
    for label, site, atoms in terminal_sites(mol):
        add_gene(store, seen, "G4_substituent", label, kind, index, atoms, {"site": site})
    for ring, symbols in heterocycles(mol):
        add_gene(store, seen, "G2_heterocycle", "".join(symbols) + f"_size{len(ring)}", kind, index, list(ring), {})
    for chain in flexible_chains(mol):
        add_gene(store, seen, "G5_flexible_chain", f"n{len(chain)}", kind, index, list(chain), {})
    bridges = bridge_bonds(mol)
    if bridges:
        add_gene(store, seen, "G3_bridge", f"biaryl_single_{len(bridges)}", kind, index, [item for bond in bridges for item in bond], {"bonds": bridges})
    fused = sum(1 for ring in mol.GetRingInfo().AtomRings() if len(ring) >= 5)
    if fused >= 2:
        add_gene(store, seen, "G7_rigidifying", f"rings_{fused}", kind, index, [], {})
    record = core_key(smiles)
    return canonical, record


def regression(donors, acceptors):
    named = {
        "D330_D191": compare_components(donors[329], donors[190]),
        "D348_D218": compare_components(donors[347], donors[217]),
        "D213_D285": compare_components(donors[212], donors[284]),
        "A709_A711": compare_components(acceptors[708], acceptors[710]),
        "D188_D262": compare_components(donors[187], donors[261]),
    }
    expected = {
        "D330_D191": True,
        "D348_D218": True,
        "D213_D285": True,
        "A709_A711": True,
        "D188_D262": False,
    }
    failures = [name for name, wanted in expected.items() if named[name]["same_site"] is not wanted]
    if failures:
        raise SystemExit(f"same-site regression failed: {failures}")
    return {name: row["classification"] for name, row in named.items()}


def atlas(donors, acceptors, donor_cores, acceptor_cores):
    ids = [line.strip() for line in Path(PATHS["full_xy_ids"]).read_text().splitlines() if line.strip()]
    neighbors = defaultdict(set)
    acceptor_neighbors = defaultdict(set)
    for mol in ids:
        donor, acceptor = mol.split("_")
        neighbors[int(donor[1:])].add(int(acceptor[1:]))
        acceptor_neighbors[int(acceptor[1:])].add(int(donor[1:]))
    groups = defaultdict(list)
    for index, record in donor_cores.items():
        if record.get("same_site_key") and record.get("kind"):
            groups[record["same_site_key"]].append((index, record["kind"]))
    pairs = []
    quartet_examples = []
    for core, members in groups.items():
        for left in range(len(members)):
            for right in range(left + 1, len(members)):
                i, kind_i = members[left]
                j, kind_j = members[right]
                if kind_i == kind_j:
                    continue
                shared = neighbors[i] & neighbors[j]
                if not shared:
                    continue
                pairs.append((f"D{i}", f"D{j}", kind_i, kind_j, len(shared)))
                for acceptor in sorted(shared)[:5]:
                    quartet_examples.append((f"D{i}", f"D{j}", f"A{acceptor}"))
    return {
        "n_ids": len(ids),
        "n_donors_observed": len(neighbors),
        "n_acceptors_observed": len(acceptor_neighbors),
        "n_same_site_donor_pairs_with_shared_acceptors": len(pairs),
        "n_shared_acceptor_slots": sum(item[4] for item in pairs),
        "pair_examples": pairs[:30],
        "quartet_examples": quartet_examples[:50],
        "note": "Counts are shared-acceptor slots, not expanded 1.14e9 ID cycles. Full quartet rows are not stored.",
    }


def main():
    donors, acceptors = load_library()
    checks = regression(donors, acceptors)
    store = {"genes": [], "occurrences": [], "errors": []}
    seen = {}
    donor_cores = {}
    acceptor_cores = {}
    for index, smiles in enumerate(donors, start=1):
        _canonical, record = fragment_parent(store, seen, "D", index, smiles)
        donor_cores[index] = record
    for index, smiles in enumerate(acceptors, start=1):
        _canonical, record = fragment_parent(store, seen, "A", index, smiles)
        acceptor_cores[index] = record
    summary = atlas(donors, acceptors, donor_cores, acceptor_cores)
    WS.mkdir(parents=True, exist_ok=True)
    database = WS / "chemical_genome_v1.sqlite"
    if database.exists():
        database.unlink()
    connection = sqlite3.connect(database)
    connection.execute("create table genes (gene_id integer primary key, kind text, canonical_key text)")
    connection.execute(
        "create table occurrences (gene_id integer, parent_kind text, parent_index integer, atoms_json text, detail_json text)"
    )
    connection.executemany("insert into genes values (?,?,?)", store["genes"])
    connection.executemany("insert into occurrences values (?,?,?,?,?)", store["occurrences"])
    connection.execute("create index occurrences_gene on occurrences(gene_id)")
    connection.commit()
    connection.close()
    HOME_REPORT.mkdir(parents=True, exist_ok=True)
    payload = {
        "n_donors": len(donors),
        "n_acceptors": len(acceptors),
        "n_genes": len(store["genes"]),
        "n_occurrences": len(store["occurrences"]),
        "n_errors": len(store["errors"]),
        "errors_head": store["errors"][:20],
        "regression": checks,
        "atlas": summary,
        "database": str(database),
        "physical_scope": "Structural genes only. No excitation energy or orbital eigenvalue is assigned to a fragment.",
    }
    (HOME_REPORT / "chemical_genome_v1.json").write_text(json.dumps(payload, indent=2))
    print(json.dumps({key: payload[key] for key in ("n_donors", "n_acceptors", "n_genes", "n_occurrences", "n_errors")}, indent=2))


if __name__ == "__main__":
    main()
