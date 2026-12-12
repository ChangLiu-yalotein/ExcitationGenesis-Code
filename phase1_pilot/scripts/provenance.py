"""Assembly-port atom provenance.

The historical labeler called GetSubstructMatch once after deleting the [A]
token. [A] is not an atom. In the V3.1 assembler it marks the preceding atom,
and the product is the single bond between the two marked atoms.
"""
from __future__ import annotations

import sys
from pathlib import Path

from rdkit import Chem

ADAPTER = Path(
    "/home/h3/yali862c/ExcitationNexus_Jobs/molecules/3d_gen_results/"
    "all_molecules_calculation/v31_assembly"
)
if str(ADAPTER) not in sys.path:
    sys.path.insert(0, str(ADAPTER))

from official_adapter import parent_mol


def assembled_reference(donor_smiles: str, acceptor_smiles: str):
    """Return the heavy-atom product and a donor/acceptor label per atom."""
    donor, donor_anchor = parent_mol(donor_smiles)
    acceptor, acceptor_anchor = parent_mol(acceptor_smiles)
    donor_count = donor.GetNumAtoms()
    combined = Chem.RWMol(Chem.CombineMols(donor, acceptor))
    acceptor_anchor += donor_count
    for anchor in (donor_anchor, acceptor_anchor):
        atom = combined.GetAtomWithIdx(anchor)
        if atom.GetNumExplicitHs():
            atom.SetNumExplicitHs(atom.GetNumExplicitHs() - 1)
    combined.AddBond(donor_anchor, acceptor_anchor, Chem.BondType.SINGLE)
    product = combined.GetMol()
    Chem.SanitizeMol(product)
    origins = ["donor"] * donor_count + ["acceptor"] * acceptor.GetNumAtoms()
    if product.GetNumAtoms() != len(origins):
        raise ValueError("sanitization changed the atom count")
    return product, origins, donor_anchor, acceptor_anchor


def _match_parameters(max_matches: int):
    params = Chem.SubstructMatchParameters()
    params.maxMatches = max_matches
    params.uniquify = False
    return params


def _donor_sets(reference, origins, max_matches: int):
    matches = reference.GetSubstructMatches(reference, _match_parameters(max_matches))
    donor_index = [i for i, origin in enumerate(origins) if origin == "donor"]
    sets = []
    for match in matches:
        if len(match) != reference.GetNumAtoms():
            continue
        sets.append(frozenset(match[i] for i in donor_index))
    return sets, len(matches) >= max_matches and len(matches) > 0


def classify_product(donor_smiles: str, acceptor_smiles: str, max_matches: int = 8) -> dict:
    """Classify whether fragment labels are unique up to symmetry."""
    try:
        reference, origins, donor_anchor, acceptor_anchor = assembled_reference(
            donor_smiles, acceptor_smiles
        )
    except Exception as exc:
        return {"status": "UNRESOLVED", "reason": f"assembly_failed: {exc}"}
    legacy = legacy_first_match_labels(reference, donor_smiles, acceptor_smiles)
    true_donor = {index for index, label in enumerate(origins) if label == "donor"}
    legacy_donor = {index for index, label in enumerate(legacy) if label == "donor"}
    if "unknown" in legacy or legacy_donor != true_donor:
        legacy_status = "LEGACY_MAPPING_MISMATCH"
    else:
        legacy_status = "LEGACY_AGREES"
    sets, capped = _donor_sets(reference, origins, max_matches)
    if not sets:
        return {"status": "UNRESOLVED", "reason": "no_self_match", "legacy_status": legacy_status}
    unique_sets = set(sets)
    if capped and len(unique_sets) == 1:
        status = "SYMMETRY_EQUIVALENT"
        reason = "match_cap_with_one_observed_partition"
    elif capped:
        status = "UNRESOLVED"
        reason = "match_cap_with_multiple_partitions"
    elif len(unique_sets) == 1 and len(sets) == 1:
        status = "UNIQUE_MAPPING"
        reason = "single_automorphism"
    elif len(unique_sets) == 1:
        status = "SYMMETRY_EQUIVALENT"
        reason = "automorphisms_preserve_fragment_partition"
    else:
        status = "CROSS_FRAGMENT_AMBIGUITY"
        reason = "automorphism_changes_donor_acceptor_partition"
    return {
        "status": status,
        "reason": reason,
        "legacy_status": legacy_status,
        "n_matches_observed": len(sets),
        "n_partitions": len(unique_sets),
        "capped": capped,
        "n_atoms": reference.GetNumAtoms(),
        "donor_anchor": donor_anchor,
        "acceptor_anchor": acceptor_anchor,
        "reference": reference,
        "origins": origins,
    }


def map_target(donor_smiles: str, acceptor_smiles: str, target, max_matches: int = 16) -> dict:
    """Map a heavy-atom target molecule onto the assembled reference."""
    built = classify_product(donor_smiles, acceptor_smiles, max_matches=max_matches)
    if "reference" not in built:
        return built
    reference = built["reference"]
    origins = built["origins"]
    if target.GetNumAtoms() != reference.GetNumAtoms():
        return {
            "status": "UNRESOLVED",
            "reason": "heavy_atom_count_mismatch",
            "target_atoms": target.GetNumAtoms(),
            "reference_atoms": reference.GetNumAtoms(),
        }
    matches = target.GetSubstructMatches(reference, _match_parameters(max_matches))
    partitions = []
    for match in matches:
        if len(match) != reference.GetNumAtoms():
            continue
        labels = ["unknown"] * target.GetNumAtoms()
        for ref_index, target_index in enumerate(match):
            labels[target_index] = origins[ref_index]
        if "unknown" in labels:
            continue
        donor_atoms = frozenset(i for i, label in enumerate(labels) if label == "donor")
        anchor_bond = target.GetBondBetweenAtoms(match[built["donor_anchor"]], match[built["acceptor_anchor"]])
        partitions.append({
            "donor_atoms": donor_atoms,
            "labels": labels,
            "assembly_bond_present": anchor_bond is not None,
        })
    if not partitions:
        return {"status": "UNRESOLVED", "reason": "reference_not_isomorphic_to_target"}
    valid = [item for item in partitions if item["assembly_bond_present"]]
    chosen = valid or partitions
    unique = {item["donor_atoms"] for item in chosen}
    capped = len(matches) >= max_matches
    if not valid:
        status = "UNRESOLVED"
        reason = "no_match_preserves_assembly_bond"
    elif capped and len(unique) > 1:
        status = "UNRESOLVED"
        reason = "match_cap_with_multiple_partitions"
    elif len(unique) > 1:
        status = "CROSS_FRAGMENT_AMBIGUITY"
        reason = "multiple_fragment_partitions"
    elif len(chosen) == 1 and not capped:
        status = "UNIQUE_MAPPING"
        reason = "single_complete_partition"
    else:
        status = "SYMMETRY_EQUIVALENT"
        reason = "one_fragment_partition"
    return {
        "status": status,
        "reason": reason,
        "n_matches_observed": len(chosen),
        "n_partitions": len(unique),
        "capped": capped,
        "labels": chosen[0]["labels"],
        "assembly_bond_present": chosen[0]["assembly_bond_present"],
    }


def heavy_atom_mol(mol_block: str):
    mol = Chem.MolFromMolBlock(mol_block, removeHs=False)
    if mol is None:
        raise ValueError("unreadable mol block")
    return Chem.RemoveHs(mol)


def legacy_first_match_labels(combined, donor_smiles: str, acceptor_smiles: str) -> list[str]:
    """Reproduce the historical one-match labeler. This is a regression oracle."""
    labels = ["unknown"] * combined.GetNumAtoms()
    donor = Chem.MolFromSmiles(donor_smiles.replace("([A])", "").replace("[A]", ""))
    acceptor = Chem.MolFromSmiles(acceptor_smiles.replace("([A])", "").replace("[A]", ""))
    if donor is not None:
        match = combined.GetSubstructMatch(donor)
        for index in match:
            labels[index] = "donor"
    if acceptor is not None:
        match = combined.GetSubstructMatch(acceptor)
        for index in match:
            labels[index] = "acceptor"
    return labels
