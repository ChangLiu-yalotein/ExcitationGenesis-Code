#!/usr/bin/env python3
"""Recompute pilot responses and audit fragment provenance. No Gaussian jobs."""
from __future__ import annotations

import json
import re
import sys
import time
from collections import Counter
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import Draw

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))

from chemical_edit import compare_components
from provenance import classify_product, heavy_atom_mol, map_target

ROOT = Path("/home/h3/yali862c/ExcitationGenesis")
PATHS = json.loads((ROOT / "config/paths.json").read_text())
COMP = Path(PATHS["components"])
POINTERS = Path(PATHS["workspace_pointers"])
RECORDS = Path(PATHS["source_records"])
OUT = ROOT / "phase1_pilot/analysis"
FIGURES = ROOT / "figures"
EXCITED = re.compile(
    r"Excited State\s+(\d+):\s+\S+\s+([0-9.]+) eV\s+([0-9.]+) nm\s+f=([0-9.]+)"
)
PANELS = {
    "P2": ("D330", "D191", "A709", "A711"),
    "P3": ("D348", "D218", "A709", "A711"),
    "P1": ("D213", "D285", "A709", "A711"),
}


def library():
    donors = (COMP / "donor_60k_EXPANDED_V3.txt").read_text().splitlines()
    acceptors = (COMP / "acceptor_60k_EXPANDED_V3.txt").read_text().splitlines()
    return donors, acceptors


def parse_id(mol: str):
    donor, acceptor = mol.split("_")
    return int(donor[1:]), int(acceptor[1:])


def workspace(mol: str) -> Path | None:
    pointer = POINTERS / f"{mol}.txt"
    if not pointer.is_file():
        return None
    root = Path(pointer.read_text().strip())
    return root / mol if (root / mol).is_dir() else root


def excited_states(mol: str):
    base = workspace(mol)
    if base is None:
        return None
    log = base / "tddft" / f"{mol}_tddft.log"
    if not log.is_file():
        return None
    text = log.read_text(errors="replace")
    rows = []
    for state, energy, wavelength, strength in EXCITED.findall(text):
        rows.append({
            "state": int(state),
            "energy_ev": float(energy),
            "wavelength_nm": float(wavelength),
            "oscillator_strength": float(strength),
        })
    return {
        "log": str(log),
        "states": rows,
        "n_ci_arrows": text.count("->"),
        "dft_fchk": (base / "tddft" / f"{mol}_dft.fchk").is_file(),
        "tddft_chk": (base / "tddft" / f"{mol}_tddft.chk").is_file(),
        "excited_fchk": any(path.name.endswith("tddft.fchk") for path in (base / "tddft").glob("*.fchk")),
    }


def response_table(donors, acceptors):
    tables = []
    for panel, (d0, d1, a0, a1) in PANELS.items():
        ids = {
            "y00": f"{d0}_{a0}",
            "y10": f"{d1}_{a0}",
            "y01": f"{d0}_{a1}",
            "y11": f"{d1}_{a1}",
        }
        parsed = {label: excited_states(mol) for label, mol in ids.items()}
        available = [item["states"] for item in parsed.values() if item and item["states"]]
        n_states = min((len(item) for item in available), default=0)
        per_state = []
        for state in range(1, n_states + 1):
            energies = {}
            missing = []
            for label, item in parsed.items():
                if not item or len(item["states"]) < state:
                    missing.append(label)
                    energies[label] = None
                else:
                    energies[label] = item["states"][state - 1]["energy_ev"]
            record = {"state": state, "missing": missing, **energies}
            if not missing:
                y00, y10, y01, y11 = (energies[key] for key in ("y00", "y10", "y01", "y11"))
                record.update({
                    "donor_edit_on_reference_acceptor": y10 - y00,
                    "donor_edit_on_edited_acceptor": y11 - y01,
                    "acceptor_edit_on_reference_donor": y01 - y00,
                    "acceptor_edit_on_edited_donor": y11 - y10,
                    "interaction": y11 - y10 - y01 + y00,
                    "donor_responses_opposite_sign": (y10 - y00) * (y11 - y01) < 0,
                    "acceptor_responses_opposite_sign": (y01 - y00) * (y11 - y10) < 0,
                })
            per_state.append(record)
        tables.append({
            "panel": panel,
            "definition": {
                "reference_donor": d0,
                "edited_donor": d1,
                "reference_acceptor": a0,
                "edited_acceptor": a1,
                "source": "Gaussian TDDFT log Excited State lines",
                "identity": "lowest root and root index only; not a tracked electronic state",
            },
            "files": {label: None if item is None else {k: item[k] for k in item if k != "states"} for label, item in parsed.items()},
            "states": per_state,
        })
    return tables


def pair_report(donors, acceptors):
    named = {
        "D330_D191": (donors[329], donors[190]),
        "D348_D218": (donors[347], donors[217]),
        "D213_D285": (donors[212], donors[284]),
        "A709_A711": (acceptors[708], acceptors[710]),
        "D188_D262": (donors[187], donors[261]),
    }
    return {name: compare_components(left, right) for name, (left, right) in named.items()}


def target_audit(donors, acceptors):
    rows = []
    for mol in ("D213_A711", "D213_A709"):
        record_path = RECORDS / f"{mol}.json"
        if not record_path.is_file():
            base = workspace(mol)
            record_path = None if base is None else base / "pm6" / "source_record.json"
        if record_path is None or not Path(record_path).is_file():
            rows.append({"molecule": mol, "status": "UNRESOLVED", "reason": "source_record_missing"})
            continue
        record = json.loads(Path(record_path).read_text())
        heavy = heavy_atom_mol(record["mol_block"])
        donor_index, acceptor_index = parse_id(mol)
        mapped = map_target(donors[donor_index - 1], acceptors[acceptor_index - 1], heavy)
        mapped.pop("labels", None)
        rows.append({"molecule": mol, "source": str(record_path), **mapped})
    return rows


def screen(donors, acceptors, ids):
    graph_counts = Counter()
    legacy_counts = Counter()
    legacy_examples = []
    mismatch_by_donor = Counter()
    cross_fragment = []
    errors = []
    started = time.time()
    checkpoint = OUT / "screen_checkpoint.json"
    for number, mol in enumerate(ids, start=1):
        donor_index, acceptor_index = parse_id(mol)
        try:
            result = classify_product(donors[donor_index - 1], acceptors[acceptor_index - 1])
        except Exception as exc:
            result = {"status": "UNRESOLVED", "legacy_status": "UNRESOLVED"}
            if len(errors) < 20:
                errors.append({"molecule": mol, "error": str(exc)})
        graph_counts[result["status"]] += 1
        legacy_counts[result.get("legacy_status", "UNRESOLVED")] += 1
        if result.get("status") == "CROSS_FRAGMENT_AMBIGUITY":
            cross_fragment.append({
                "molecule": mol,
                "reason": result.get("reason"),
                "n_partitions": result.get("n_partitions"),
                "n_matches_observed": result.get("n_matches_observed"),
            })
        if result.get("legacy_status") == "LEGACY_MAPPING_MISMATCH":
            donor_name = mol.split("_", 1)[0]
            mismatch_by_donor[donor_name] += 1
            if len(legacy_examples) < 30:
                legacy_examples.append(mol)
        if number % 5000 == 0:
            checkpoint.write_text(json.dumps({
                "n_done": number,
                "graph_status": dict(graph_counts),
                "legacy_labeler": dict(legacy_counts),
                "errors": errors,
            }, indent=2))
            print(f"screened {number}/{len(ids)} in {time.time() - started:.1f}s", flush=True)
    return {
        "n_ids": len(ids),
        "seconds": round(time.time() - started, 3),
        "graph_status": dict(graph_counts),
        "legacy_labeler": dict(legacy_counts),
        "legacy_mismatch_examples": legacy_examples,
        "legacy_mismatch_by_donor": dict(sorted(mismatch_by_donor.items(), key=lambda item: (-item[1], item[0]))),
        "cross_fragment_ambiguity": cross_fragment,
        "errors": errors,
        "definition": {
            "graph_status": "Automorphisms of the assembled heavy-atom graph, capped at 8 matches.",
            "legacy_labeler": "First GetSubstructMatch after deleting [A], compared with the port partition on the assembled atom order.",
        },
    }


def draw_pair(path: Path, left_smiles: str, right_smiles: str, legends):
    mols = []
    for smiles in (left_smiles, right_smiles):
        parent = smiles.replace("([A])", "").replace("[A]", "")
        mols.append(Chem.MolFromSmiles(parent))
    image = Draw.MolsToGridImage(mols, molsPerRow=2, subImgSize=(420, 280), legends=legends)
    path.parent.mkdir(parents=True, exist_ok=True)
    image.save(path)


def main():
    donors, acceptors = library()
    ids = [line.strip() for line in Path(PATHS["full_xy_ids"]).read_text().splitlines() if line.strip()]
    responses = response_table(donors, acceptors)
    edits = pair_report(donors, acceptors)
    targets = target_audit(donors, acceptors)
    print("starting full-id provenance screen", flush=True)
    screened = screen(donors, acceptors, ids)
    d188 = {
        "edit": edits["D188_D262"],
        "quartet_logs": {
            mol: excited_states(mol) is not None
            for mol in ("D188_A709", "D262_A709", "D188_A711", "D262_A711")
        },
    }
    payload = {
        "responses": responses,
        "chemical_edits": edits,
        "target_mapping": targets,
        "screen": screened,
        "d188_d262": d188,
        "nto_recovery": {
            "tested_molecule": "D330_A709",
            "log_contains_five_excited_states_and_ci_coefficients": True,
            "dft_fchk_contains_ground_state_orbitals": True,
            "excited_state_fchk_present": False,
            "s2_to_s5_nto_files_present": False,
            "conclusion": "S2-S5 NTO, transition-density, and fragment-CT labels were not recovered. The TDDFT log has CI coefficients and the DFT fchk has orbitals, but the excited-state fchk required by the existing Multiwfn extractor is absent. No formchk or Gaussian job was run.",
        },
    }
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "phase11_audit.json").write_text(json.dumps(payload, indent=2))
    FIGURES.mkdir(parents=True, exist_ok=True)
    draw_pair(
        FIGURES / "figure4_A709_A711.png",
        acceptors[708], acceptors[710],
        ["A709 F", "A711 OMe"],
    )
    draw_pair(
        FIGURES / "figure4_D330_D191.png",
        donors[329], donors[190],
        ["D330 F", "D191 OMe"],
    )
    print(json.dumps({
        "p2_s1": responses[0]["states"][0],
        "p3_s1": responses[1]["states"][0],
        "screen": screened["graph_status"],
        "legacy": screened["legacy_labeler"],
        "seconds": screened["seconds"],
    }, indent=2))


if __name__ == "__main__":
    main()
