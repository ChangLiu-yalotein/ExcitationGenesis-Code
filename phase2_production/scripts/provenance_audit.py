#!/usr/bin/env python3
"""Reclassify assemblies that hit the 8-match cap, without editing historical files."""
from __future__ import annotations

import json
import sys
from collections import Counter
from pathlib import Path

ROOT = Path("/home/h3/yali862c/ExcitationGenesis")
sys.path.insert(0, str(ROOT / "phase1_pilot/scripts"))
from provenance import classify_product  # noqa: E402

PATHS = json.loads((ROOT / "config/paths.json").read_text())
COMP = Path(PATHS["components"])
IDS = Path(PATHS["full_xy_ids"])
REPORTS = ROOT / "phase2_production/reports"
GATES = ROOT / "phase2_production/gates"


def library():
    donors = (COMP / "donor_60k_EXPANDED_V3.txt").read_text().splitlines()
    acceptors = (COMP / "acceptor_60k_EXPANDED_V3.txt").read_text().splitlines()
    return donors, acceptors


def parse_id(mol: str):
    donor, acceptor = mol.split("_")
    return int(donor[1:]), int(acceptor[1:])


def main():
    donors, acceptors = library()
    ids = [line.strip() for line in IDS.read_text().splitlines() if line.strip()]
    status_counts = Counter()
    legacy_counts = Counter()
    capped = []
    cross = []
    legacy_by_donor = Counter()
    for number, mol in enumerate(ids, start=1):
        donor_index, acceptor_index = parse_id(mol)
        try:
            result = classify_product(donors[donor_index - 1], acceptors[acceptor_index - 1], max_matches=8)
        except Exception as exc:
            result = {"status": "UNRESOLVED", "legacy_status": "UNRESOLVED", "reason": str(exc), "capped": False}
        status = "SEARCH_TRUNCATED" if result.get("capped") else result["status"]
        status_counts[status] += 1
        legacy_counts[result.get("legacy_status", "UNRESOLVED")] += 1
        if result.get("capped"):
            capped.append(mol)
        if result.get("status") == "CROSS_FRAGMENT_AMBIGUITY":
            cross.append(mol)
        if result.get("legacy_status") == "LEGACY_MAPPING_MISMATCH":
            legacy_by_donor[mol.split("_", 1)[0]] += 1
        if number % 10000 == 0:
            print(f"screened {number}", flush=True)
    promoted = Counter()
    still_capped = []
    for mol in capped:
        donor_index, acceptor_index = parse_id(mol)
        result = classify_product(donors[donor_index - 1], acceptors[acceptor_index - 1], max_matches=64)
        label = "SEARCH_TRUNCATED" if result.get("capped") else result["status"]
        promoted[label] += 1
        if result.get("capped") or result["status"] == "CROSS_FRAGMENT_AMBIGUITY":
            still_capped.append({"molecule": mol, "status": label, "reason": result.get("reason"), "n_partitions": result.get("n_partitions")})
    d213_pointer = Path(PATHS["workspace_pointers"]) / "D213_A711.txt"
    d213_files = []
    if d213_pointer.is_file():
        root = Path(d213_pointer.read_text().strip()) / "D213_A711"
        if root.is_dir():
            d213_files = [str(path.relative_to(root)) for path in root.rglob("*") if path.is_file()]
    gate = {
        "D213_A711_gaussian": "BLOCKED",
        "reason": (
            "The directory contains no finished PM6/DFT/TDDFT output. "
            "A new conformer would not be guaranteed to match the historical RDKit seed, "
            "so the one allowed Gaussian completion is not submitted in this unattended run."
        ),
        "files_present": d213_files[:30],
        "P2_torsion_gaussian": "BLOCKED",
        "torsion_reason": (
            "The D-A linkage can be identified from the assembly port, but a relaxed "
            "CAM-B3LYP scan is not submitted until the TDDFT formchk pilot confirms "
            "that the checkpoint carries the CAM-B3LYP reference orbitals."
        ),
    }
    REPORTS.mkdir(parents=True, exist_ok=True)
    GATES.mkdir(parents=True, exist_ok=True)
    payload = {
        "n_ids": len(ids),
        "first_pass_max_matches": 8,
        "status_counts": dict(status_counts),
        "legacy_counts": dict(legacy_counts),
        "n_capped_at_8": len(capped),
        "promoted_at_64": dict(promoted),
        "still_truncated_or_cross": still_capped[:100],
        "n_still_flagged": len(still_capped),
        "cross_fragment_at_8": cross,
        "legacy_mismatch_donors": len(legacy_by_donor),
        "legacy_mismatch_total": sum(legacy_by_donor.values()),
    }
    (REPORTS / "provenance_phase2.json").write_text(json.dumps(payload, indent=2))
    (GATES / "gaussian_gate.json").write_text(json.dumps(gate, indent=2))
    print(json.dumps({"capped": len(capped), "cross": cross, "promoted": dict(promoted)}, indent=2))


if __name__ == "__main__":
    main()
