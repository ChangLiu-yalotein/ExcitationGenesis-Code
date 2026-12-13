#!/usr/bin/env python3
"""Scalar extraction with per-channel QA. This does not replace raw WS files.

Schema excitationgenesis-scalars-v1 stays untouched. A row is training_eligible
only when the assembled pair is certified D-A or A-D and every used channel
comes from one quantum tree and passes its own checks.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

EXCITED = re.compile(r"Excited State\s+(\d+):\s+\S+\s+([0-9.]+) eV\s+([0-9.]+) nm\s+f=([0-9.]+)")
SCF = re.compile(r"SCF Done:\s+E\((\w+)\)\s+=\s+([+-]?\d+\.\d+(?:[EeDd][+-]?\d+)?)\s+A\.U\.")
EIG = re.compile(r"Alpha\s+(occ|virt)\. eigenvalues --\s+(.+)")
FLOAT_TOKEN = re.compile(r"[+-]?(?:\d+\.\d+(?:[EeDd][+-]?\d+)?|\d+[EeDd][+-]?\d+)")
EV_NM = 1239.84193

WS = Path("/data/horse/ws/yali862c-eg_phase2_20261212")
TREES = ("quantum_v02", "quantum_v03", "quantum_v04", "quantum_v05", "quantum_v06")
SCHEMA = "excitationgenesis-scalars-v2"


def split_floats(text: str) -> list[float]:
    """Split Gaussian numeric fields, including values printed without spaces."""
    return [float(token.replace("D", "E").replace("d", "e")) for token in FLOAT_TOKEN.findall(text)]


def hartree(token: str) -> float:
    return float(token.replace("D", "E").replace("d", "e"))


def read(path: Path | None) -> str:
    if path is None or not path.is_file():
        return ""
    return path.read_text(errors="replace")


def last_orbitals(text: str) -> dict:
    marker = text.rfind("SCF Done:")
    block = text[marker:] if marker >= 0 else text
    occupied, virtual = [], []
    seen_virtual = False
    parsed = False
    for kind, values in EIG.findall(block):
        nums = split_floats(values)
        if nums:
            parsed = True
        if kind == "occ" and not seen_virtual:
            occupied.extend(nums)
        elif kind == "virt":
            seen_virtual = True
            virtual.extend(nums)
        else:
            break
    homo = occupied[-1] if occupied else None
    lumo = virtual[0] if virtual else None
    if homo is None or lumo is None:
        status = "failed" if parsed else "absent"
    else:
        status = "passed"
    return {
        "homo_hartree": homo,
        "lumo_hartree": lumo,
        "homo_lumo_gap_hartree": None if homo is None or lumo is None else lumo - homo,
        "orbital_status": status,
    }


def excited_blocks(text: str) -> list[list[re.Match[str]]]:
    groups: list[list[re.Match[str]]] = []
    current: list[re.Match[str]] = []
    expect = 1
    for match in EXCITED.finditer(text):
        number = int(match.group(1))
        if number == 1:
            if current:
                groups.append(current)
            current = [match]
            expect = 2
            continue
        if current and number == expect:
            current.append(match)
            expect += 1
            continue
        if current:
            groups.append(current)
        current = []
        expect = 1
    if current:
        groups.append(current)
    return groups


def excited_states(text: str) -> tuple[dict, str]:
    """Use the last complete S1-S5 block. Do not mix roots from different TD outputs."""
    complete = []
    for group in excited_blocks(text):
        numbers = [int(match.group(1)) for match in group]
        if numbers[:5] == [1, 2, 3, 4, 5] and len(set(numbers[:5])) == 5:
            complete.append(group)
    if not complete:
        return {}, "incomplete"
    chosen = complete[-1]
    states = {}
    wavelength_ok = True
    for match in chosen[:5]:
        number = int(match.group(1))
        ev = float(match.group(2))
        nm = float(match.group(3))
        consistent = abs(ev * nm - EV_NM) <= 1.5
        wavelength_ok = wavelength_ok and consistent
        states[number] = {
            "eV": ev,
            "nm": nm,
            "oscillator_strength": float(match.group(4)),
            "wavelength_consistent": consistent,
        }
    return states, "last_complete_block" if wavelength_ok else "wavelength_inconsistent"


def channel_from_log(kind: str, path: Path | None) -> dict:
    text = read(path)
    present = bool(text)
    scf = SCF.findall(text) if present else []
    orbitals = last_orbitals(text) if present else {
        "homo_hartree": None,
        "lumo_hartree": None,
        "homo_lumo_gap_hartree": None,
        "orbital_status": "absent",
    }
    states, state_block = excited_states(text) if kind == "tddft" and present else ({}, "absent")
    info = {
        "present": present,
        "path": str(path) if path else None,
        "tree": path.relative_to(WS).parts[0] if path and path.is_relative_to(WS) else None,
        "normal_termination": "Normal termination" in text,
        "stationary_point": "Stationary point found" in text,
        "energy_hartree": hartree(scf[-1][1]) if scf else None,
        "method": scf[-1][0] if scf else None,
        "energy_definition": "Gaussian SCF Done total energy, hartree. Not comparable across methods.",
        **orbitals,
    }
    if kind == "tddft":
        info["states_1_to_5_complete"] = all(i in states for i in range(1, 6))
        info["state_block"] = state_block
        info["states"] = {str(i): states.get(i) for i in range(1, 6)}
        info["same_state_assignment"] = False
    if not present:
        info["status"] = "absent"
    elif kind == "tddft":
        ok = info["normal_termination"] and info["states_1_to_5_complete"] and state_block == "last_complete_block"
        info["status"] = "passed" if ok else "failed"
    else:
        ok = info["normal_termination"] and info["stationary_point"] and info["energy_hartree"] is not None
        info["status"] = "passed" if ok else "failed"
    return info


def pair_class(parent: str | None, fixed: str | None) -> str:
    if not parent or not fixed or parent[0] not in "DA" or fixed[0] not in "DA":
        return "UNKNOWN"
    return parent[0] + "_" + fixed[0]


def identity_from(path: Path) -> dict:
    row = json.loads(path.read_text(encoding="utf8"))
    parent = row.get("parent")
    fixed = row.get("fixed")
    role = pair_class(parent, fixed)
    return {
        "source": str(path),
        "enumeration_id": row.get("enumeration_id") or row.get("id"),
        "molecule_id": row.get("id") or path.parent.name,
        "op": row.get("op"),
        "parent": parent,
        "fixed": fixed,
        "before": row.get("before"),
        "after": row.get("after"),
        "archive_overlap": row.get("archive_overlap", "UNKNOWN"),
        "pair_class": role,
    }


def index_files() -> tuple[dict, dict]:
    logs: dict[str, dict[str, list[Path]]] = {}
    identities: dict[str, list[Path]] = {}
    for tree in TREES:
        root = WS / tree
        if not root.is_dir():
            continue
        for path in root.rglob("*"):
            if not path.is_file() or "backup" in path.parts:
                continue
            if path.name == "atom_identity.json":
                identities.setdefault(path.parent.name, []).append(path)
                continue
            kind = None
            if path.name.endswith("_pm6.log"):
                kind = "pm6"
            elif path.name.endswith("_dft.log"):
                kind = "dft"
            elif path.name.endswith("_tddft.log"):
                kind = "tddft"
            if kind is None:
                continue
            molecule = path.parent.name
            logs.setdefault(molecule, {}).setdefault(kind, []).append(path)
    return logs, identities


def choose_identity(paths: list[Path]) -> tuple[dict, str]:
    if not paths:
        return {}, "missing"
    rows = [identity_from(path) for path in paths]
    roles = {row["pair_class"] for row in rows}
    if len(roles) > 1:
        return {"candidates": rows}, "conflict"
    row = rows[-1]
    if row["pair_class"] in {"D_A", "A_D"}:
        return row, "certified_hetero"
    if row["pair_class"] in {"D_D", "A_A"}:
        return row, "same_side"
    return row, "unknown"


def choose_channel(paths: list[Path], kind: str) -> dict:
    if not paths:
        return channel_from_log(kind, None)
    parsed = [channel_from_log(kind, path) for path in paths]
    parsed.sort(key=lambda row: (row["status"] == "passed", row["path"] or ""))
    return parsed[-1]


def build_record(molecule_id: str, by_kind: dict[str, list[Path]], identity_paths: list[Path]) -> dict:
    identity, identity_status = choose_identity(identity_paths)
    selected = {
        "pm6": choose_channel(by_kind.get("pm6", []), "pm6"),
        "dft": choose_channel(by_kind.get("dft", []), "dft"),
        "tddft": choose_channel(by_kind.get("tddft", []), "tddft"),
    }
    trees = {row["tree"] for row in selected.values() if row["present"] and row["tree"]}
    orbital_rows = [selected[name] for name in ("dft", "pm6") if selected[name]["present"]]
    if not orbital_rows:
        orbital_status = "absent"
    elif any(row["orbital_status"] == "passed" for row in orbital_rows):
        orbital_status = "passed"
    elif any(row["orbital_status"] == "failed" for row in orbital_rows):
        orbital_status = "failed"
    else:
        orbital_status = "absent"
    statuses = {name: selected[name]["status"] for name in selected}
    role = identity.get("pair_class", "UNKNOWN")
    has_payload = statuses["pm6"] == "passed" or (statuses["dft"] == "passed" and statuses["tddft"] == "passed")
    channels_ok = all(status in {"passed", "absent"} for status in statuses.values())
    training = (
        identity_status == "certified_hetero"
        and role in {"D_A", "A_D"}
        and len(trees) <= 1
        and has_payload
        and channels_ok
        and orbital_status in {"passed", "absent"}
    )
    geometry = "stationary_reported" if any(selected[name]["stationary_point"] for name in ("pm6", "dft")) else "not_certified"
    return {
        "schema": SCHEMA,
        "molecule_id": molecule_id,
        "chemical_identity": identity,
        "pair_class": role,
        "identity_status": identity_status,
        "geometry_status": geometry,
        "pm6_status": statuses["pm6"],
        "dft_status": statuses["dft"],
        "tddft_status": statuses["tddft"],
        "orbital_status": orbital_status,
        "response_status": "not_extracted",
        "pair_ready": identity_status == "certified_hetero",
        "training_eligible": training,
        "archive_role": "formal_da" if training else "exploratory",
        "channel_binding": "same_tree" if len(trees) <= 1 else "mixed_trees_not_for_training",
        "conformer_binding": "UNVERIFIED",
        "pm6": selected["pm6"],
        "dft": selected["dft"],
        "tddft": selected["tddft"],
        "attempt_counts": {name: len(by_kind.get(name, [])) for name in ("pm6", "dft", "tddft")},
        "not_extracted": [
            "NTO", "hole_electron_density", "cubes", "transition_density",
            "full_xy", "atomic_populations", "MO_coefficients",
        ],
        "raw_files_archived_to_baidu": False,
    }


def main():
    import sys
    out = Path(sys.argv[1])
    only = set(sys.argv[2:])
    out.mkdir(parents=True, exist_ok=True)
    logs, identities = index_files()
    molecules = sorted(set(logs) | set(identities))
    if only:
        molecules = [molecule for molecule in molecules if molecule in only]
    written = 0
    counts = {"seen": 0, "training_eligible": 0, "exploratory": 0}
    for molecule_id in molecules:
        record = build_record(molecule_id, logs.get(molecule_id, {}), identities.get(molecule_id, []))
        if not any(record[name + "_status"] == "passed" for name in ("pm6", "dft", "tddft")):
            continue
        counts["seen"] += 1
        counts["training_eligible" if record["training_eligible"] else "exploratory"] += 1
        (out / f"{molecule_id}.json").write_text(json.dumps(record, indent=2) + "\n", encoding="utf8")
        written += 1
    counts["written"] = written
    print(json.dumps(counts))


if __name__ == "__main__":
    main()
