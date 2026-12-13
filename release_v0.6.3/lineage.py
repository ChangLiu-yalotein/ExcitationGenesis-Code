#!/usr/bin/env python3
"""Build a calculation lineage registry from coordinates and routes.

same_tree is not evidence. A hetero letter pair is ROLE_LETTER_ONLY.
training_eligible stays false until the graph and atom map are checked.
"""
from __future__ import annotations

import json
from collections import Counter
from pathlib import Path

from geometry_tables import gjf_coordinates, max_coordinate_delta, orientation_tables, route_card

WS = Path("/data/horse/ws/yali862c-eg_phase2_20261212")
TREES = ("quantum_v02", "quantum_v03", "quantum_v04", "quantum_v05", "quantum_v06")
TOLERANCE_ANGSTROM = 1.0e-4


def tail_text(path: Path, size: int = 900_000) -> str:
    with path.open("rb") as handle:
        handle.seek(0, 2)
        length = handle.tell()
        handle.seek(max(0, length - size))
        return handle.read().decode("utf-8", "replace")


def head_text(path: Path, size: int = 500_000) -> str:
    with path.open("rb") as handle:
        return handle.read(size).decode("utf-8", "replace")


def role_letter(parent: str | None, fixed: str | None) -> str:
    if not parent or not fixed or parent[:1] not in "DA" or fixed[:1] not in "DA":
        return "UNKNOWN"
    return parent[0] + "_" + fixed[0]


def load_identity(folder: Path) -> dict:
    for name in ("atom_identity.json", "provenance.json"):
        path = folder / name
        if path.is_file():
            row = json.loads(path.read_text(encoding="utf8"))
            parent = row.get("parent")
            fixed = row.get("fixed")
            pair = role_letter(parent, fixed)
            return {
                "source": str(path),
                "source_kind": name,
                "parent": parent,
                "fixed": fixed,
                "op": row.get("op"),
                "pair_class": pair,
                "evidence": row.get("evidence", "UNKNOWN"),
                "archive_overlap": row.get("archive_overlap", "UNKNOWN"),
            }
    return {}


def find_logs() -> dict[str, dict[str, Path]]:
    found: dict[str, dict[str, Path]] = {}
    for tree in TREES:
        root = WS / tree
        if not root.is_dir():
            continue
        for path in root.rglob("*.log"):
            if "scratch" in path.parts or "backup" in path.parts:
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
            found.setdefault(path.parent.name, {})[kind] = path
    return found


def xyz_from_table(table) -> list[tuple[float, float, float]]:
    return [(x, y, z) for _center, _atomic_number, x, y, z in table]


def elements_from_table(table) -> list[str]:
    from geometry_tables import SYMBOLS
    return [SYMBOLS[atomic_number] for _center, atomic_number, _x, _y, _z in table]


def compare_tables(log_text: str, gjf_text: str) -> dict:
    tables = orientation_tables(log_text)
    if not tables:
        return {"status": "NO_ORIENTATION_TABLE"}
    gjf = gjf_coordinates(gjf_text)
    gjf_symbols = [symbol for symbol, _x, _y, _z in gjf]
    gjf_xyz = [(x, y, z) for _symbol, x, y, z in gjf]
    best = None
    for index, table in enumerate(tables):
        symbols = elements_from_table(table)
        delta = max_coordinate_delta(xyz_from_table(table), gjf_xyz)
        if delta is None:
            continue
        if best is None or delta < best["max_abs_delta_angstrom"]:
            best = {
                "same_elements": symbols == gjf_symbols,
                "max_abs_delta_angstrom": delta,
                "n_atoms": len(table),
                "table_index_from_end": index - len(tables),
                "sequential_centers": [row[0] for row in table] == list(range(1, len(table) + 1)),
            }
    if best is None:
        return {"status": "NOT_VERIFIED", "reason": "no_comparable_table"}
    status = "VERIFIED" if best["same_elements"] and best["max_abs_delta_angstrom"] <= TOLERANCE_ANGSTROM else "NOT_VERIFIED"
    return {
        "status": status,
        **best,
        "tolerance_angstrom": TOLERANCE_ANGSTROM,
        "n_tables_checked": len(tables),
    }


def compare_by_center(left_text: str, right_text: str) -> dict:
    left_tables = orientation_tables(left_text)
    right_tables = orientation_tables(right_text)
    if not left_tables or not right_tables:
        return {"status": "NO_ORIENTATION_TABLE"}
    left = {center: (x, y, z) for center, _atomic_number, x, y, z in left_tables[-1]}
    right = {center: (x, y, z) for center, _atomic_number, x, y, z in right_tables[0]}
    if set(left) != set(right):
        return {"status": "NOT_VERIFIED", "reason": "center_numbers_differ", "n_left": len(left), "n_right": len(right)}
    ordered = sorted(left)
    delta = max_coordinate_delta([left[key] for key in ordered], [right[key] for key in ordered])
    status = "VERIFIED" if delta is not None and delta <= TOLERANCE_ANGSTROM else "NOT_VERIFIED"
    return {"status": status, "n_atoms": len(ordered), "max_abs_delta_angstrom": delta, "tolerance_angstrom": TOLERANCE_ANGSTROM}


def protocol_status(pm6: str | None, dft: str | None, td: str | None) -> str:
    checks = []
    if pm6:
        checks.append("PM6" in pm6 and "Opt" in pm6)
    if dft:
        checks.append("B3LYP/6-31G(d)" in dft and "Opt" in dft)
    if td:
        checks.append("CAM-B3LYP" in td and "TD" in td and "Geom=AllCheck" in td)
    if not checks:
        return "ABSENT"
    return "ROUTE_MATCHES_STATED_PROTOCOL" if all(checks) else "ROUTE_DIFFERS"


def cohort(molecule: str, pair: str) -> str:
    if molecule.startswith("EGV02_"):
        return "V02_MAINLINE"
    if molecule.startswith("EGV04B_"):
        return "BEFORE_ENDPOINT"
    if pair in {"D_A", "A_D"}:
        return "HETERO_MAINLINE"
    if pair in {"D_D", "A_A"}:
        return "SAME_SIDE_CONTROL"
    return "UNCLASSIFIED"


def build() -> dict:
    rows = []
    counts = Counter()
    for molecule, logs in sorted(find_logs().items()):
        identity_folder = logs.get("pm6", logs.get("dft", logs.get("tddft"))).parent
        identity = load_identity(identity_folder)
        if not identity and logs.get("pm6"):
            identity = load_identity(logs["pm6"].parent)
        pair = identity.get("pair_class", "UNKNOWN")
        pm6_text = tail_text(logs["pm6"]) if "pm6" in logs else ""
        dft_gjf = logs["dft"].with_name(logs["dft"].name.replace(".log", ".gjf")) if "dft" in logs else None
        td_log = logs.get("tddft")
        dft_log = logs.get("dft")
        pm6_dft = {"status": "ABSENT"}
        if pm6_text and dft_gjf and dft_gjf.is_file():
            pm6_dft = compare_tables(pm6_text, dft_gjf.read_text(errors="replace"))
        dft_td = {"status": "ABSENT"}
        if dft_log and td_log:
            dft_td = compare_by_center(tail_text(dft_log), head_text(td_log))
        routes = {
            "pm6": route_card(pm6_text) if pm6_text else None,
            "dft": route_card(dft_gjf.read_text(errors="replace")) if dft_gjf and dft_gjf.is_file() else None,
            "tddft": route_card(td_log.read_text(errors="replace")) if td_log else None,
        }
        role_status = {
            "D_A": "ROLE_LETTER_HETERO",
            "A_D": "ROLE_LETTER_HETERO",
            "D_D": "ROLE_LETTER_SAME_SIDE",
            "A_A": "ROLE_LETTER_SAME_SIDE",
        }.get(pair, "ROLE_MISSING")
        lineage_ok = pm6_dft.get("status") == "VERIFIED" and dft_td.get("status") in {"VERIFIED", "ABSENT"}
        record = {
            "molecule_id": molecule,
            "cohort": cohort(molecule, pair),
            "identity": identity,
            "ROLE": role_status,
            "GRAPH": "NOT_CHECKED",
            "ATOM_MAP": "FILE_PRESENT" if identity.get("source_kind") == "atom_identity.json" else "NOT_CHECKED",
            "GEOMETRY_PM6_TO_DFT": pm6_dft.get("status"),
            "GEOMETRY_DFT_TO_TDDFT": dft_td.get("status"),
            "LINEAGE": "VERIFIED" if lineage_ok and pm6_dft.get("status") == "VERIFIED" else "NOT_VERIFIED",
            "PROTOCOL": protocol_status(routes["pm6"], routes["dft"], routes["tddft"]),
            "conformer_binding": "UNVERIFIED",
            "training_eligible": False,
            "training_blockers": ["GRAPH_NOT_CHECKED", "CONFORMER_UNVERIFIED"],
            "logs": {kind: str(path) for kind, path in logs.items()},
            "pm6_to_dft": pm6_dft,
            "dft_to_tddft": dft_td,
            "routes": routes,
        }
        if role_status != "ROLE_LETTER_HETERO":
            record["training_blockers"].append(role_status)
        if record["LINEAGE"] != "VERIFIED":
            record["training_blockers"].append("LINEAGE_" + record["LINEAGE"])
        rows.append(record)
        counts[record["cohort"]] += 1
        counts["lineage_" + record["LINEAGE"]] += 1
        counts["pm6_dft_" + record["GEOMETRY_PM6_TO_DFT"]] += 1
        counts["dft_td_" + record["GEOMETRY_DFT_TO_TDDFT"]] += 1
    return {
        "schema": "excitationgenesis-lineage-v063",
        "same_tree_is_not_evidence": True,
        "letter_pair_is_not_certified_hetero": True,
        "training_eligible_count": 0,
        "counts": dict(counts),
        "molecules": rows,
    }


def main():
    report = build()
    out = Path("/home/h3/yali862c/ExcitationGenesis/phase2_production/reports/lineage_v063.json")
    summary = {key: value for key, value in report.items() if key != "molecules"}
    summary["n_molecules"] = len(report["molecules"])
    summary["mainline_ids"] = [
        row["molecule_id"] for row in report["molecules"] if row["cohort"] in {"V02_MAINLINE", "HETERO_MAINLINE", "BEFORE_ENDPOINT"}
    ]
    out.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf8")
    detail = out.with_name("lineage_v063_molecules.jsonl")
    with detail.open("w", encoding="utf8") as handle:
        for row in report["molecules"]:
            handle.write(json.dumps(row) + "\n")
    print(json.dumps(summary["counts"]))


if __name__ == "__main__":
    main()
