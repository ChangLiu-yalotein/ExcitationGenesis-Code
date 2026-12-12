#!/usr/bin/env python3
"""Read-only ExcitationGenesis phase-0 historical asset audit.

Does not submit calculations and does not modify historical files.
"""
from __future__ import annotations

import json
import os
import re
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path("/data/horse/ws/yali862c-yali862c_density_phase1_20261108/ExcitationGenesis/phase0_audit")
REPORTS = ROOT / "reports"
HOME_CALC = Path("/home/h3/yali862c/ExcitationNexus_Jobs/molecules/3d_gen_results/all_molecules_calculation")
FE = Path("/home/h3/yali862c/ExcitationNexus_Jobs/molecules/FeatureEngineering")
K234 = Path("/data/horse/ws/yali862c-yali862c_density_phase1_20261108/FeatureEngineering/production_k234_v1")
WS_POINTERS = HOME_CALC / "dft/batch_v31_both_new/.workspaces"

PILOT = {
    "P2": ["D330_A709", "D191_A709", "D330_A711", "D191_A711"],
    "P3": ["D348_A709", "D218_A709", "D348_A711", "D218_A711"],
    "P1": ["D213_A709", "D285_A709", "D213_A711", "D285_A711"],
}
PILOT_IDS = [m for group in ("P2", "P3", "P1") for m in PILOT[group]]
ID_RE = re.compile(r"^(D\d+)_(A\d+)$")


def load_ids(path: Path) -> set[str]:
    ids = set()
    if not path.exists():
        return ids
    for line in path.read_text(errors="replace").splitlines():
        token = line.strip().split()[0] if line.strip() else ""
        if ID_RE.match(token):
            ids.add(token)
    return ids


def tail_text(path: Path, n: int = 4000) -> str:
    if not path.exists() or not path.is_file():
        return ""
    size = path.stat().st_size
    with path.open("rb") as handle:
        handle.seek(max(0, size - n))
        return handle.read().decode("utf-8", errors="replace")


def normal_termination(path: Path) -> str:
    if not path.exists():
        return "MISSING"
    text = tail_text(path)
    if "Normal termination of Gaussian" in text:
        return "NORMAL"
    if "Error termination" in text:
        return "ERROR"
    if path.stat().st_size == 0:
        return "EMPTY"
    return "UNVERIFIED"


def first_route(path: Path) -> str:
    if not path.exists():
        return ""
    for line in path.read_text(errors="replace").splitlines():
        if line.startswith("#"):
            return " ".join(line.strip().split())
    return ""


def file_status(path: Path, kind: str) -> str:
    if not path.exists():
        return "MISSING"
    if kind == "log":
        term = normal_termination(path)
        if term == "NORMAL":
            return "VERIFIED"
        if term == "ERROR":
            return "INCOMPATIBLE_PROTOCOL"
        return "PRESENT_UNVERIFIED"
    if path.stat().st_size <= 0:
        return "PRESENT_UNVERIFIED"
    return "PRESENT_UNVERIFIED"


def locate(mol: str) -> Path | None:
    pointer = WS_POINTERS / f"{mol}.txt"
    if not pointer.exists():
        return None
    root = Path(pointer.read_text().strip())
    candidate = root / mol
    return candidate if candidate.exists() else root


def find_named(base: Path | None, name: str) -> Path | None:
    if base is None or not base.exists():
        return None
    direct_hits = [
        base / "pm6" / name,
        base / "dft" / name,
        base / "tddft" / name,
        base / name,
    ]
    for hit in direct_hits:
        if hit.exists():
            return hit
    return None


def read_json(path: Path | None):
    if path is None or not path.exists():
        return None
    try:
        return json.loads(path.read_text())
    except Exception as exc:  # noqa: BLE001
        return {"_read_error": str(exc)}


def excitation_summary(data) -> dict:
    if not isinstance(data, dict):
        return {"n_states": 0}
    states = data.get("excited_states_summary") or []
    rows = []
    for state in states:
        if isinstance(state, dict):
            rows.append({
                "state": state.get("state"),
                "energy_ev": state.get("energy_ev"),
                "oscillator_strength": state.get("oscillator_strength"),
            })
    analyzed = data.get("analyzed_state") if isinstance(data.get("analyzed_state"), dict) else {}
    hole = data.get("hole_electron_analysis") if isinstance(data.get("hole_electron_analysis"), dict) else {}
    return {
        "method": data.get("method"),
        "nstates_requested": data.get("nstates"),
        "n_states": len(rows),
        "states": rows,
        "analyzed_state": analyzed.get("state"),
        "D_index_angstrom": hole.get("D_index_angstrom"),
        "normal_termination": (data.get("metadata") or {}).get("normal_termination") if isinstance(data.get("metadata"), dict) else None,
    }


def audit_molecule(mol: str, indexes: dict[str, set[str]]) -> dict:
    base = locate(mol)
    names = {
        "pm6_chk": f"{mol}_pm6.chk",
        "pm6_log": f"{mol}_pm6.log",
        "pm6_gjf": f"{mol}_pm6.gjf",
        "dft_chk": f"{mol}_dft.chk",
        "dft_log": f"{mol}_dft.log",
        "dft_gjf": f"{mol}_dft.gjf",
        "dft_fchk": f"{mol}_dft.fchk",
        "tddft_chk": f"{mol}_tddft.chk",
        "tddft_log": f"{mol}_tddft.log",
        "tddft_gjf": f"{mol}_tddft.gjf",
        "excitation_json": f"{mol}_excitation.json",
        "properties_json": f"{mol}_properties.json",
        "trans_dip": f"{mol}_trans_dip.out",
        "sidecar": f"{mol}_sidecar.json",
    }
    paths = {key: find_named(base, name) for key, name in names.items()}
    # fchk is often only beside the TD files
    if paths["dft_fchk"] is None and base is not None:
        alt = base / "tddft" / f"{mol}_dft.fchk"
        if alt.exists():
            paths["dft_fchk"] = alt
    assets = {}
    for key, path in paths.items():
        kind = "log" if key.endswith("log") else "file"
        status = file_status(path, kind) if path else "MISSING"
        if key == "dft_fchk" and status == "MISSING" and paths["dft_chk"]:
            status = "RECOVERABLE"
        if key == "tddft_chk" and status == "MISSING" and paths["dft_chk"] and not paths["tddft_log"]:
            status = "MISSING"
        assets[key] = {
            "status": status,
            "path": str(path) if path else "",
            "bytes": path.stat().st_size if path and path.exists() else 0,
        }
    dft_route = first_route(paths["dft_gjf"]) if paths["dft_gjf"] else ""
    td_route = first_route(paths["tddft_gjf"]) if paths["tddft_gjf"] else ""
    protocol = "UNVERIFIED"
    if dft_route or td_route:
        dft_ok = "B3LYP/6-31G(d)" in dft_route and "Opt" in dft_route
        td_ok = "CAM-B3LYP" in td_route and "NStates=5" in td_route.replace(" ", "")
        # route text is "TD(NStates=5,Root=1)"
        td_ok = "CAM-B3LYP" in td_route and "NStates=5" in td_route
        if dft_ok and td_ok:
            protocol = "MATCHES_V31_B3LYP_OPT_CAMB3LYP_TD5"
        elif dft_route or td_route:
            protocol = "PRESENT_DIFFERENT_OR_PARTIAL"
    sidecar = read_json(paths["sidecar"])
    excitation = excitation_summary(read_json(paths["excitation_json"]))
    k234_dir = K234 / mol
    k234_manifest = read_json(k234_dir / "manifest.json") if k234_dir.exists() else None
    cubes = {}
    inventory = read_json(k234_dir / "field_inventory.json") if k234_dir.exists() else None
    if isinstance(inventory, dict):
        for channel, payload in inventory.items():
            if isinstance(payload, dict) and "present" in payload:
                cubes[channel] = bool(payload.get("present"))
    return {
        "molecule_id": mol,
        "workspace": str(base) if base else "",
        "in_indexes": {name: mol in ids for name, ids in indexes.items()},
        "protocol": protocol,
        "dft_route": dft_route,
        "tddft_route": td_route,
        "assets": assets,
        "sidecar": {
            "canonical_smiles": (sidecar or {}).get("canonical_smiles") if isinstance(sidecar, dict) else None,
            "num_atoms": (sidecar or {}).get("num_atoms") if isinstance(sidecar, dict) else None,
            "donor_smiles": (sidecar or {}).get("donor_smiles") if isinstance(sidecar, dict) else None,
            "acceptor_smiles": (sidecar or {}).get("acceptor_smiles") if isinstance(sidecar, dict) else None,
        },
        "excitation": excitation,
        "k234_dir_exists": k234_dir.exists(),
        "k234_passed": bool(isinstance(k234_manifest, dict) and k234_manifest.get("passed") is True),
        "k234_channels_present": cubes,
    }


def graph_stats(ids: set[str]) -> dict:
    by_donor = defaultdict(set)
    by_acceptor = defaultdict(set)
    bad = 0
    for mol in ids:
        match = ID_RE.match(mol)
        if not match:
            bad += 1
            continue
        donor, acceptor = match.group(1), match.group(2)
        by_donor[donor].add(acceptor)
        by_acceptor[acceptor].add(donor)
    donor_edit_pairs = sum(len(v) * (len(v) - 1) // 2 for v in by_acceptor.values())
    acceptor_edit_pairs = sum(len(v) * (len(v) - 1) // 2 for v in by_donor.values())
    cycles = 0
    donors = list(by_donor)
    for i, left in enumerate(donors):
        left_set = by_donor[left]
        for right in donors[i + 1:]:
            shared = len(left_set & by_donor[right])
            cycles += shared * (shared - 1) // 2
    degree_d = Counter(len(v) for v in by_donor.values())
    degree_a = Counter(len(v) for v in by_acceptor.values())
    return {
        "molecules": len(ids) - bad,
        "unparsed": bad,
        "unique_donors": len(by_donor),
        "unique_acceptors": len(by_acceptor),
        "donor_edit_pairs_same_acceptor": donor_edit_pairs,
        "acceptor_edit_pairs_same_donor": acceptor_edit_pairs,
        "complete_2x2_cycles": cycles,
        "note": "Counts are ID-graph counts from full_xy_pass_ids. They are not yet chemical-edit classes and are not proof that every cycle shares one protocol.",
        "donor_degree_min": min(degree_d) if degree_d else 0,
        "donor_degree_max": max(degree_d) if degree_d else 0,
        "acceptor_degree_min": min(degree_a) if degree_a else 0,
        "acceptor_degree_max": max(degree_a) if degree_a else 0,
    }


def panel_cycles(records: list[dict]) -> list[dict]:
    out = []
    for name, members in PILOT.items():
        by_id = {row["molecule_id"]: row for row in records if row["molecule_id"] in members}
        complete_files = all(
            by_id[m]["assets"]["excitation_json"]["status"] != "MISSING"
            and by_id[m]["excitation"]["n_states"] >= 5
            for m in members
        )
        out.append({
            "panel": name,
            "members": members,
            "all_four_have_s1_s5_json": complete_files,
            "missing_excitation_json": [m for m in members if by_id[m]["assets"]["excitation_json"]["status"] == "MISSING"],
        })
    return out


def main() -> None:
    REPORTS.mkdir(parents=True, exist_ok=True)
    indexes = {
        "full_xy_pass": load_ids(FE / "v4/full_xy_pass_ids.txt"),
        "h7316": load_ids(FE / "h7316_fixedgeom_v2/ids.txt"),
        "f1753": load_ids(FE / "f1753_wavefunction_v1/ids.txt"),
        "q1160": load_ids(FE / "q1160/ids.txt"),
        "rest18387": load_ids(FE / "rest18387/ids.txt"),
        "pm6_success_18647_file": load_ids(HOME_CALC / "pm6/all_pm6_success_ids_18647.txt"),
    }
    census_path = FE / "rest18387/four_batch_census.json"
    census = json.loads(census_path.read_text()) if census_path.exists() else {}
    records = [audit_molecule(mol, indexes) for mol in PILOT_IDS]
    stats = graph_stats(indexes["full_xy_pass"])
    panels = panel_cycles(records)
    k234_dirs = sum(1 for child in K234.iterdir() if child.is_dir()) if K234.exists() else None

    payload = {
        "pilot": records,
        "panels": panels,
        "full_xy_graph": stats,
        "k234_directory_count": k234_dirs,
        "four_batch_census_source": str(census_path),
        "four_batch_census_finished": census.get("finished"),
        "four_batch_targets": {name: batch.get("target") for name, batch in (census.get("batches") or {}).items()},
    }
    (REPORTS / "phase0_audit.json").write_text(json.dumps(payload, indent=2))
    (REPORTS / "full_xy_id_graph.json").write_text(json.dumps(stats, indent=2))

    lines = ["panel\tmolecule\tprotocol\tpm6_chk\tdft_chk\tdft_fchk\ttddft_chk\ttddft_log\texcitation_json\tn_states\tk234_passed\tworkspace"]
    for row in records:
        panel = next(name for name, members in PILOT.items() if row["molecule_id"] in members)
        a = row["assets"]
        lines.append("\t".join([
            panel,
            row["molecule_id"],
            row["protocol"],
            a["pm6_chk"]["status"],
            a["dft_chk"]["status"],
            a["dft_fchk"]["status"],
            a["tddft_chk"]["status"],
            a["tddft_log"]["status"],
            a["excitation_json"]["status"],
            str(row["excitation"].get("n_states")),
            str(row["k234_passed"]),
            row["workspace"],
        ]))
    (REPORTS / "pilot12_asset_matrix.tsv").write_text("\n".join(lines) + "\n")

    # Compact batch coverage from the existing census plus index sizes.
    coverage = {
        "source": "rest18387/four_batch_census.json dated 2026-11-24, plus local ID-list sizes. Not a new full filesystem recount.",
        "index_sizes": {name: len(ids) for name, ids in indexes.items()},
        "batches": {},
    }
    for name, batch in (census.get("batches") or {}).items():
        coverage["batches"][name] = {
            key: batch.get(key)
            for key in (
                "target", "pm6_normal_termination", "dft_success", "tddft_normal_termination",
                "feature_manifest_passed", "six_cubes_qa_passed", "pm6_remaining",
                "dft_remaining", "tddft_remaining", "feature_remaining", "cube_local_remaining",
            )
        }
    (REPORTS / "batch_coverage.json").write_text(json.dumps(coverage, indent=2))
    print(json.dumps({
        "pilot_written": len(records),
        "cycles": stats["complete_2x2_cycles"],
        "k234_directory_count": k234_dirs,
        "panels": panels,
    }, indent=2))


if __name__ == "__main__":
    main()
