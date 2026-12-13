#!/usr/bin/env python3
"""Extract certified scalar and orbital data for one P01 endpoint.

Uses the existing FCHK reader. Printed amplitudes are counted, not promoted
to Full XY. NTO and fragment CT are not computed from an incomplete print.
"""
import json
import sys
from pathlib import Path

import numpy as np

MOLECULES = Path("/home/h3/yali862c/ExcitationNexus_Jobs/molecules")
sys.path.insert(0, str(MOLECULES))
from FeatureEngineering.v4.transition_omega import amplitude_matrices, read_fchk_arrays, select_excited_state_block

HARTREE_EV = 27.211386245988
STATE = __import__("re").compile(r"Excited State\s+(\d+):\s+\S+\s+([0-9.]+) eV\s+([0-9.]+) nm\s+f=([0-9.]+)")


def headers(path):
    rows = []
    with Path(path).open(errors="replace") as handle:
        for line in handle:
            if len(line) < 44 or line[43] not in "IRCL":
                continue
            count = int(line[44:].split("N=", 1)[1].split()[0]) if "N=" in line[44:] else None
            rows.append((line[:43].strip(), count))
    return rows


def dipoles(lines):
    start = next(i for i, line in enumerate(lines) if line.strip().startswith("Ground to excited state transition electric dipole moments"))
    rows = []
    for line in lines[start + 2:start + 7]:
        parts = line.split()
        rows.append({"state": int(parts[0]), "au": [float(x) for x in parts[1:4]], "oscillator_strength": float(parts[5])})
    return rows


def main():
    mol, dft_fchk, td_fchk, td_log, out_dir = sys.argv[1:]
    destination = Path(out_dir)
    if (destination / f"{mol}.json").exists():
        raise SystemExit("refusing to overwrite")
    destination.mkdir(parents=True, exist_ok=True)
    dft_headers = dict(headers(dft_fchk))
    td_headers = dict(headers(td_fchk))
    dft = read_fchk_arrays(dft_fchk, {"Number of basis functions", "Number of alpha electrons", "Alpha Orbital Energies", "Dipole Moment"})
    n_basis = int(dft["Number of basis functions"])
    n_occ = int(dft["Number of alpha electrons"])
    energies = np.asarray(dft["Alpha Orbital Energies"], dtype=np.float64)
    if dft_headers["Alpha Orbital Energies"] != n_basis or energies.shape != (n_basis,):
        raise SystemExit("DFT orbital-energy array has the wrong length")
    if dft_headers["Alpha MO coefficients"] != n_basis * n_basis:
        raise SystemExit("DFT MO coefficient count does not match the basis")
    log_lines = Path(td_log).read_text(errors="replace").splitlines()
    if sum("Normal termination" in line for line in log_lines) != 1:
        raise SystemExit("TDDFT log is not one completed job")
    parsed = [match for match in (STATE.search(line) for line in log_lines) if match]
    if [int(match.group(1)) for match in parsed] != [1, 2, 3, 4, 5]:
        raise SystemExit("S1-S5 headers are not unique")
    td_basis = int(read_fchk_arrays(td_fchk, {"Number of basis functions"})["Number of basis functions"])
    if td_basis != n_basis or td_headers["Alpha MO coefficients"] != n_basis * n_basis:
        raise SystemExit("TDDFT basis does not match the DFT checkpoint")
    states = []
    for match in parsed:
        state = int(match.group(1))
        block, _span = select_excited_state_block(log_lines, state)
        _x, _y, counts = amplitude_matrices(block, n_occ, n_basis)
        space = n_occ * (n_basis - n_occ)
        states.append({
            "state": state,
            "energy_eV": float(match.group(2)),
            "wavelength_nm": float(match.group(3)),
            "oscillator_strength": float(match.group(4)),
            "printed_excitation_pairs": counts["n_excitation_pairs"],
            "occupied_virtual_space": space,
            "printed_xy_status": "PRINTED_AMPLITUDES_INCOMPLETE" if counts["n_excitation_pairs"] != space else "PRINT_COUNT_MATCHES_SPACE_NOT_CERTIFIED_FULL_XY",
        })
    homo = energies[n_occ - 1] * HARTREE_EV
    lumo = energies[n_occ] * HARTREE_EV
    payload = {
        "molecule_id": mol,
        "training_eligible": False,
        "n_basis": n_basis,
        "n_alpha": n_occ,
        "homo_eV": homo,
        "lumo_eV": lumo,
        "gap_eV": lumo - homo,
        "orbital_source": "B3LYP/6-31G(d) DFT fchk; these are not CAM-B3LYP orbitals",
        "dft_dipole_au": [float(x) for x in dft["Dipole Moment"]],
        "transition_dipoles_au": dipoles(log_lines),
        "states": states,
        "full_xy": "NOT_CERTIFIED",
        "nto": "NOT_COMPUTED",
        "fragment_ct": "NOT_COMPUTED",
        "historical_hole_electron_labels": "ISOLATED",
        "excited_state_density_count": td_headers.get("Excited state densities"),
    }
    (destination / f"{mol}.json").write_text(json.dumps(payload, indent=2) + "\n")
    np.savez(destination / f"{mol}_orbitals.npz", dft_orbital_energies_hartree=energies,
             transition_dipole_au=np.array([row["au"] for row in payload["transition_dipoles_au"]]))
    print(mol, "gap_eV", round(lumo - homo, 4), "xy", [row["printed_xy_status"] for row in states])


if __name__ == "__main__":
    main()
