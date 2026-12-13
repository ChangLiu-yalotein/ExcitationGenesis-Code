#!/usr/bin/env python3
"""Read-only recoverability check for three finished P01 endpoints.

Imports the first project's fchk and printed-amplitude parsers. It does not
edit that project, does not call Gaussian, and never marks a record trainable.
Printed X/Y pairs are counted against the occupied-virtual space. A shortfall
is incomplete print, not a certified Full XY matrix.
"""
import hashlib, json, re, sys
from pathlib import Path

MOLECULES = Path("/home/h3/yali862c/ExcitationNexus_Jobs/molecules")
sys.path.insert(0, str(MOLECULES))
from FeatureEngineering.v4.transition_omega import (  # noqa: E402
    amplitude_matrices,
    read_fchk_arrays,
    select_excited_state_block,
)

STATE = re.compile(r"Excited State\s+(\d+):\s+\S+\s+([0-9.]+) eV\s+([0-9.]+) nm\s+f=([0-9.]+)")
KEYS = {
    "Number of basis functions",
    "Number of alpha electrons",
    "Alpha Orbital Energies",
    "Alpha MO coefficients",
    "Shell types",
    "Shell to atom map",
}


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def sections(path):
    """Read real FCHK headers. A scalar field has no N= and must not be missed."""
    found = []
    with Path(path).open("r", errors="replace") as handle:
        for line in handle:
            if len(line) < 44 or line[43] not in "IRCL":
                continue
            name = line[:43].strip()
            count = None
            if "N=" in line[44:]:
                count = int(line[44:].split("N=", 1)[1].split()[0])
            found.append((name, count))
    return found


def main():
    mol, pm6_log, dft_fchk, td_log, td_fchk, out = sys.argv[1:]
    destination = Path(out)
    if destination.exists():
        raise SystemExit(f"refusing to overwrite {destination}")
    log = Path(td_log).read_text(errors="replace").splitlines()
    if sum("Normal termination" in line for line in log) != 1:
        raise SystemExit("TDDFT log is not one normally terminated job")
    headers = [match for match in (STATE.search(line) for line in log) if match]
    if [int(match.group(1)) for match in headers] != [1, 2, 3, 4, 5]:
        raise SystemExit("S1-S5 headers are missing or not a single contiguous set")
    arrays = read_fchk_arrays(td_fchk, KEYS)
    present_rows = sections(td_fchk)
    present = {name for name, _count in present_rows}
    counts = {name: count for name, count in present_rows if count is not None}
    n_basis = int(arrays["Number of basis functions"])
    n_occupied = int(arrays["Number of alpha electrons"])
    for name, expected in (("Alpha Orbital Energies", n_basis), ("Alpha MO coefficients", n_basis * n_basis)):
        if counts.get(name) != expected:
            raise SystemExit(f"{name} count {counts.get(name)} != {expected}")
    n_basis = int(arrays["Number of basis functions"])
    n_occupied = int(arrays["Number of alpha electrons"])
    states = []
    for match in headers:
        state = int(match.group(1))
        energy, wavelength, oscillator = map(float, match.groups()[1:])
        block, _span = select_excited_state_block(log, state)
        _x, _y, counts = amplitude_matrices(block, n_occupied, n_basis)
        space = n_occupied * (n_basis - n_occupied)
        complete = counts["n_excitation_pairs"] == space and counts["n_deexcitation_pairs"] == space
        states.append({
            "state": state,
            "energy_eV": energy,
            "wavelength_nm": wavelength,
            "oscillator_strength": oscillator,
            "eV_times_nm": energy * wavelength,
            "printed_excitation_pairs": counts["n_excitation_pairs"],
            "printed_deexcitation_pairs": counts["n_deexcitation_pairs"],
            "occupied_virtual_space": space,
            "printed_xy_status": "PRINTED_SPACE_FILLED" if complete else "PRINTED_AMPLITUDES_INCOMPLETE",
        })
    payload = {
        "molecule_id": mol,
        "training_eligible": False,
        "pm6_log_sha256": sha256(pm6_log),
        "tddft_log_sha256": sha256(td_log),
        "dft_fchk_sha256": sha256(dft_fchk),
        "tddft_fchk_sha256": sha256(td_fchk),
        "tddft_fchk_sections_requested": {key: key in present for key in sorted(KEYS)},
        "n_basis": n_basis,
        "n_alpha_electrons": n_occupied,
        "states": states,
        "full_xy": "NOT_CERTIFIED",
        "nto": "NOT_COMPUTED",
        "historical_hole_electron_labels": "ISOLATED",
        "note": "Scalar S1-S5 headers are from the single normal TDDFT log. Printed pairs are not promoted to Full XY unless they fill the occupied-virtual space, and even then this pilot does not certify NTO or fragment CT.",
    }
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"molecule_id": mol, "printed_xy_status": [row["printed_xy_status"] for row in states]}))


if __name__ == "__main__":
    main()
