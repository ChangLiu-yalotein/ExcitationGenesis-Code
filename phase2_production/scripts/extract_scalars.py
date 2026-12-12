#!/usr/bin/env python3
"""Extract S1-S5 scalar headers from existing TDDFT logs. Missing stays missing."""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

ROOT = Path("/home/h3/yali862c/ExcitationGenesis")
PATHS = json.loads((ROOT / "config/paths.json").read_text())
POINTERS = Path(PATHS["workspace_pointers"])
IDS = Path(PATHS["full_xy_ids"])
WS = Path(PATHS["phase2_ws"]) / "scalars"
EXCITED = re.compile(
    r"Excited State\s+(\d+):\s+(\S+)\s+([0-9.]+) eV\s+([0-9.]+) nm\s+f=([0-9.]+)"
)


def workspace(mol: str) -> Path | None:
    pointer = POINTERS / f"{mol}.txt"
    if not pointer.is_file():
        return None
    root = Path(pointer.read_text().strip())
    candidate = root / mol
    return candidate if candidate.is_dir() else None


def main():
    chunk = int(sys.argv[1])
    nchunks = int(sys.argv[2])
    ids = [line.strip() for line in IDS.read_text().splitlines() if line.strip()]
    selected = [mol for index, mol in enumerate(ids) if index % nchunks == chunk]
    WS.mkdir(parents=True, exist_ok=True)
    out = WS / f"chunk_{chunk:03d}.jsonl"
    counts = {"n": 0, "with_states": 0, "missing_log": 0, "missing_pointer": 0}
    with out.open("w") as handle:
        for mol in selected:
            counts["n"] += 1
            base = workspace(mol)
            record = {"molecule": mol, "states": [], "status": "MISSING_POINTER"}
            if base is None:
                counts["missing_pointer"] += 1
            else:
                log = base / "tddft" / f"{mol}_tddft.log"
                record["log"] = str(log)
                if not log.is_file():
                    record["status"] = "MISSING_LOG"
                    counts["missing_log"] += 1
                else:
                    text = log.read_text(errors="replace")
                    route = "CAM-B3LYP" if "CAM-B3LYP" in text else "UNSTATED"
                    for state, symmetry, energy, wavelength, strength in EXCITED.findall(text):
                        record["states"].append({
                            "state": int(state),
                            "symmetry": symmetry,
                            "energy_ev": float(energy),
                            "wavelength_nm": float(wavelength),
                            "oscillator_strength": float(strength),
                            "protocol": route,
                            "identity": "root index, not a tracked electronic state",
                        })
                    record["status"] = "EXTRACTED" if record["states"] else "NO_EXCITED_STATE_LINE"
                    if record["states"]:
                        counts["with_states"] += 1
            handle.write(json.dumps(record) + "\n")
    summary = WS / f"chunk_{chunk:03d}.summary.json"
    summary.write_text(json.dumps(counts, indent=2))
    print(json.dumps(counts))


if __name__ == "__main__":
    main()
