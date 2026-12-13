#!/usr/bin/env python3
"""Write one constrained B3LYP input from a finished PM6 dihedral log.

The final geometry is the last chronological orientation before normal
termination. This does not use the older all-Standard-then-Input parser.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path("/home/h3/yali862c/ExcitationGenesis")
sys.path.insert(0, str(ROOT / "release_v0.6.7"))
from eg_audit import Z, final_opt, gjf, text  # noqa: E402

SYMBOLS = {number: symbol for symbol, number in Z.items() if number}


def main():
    source = Path(sys.argv[1])
    work = Path(sys.argv[2])
    record = json.loads((source / "record.json").read_text())
    log = text(source / "run.log")
    if "Stationary point found" not in log or log.count("Normal termination of Gaussian") != 1:
        raise SystemExit(f"{source} is not a single finished optimization")
    last = final_opt(log)
    initial = gjf(text(source / "input.gjf"))
    if initial["z"] != last["z"] or (initial["charge"], initial["multiplicity"]) != (0, 1):
        raise SystemExit("PM6 input and final element order do not match")
    name = work.name
    if any((work / filename).exists() for filename in (f"{name}_dft.gjf", f"{name}_dft.log", f"{name}_dft.chk")):
        raise SystemExit(f"refusing to overwrite {work}")
    work.mkdir(parents=True, exist_ok=True)
    indices = " ".join(str(i) for i in record["gaussian_torsion_indices_1based"])
    chk = work / f"{name}_dft.chk"
    lines = [
        "%mem=16GB",
        "%nprocshared=16",
        f"%chk={chk.resolve()}",
        "#p B3LYP/6-31G(d) Opt=ModRedundant SCF=Converge=8 NoSymm",
        "",
        f"{record['molecule_id']} DFT from angle-held PM6 {record['target_degrees']}",
        "",
        "0 1",
    ]
    for atomic_number, (x, y, z) in zip(last["z"], last["xyz"]):
        lines.append(f"{SYMBOLS[atomic_number]:2s}  {x:14.8f}  {y:14.8f}  {z:14.8f}")
    lines.extend(["", f"D {indices} F", ""])
    (work / f"{name}_dft.gjf").write_text("\n".join(lines) + "\n")
    print(work / f"{name}_dft.gjf")


if __name__ == "__main__":
    main()
