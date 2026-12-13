#!/usr/bin/env python3
"""Write a constrained B3LYP input from a finished fixed-core PM6 job.

The Cartesian freeze list is copied from the PM6 input. The geometry is the
last chronological optimized orientation. Nothing is resnapped to a freely
optimized core.
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, "/home/h3/yali862c/ExcitationGenesis/release_v0.6.7")
from eg_audit import Z, final_opt, gjf, text  # noqa: E402

SYMBOLS = {number: symbol for symbol, number in Z.items() if number}


def main():
    pm6 = Path(sys.argv[1])
    work = Path(sys.argv[2])
    gjf_text = (pm6 / "pm6.gjf").read_text()
    freezes = [line for line in gjf_text.splitlines() if line.startswith("X ") and line.endswith(" F")]
    if len(freezes) != 23:
        raise SystemExit(f"expected 23 frozen atoms, found {len(freezes)}")
    initial = gjf(gjf_text)
    last = final_opt(text(pm6 / "pm6.log"))
    if initial["z"] != last["z"] or (initial["charge"], initial["multiplicity"]) != (0, 1):
        raise SystemExit("PM6 input and optimized element order differ")
    if any((work / name).exists() for name in ("dft.gjf", "dft.log", "dft.chk")):
        raise SystemExit(f"refusing to overwrite {work}")
    work.mkdir(parents=True, exist_ok=True)
    lines = [
        "%mem=16GB",
        "%nprocshared=16",
        f"%chk={(work / 'dft.chk').resolve()}",
        "#p B3LYP/6-31G(d) Opt=ModRedundant SCF=Converge=8 NoSymm",
        "",
        "P2 fixed core DFT from the shared-reference PM6 geometry",
        "",
        "0 1",
    ]
    for atomic_number, (x, y, z) in zip(last["z"], last["xyz"]):
        lines.append(f"{SYMBOLS[atomic_number]:2s}  {x:14.8f}  {y:14.8f}  {z:14.8f}")
    lines.extend(["", *freezes, ""])
    (work / "dft.gjf").write_text("\n".join(lines) + "\n")
    print(work / "dft.gjf")


if __name__ == "__main__":
    main()
