#!/usr/bin/env python3
"""Read the last Gaussian orientation table, including logs without Standard orientation."""
from __future__ import annotations

from pathlib import Path

SYMBOLS = {1: "H", 6: "C", 7: "N", 8: "O", 9: "F", 16: "S", 17: "Cl", 35: "Br", 34: "Se"}


def last_orientation(text: str):
    marks = []
    for label in ("Standard orientation:", "Input orientation:"):
        start = 0
        while True:
            index = text.find(label, start)
            if index < 0:
                break
            marks.append(index)
            start = index + len(label)
    if not marks:
        raise ValueError("no orientation table")
    table = text[max(marks):].split("Rotational constants", 1)[0]
    atoms = []
    for line in table.splitlines():
        parts = line.split()
        if len(parts) == 6 and parts[0].isdigit() and parts[1].isdigit():
            atoms.append((int(parts[1]), float(parts[3]), float(parts[4]), float(parts[5])))
    if not atoms:
        raise ValueError("orientation table had no atoms")
    return atoms


def write_opt_gjf(path: Path, atoms, mol_id: str, chk: str, route: str, title: str, nproc: int, mem: str):
    lines = [
        f"%mem={mem}",
        f"%nprocshared={nproc}",
        f"%chk={chk}",
        route,
        "",
        title,
        "",
        "0 1",
    ]
    for atomic_number, x, y, z in atoms:
        lines.append(f"{SYMBOLS[atomic_number]:2s}  {x:12.6f}  {y:12.6f}  {z:12.6f}")
    lines.extend(["", ""])
    path.write_text("\n".join(lines))


if __name__ == "__main__":
    sample = Path("/data/horse/ws/yali862c-eg_phase2_20261212/quantum_v04/pm6_retry1/EGV03_039/EGV03_039_pm6.log")
    atoms = last_orientation(sample.read_text(errors="replace"))
    assert atoms[3][0] == 16, atoms[3]
    print("atoms", len(atoms), "sulfur_ok")
