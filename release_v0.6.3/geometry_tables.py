#!/usr/bin/env python3
"""Gaussian orientation tables and coordinate comparisons.

A matching directory is not a lineage. These helpers compare the coordinates
that one calculation actually wrote with the coordinates the next one read.
"""
from __future__ import annotations

from pathlib import Path

SYMBOLS = {1: "H", 6: "C", 7: "N", 8: "O", 9: "F", 16: "S", 17: "Cl", 35: "Br", 34: "Se"}
NUMBERS = {symbol: number for number, symbol in SYMBOLS.items()}


def orientation_tables(text: str) -> list[list[tuple[int, int, float, float, float]]]:
    """Return each complete orientation table as (center, Z, x, y, z)."""
    tables = []
    for label in ("Standard orientation:", "Input orientation:"):
        start = 0
        while True:
            index = text.find(label, start)
            if index < 0:
                break
            atoms = []
            dashes = 0
            reading = False
            for line in text[index:].splitlines()[1:]:
                stripped = line.strip()
                if stripped.startswith("---"):
                    dashes += 1
                    if dashes == 2:
                        reading = True
                        continue
                    if reading:
                        break
                    continue
                if not reading:
                    continue
                parts = stripped.split()
                if len(parts) < 6 or not parts[0].isdigit() or not parts[1].isdigit():
                    break
                center = int(parts[0])
                atomic_number = int(parts[1])
                atoms.append((center, atomic_number, float(parts[3]), float(parts[4]), float(parts[5])))
            if atoms and [row[0] for row in atoms] == list(range(atoms[0][0], atoms[0][0] + len(atoms))):
                tables.append(atoms)
            start = index + len(label)
    return tables


def gjf_coordinates(text: str) -> list[tuple[str, float, float, float]]:
    lines = text.splitlines()
    start = None
    for index, line in enumerate(lines):
        parts = line.split()
        if len(parts) == 2 and parts[0] in {"0", "1", "-1"} and parts[1] in {"1", "2", "3"}:
            start = index + 1
            break
    if start is None:
        raise ValueError("no charge/multiplicity line")
    atoms = []
    for line in lines[start:]:
        if not line.strip():
            break
        parts = line.split()
        atoms.append((parts[0], float(parts[1]), float(parts[2]), float(parts[3])))
    if not atoms:
        raise ValueError("no coordinates")
    return atoms


def max_coordinate_delta(left, right) -> float | None:
    if len(left) != len(right):
        return None
    delta = 0.0
    for one, two in zip(left, right):
        delta = max(delta, abs(one[0] - two[0]), abs(one[1] - two[1]), abs(one[2] - two[2]))
    return delta


def route_card(text: str) -> str | None:
    for line in text.splitlines():
        stripped = line.strip()
        if stripped.startswith("#"):
            return stripped
    return None
