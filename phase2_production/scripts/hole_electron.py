#!/usr/bin/env python3
"""Hole-electron analysis from a CAM-B3LYP TDDFT fchk plus its matching log."""
from __future__ import annotations

import json
import os
import re
import subprocess
from pathlib import Path

MULTIWFN = Path("/home/h3/yali862c/Gaussian/Fan/excitation/multiwfn/Multiwfn_3.8_dev_src_Linux/Multiwfn_noGUI")


def run_hole_electron(fchk: Path, log: Path, out: Path, root: int, grid_quality: int = 2, timeout: int = 1800) -> None:
    script = f"18\n1\n{log}\n{root}\n1\n{grid_quality}\n18\n0\nq\n"
    env = os.environ.copy()
    env["OMP_STACKSIZE"] = "512M"
    with out.open("w") as handle:
        subprocess.run(
            [str(MULTIWFN), str(fchk)],
            input=script,
            stdout=handle,
            stderr=subprocess.PIPE,
            text=True,
            check=False,
            timeout=timeout,
            env=env,
            cwd=out.parent,
        )


def parse_hole_electron(path: Path) -> dict:
    text = path.read_text(errors="replace") if path.is_file() else ""
    patterns = {
        "D_index_angstrom": r"D index is\s+([0-9.]+)\s+Angstrom",
        "H_index_angstrom": r"H index is\s+([0-9.]+)\s+Angstrom",
        "t_index_angstrom": r"t index is\s+([-0-9.]+)\s+Angstrom",
        "Sr_index": r"Sr index is\s+([0-9.]+)\s+a\.u\.",
        "Sm_index": r"Sm index is\s+([0-9.]+)\s+a\.u\.",
        "coulomb_ev": r"Coulomb attractive energy:\s+[-0-9.]+\s+a\.u\.\s+\(\s*([-0-9.]+)\s+eV\)",
    }
    parsed = {}
    for key, pattern in patterns.items():
        match = re.search(pattern, text)
        parsed[key] = float(match.group(1)) if match else None
    parsed["text_has_result"] = "D index is" in text
    return parsed
