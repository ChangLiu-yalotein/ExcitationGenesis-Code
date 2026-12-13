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


def _last_float(pattern: str, text: str):
    matches = re.findall(pattern, text)
    if not matches:
        return None
    value = matches[-1]
    return float(value[-1] if isinstance(value, tuple) else value)


def parse_hole_electron(path: Path) -> dict:
    """Parse one finished Multiwfn hole-electron output.

    The installed Multiwfn prints ``D index:`` and
    ``Sr index (integral of Sr function)``. The last match is kept when a
    file contains a repeated menu echo.
    """
    text = path.read_text(errors="replace") if path.is_file() else ""
    patterns = {
        "hole_integral": r"Integral of hole:\s+([-0-9.]+)",
        "electron_integral": r"Integral of electron:\s+([-0-9.]+)",
        "transition_density_integral": r"Integral of transition density:\s+([-0-9.]+)",
        "Sm_index_au": r"Sm index \(integral of Sm function\):\s+([-0-9.]+)\s+a\.u\.",
        "Sr_index_au": r"Sr index \(integral of Sr function\):\s+([-0-9.]+)\s+a\.u\.",
        "D_index_angstrom": r"D index:\s+([-0-9.]+)\s+Angstrom",
        "H_index_angstrom": r"H index:\s+([-0-9.]+)\s+Angstrom",
        "t_index_angstrom": r"t index:\s+([-0-9.]+)\s+Angstrom",
        "HDI": r"Hole delocalization index \(HDI\):\s+([-0-9.]+)",
        "EDI": r"Electron delocalization index \(EDI\):\s+([-0-9.]+)",
        "coulomb_au": r"Coulomb attractive energy:\s+([-0-9.]+)\s+a\.u\.",
        "coulomb_ev": r"Coulomb attractive energy:\s+[-0-9.]+\s+a\.u\.\s+\(\s*([-0-9.]+)\s+eV\s*\)",
        "excitation_energy_ev": r"Excitation energy of this state:\s+([-0-9.]+)\s+eV",
    }
    parsed = {key: _last_float(pattern, text) for key, pattern in patterns.items()}
    centroids = {}
    for label, key in (("hole", "hole_centroid_angstrom"), ("electron", "electron_centroid_angstrom")):
        found = re.findall(
            rf"Centroid of {label} in X/Y/Z:\s+([-0-9.]+)\s+([-0-9.]+)\s+([-0-9.]+)\s+Angstrom",
            text,
        )
        centroids[key] = [float(item) for item in found[-1]] if found else None
    parsed.update(centroids)
    parsed["n_d_index"] = len(re.findall(r"D index:\s+[-0-9.]+\s+Angstrom", text))
    parsed["n_coulomb"] = len(re.findall(r"Coulomb attractive energy:", text))
    parsed["text_has_result"] = parsed["D_index_angstrom"] is not None
    parsed["parser_version"] = "multiwfn_hole_electron_v2"
    return parsed
