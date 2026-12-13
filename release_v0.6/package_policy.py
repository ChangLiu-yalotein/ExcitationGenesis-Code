"""Baidu package policy for ExcitationGenesis.

Raw Gaussian files stay on the workspace. A feature archive may contain only
derived JSON that this module has checked.
"""
from __future__ import annotations

from pathlib import Path

FORBIDDEN_SUFFIXES = {".chk", ".fchk", ".wfn", ".wfx", ".rwf", ".log", ".gjf"}
SCHEMA = "excitationgenesis-scalars-v1"


def reject_raw_quantum(path: Path, arcname: str) -> None:
    if path.is_symlink():
        raise RuntimeError(f"refusing symlink: {arcname}")
    lowered = arcname.lower()
    if path.suffix.lower() in FORBIDDEN_SUFFIXES or lowered.endswith(tuple(FORBIDDEN_SUFFIXES)):
        raise RuntimeError(f"refusing raw quantum file: {arcname}")
    if path.suffix.lower() != ".json":
        raise RuntimeError(f"feature archive currently allows JSON only: {arcname}")
