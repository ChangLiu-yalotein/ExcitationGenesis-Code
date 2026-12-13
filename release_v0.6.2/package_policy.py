"""Archive checks for excitationgenesis-scalars-v2.

Raw Gaussian files stay on the workspace. A v2 JSON row may be packed only
after its schema and training flag have been checked. scalars-v1 remains
exploratory and is not accepted here.
"""
from __future__ import annotations

import json
from pathlib import Path

FORBIDDEN_SUFFIXES = {".chk", ".fchk", ".wfn", ".wfx", ".rwf", ".log", ".gjf"}
SCHEMA = "excitationgenesis-scalars-v2"
HETERO = {"D_A", "A_D"}


def reject_raw_quantum(path: Path, arcname: str) -> None:
    if path.is_symlink():
        raise RuntimeError(f"refusing symlink: {arcname}")
    lowered = arcname.lower()
    if path.suffix.lower() in FORBIDDEN_SUFFIXES or lowered.endswith(tuple(FORBIDDEN_SUFFIXES)):
        raise RuntimeError(f"refusing raw quantum file: {arcname}")
    if path.suffix.lower() != ".json":
        raise RuntimeError(f"feature archive currently allows JSON only: {arcname}")
    record = json.loads(path.read_text(encoding="utf8"))
    if record.get("schema") != SCHEMA:
        raise RuntimeError(f"refusing non-v2 feature: {arcname}")
    if record.get("training_eligible") and record.get("pair_class") not in HETERO:
        raise RuntimeError(f"training row is not a hetero pair: {arcname}")
    if record.get("training_eligible") and record.get("archive_role") != "formal_da":
        raise RuntimeError(f"training row is not marked formal_da: {arcname}")
    if record.get("identity_status") == "missing" and record.get("training_eligible"):
        raise RuntimeError(f"training row has no identity: {arcname}")
