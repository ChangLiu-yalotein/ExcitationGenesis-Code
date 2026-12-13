#!/usr/bin/env python3
"""Write PM6 inputs for the missing before endpoints of the selected panels."""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, "/home/h3/yali862c/ExcitationGenesis/release_v0.3")
from atom_identity import identify_and_embed, write_gjf

MANIFEST = Path("/home/h3/yali862c/ExcitationGenesis/phase2_production/reports/v04_before_manifest.json")
OUT = Path("/data/horse/ws/yali862c-eg_phase2_20261212/quantum_v04/before_pm6")


def main():
    rows = json.loads(MANIFEST.read_text())
    lines = []
    for row in rows:
        mol, records, method = identify_and_embed(row["smiles"])
        folder = OUT / row["id"]
        folder.mkdir(parents=True, exist_ok=True)
        write_gjf(
            folder / f"{row['id']}_pm6.gjf",
            mol,
            row["id"],
            "#p PM6 Opt",
            f"Unedited endpoint for panel {row['panel']}",
            str(folder / f"{row['id']}_pm6.chk"),
            8,
            "16GB",
        )
        (folder / "atom_identity.json").write_text(json.dumps({
            **row,
            "role": "before",
            "conformer_method": method,
            "gaussian_atoms": records,
            "archive_overlap": "UNKNOWN",
            "protocol": "PM6 Opt, charge 0, multiplicity 1",
        }, indent=2) + "\n")
        lines.append(row["id"])
    (OUT / "batch.txt").write_text("\n".join(lines) + "\n")
    print(json.dumps({"prepared": len(lines)}))


if __name__ == "__main__":
    main()
