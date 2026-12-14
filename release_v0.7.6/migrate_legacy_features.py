#!/usr/bin/env python3
"""Create the Genesis Quark tree and copy the small legacy feature packs.

The 13.78 GB V0.5 raw archive stays on Baidu and is not downloaded.
"""
from __future__ import annotations

import json
from pathlib import Path

from upload_quark import FOLDERS, ROOT_PARTS, ensure, sha256, upload_file

ROOT = Path("/home/h3/yali862c/ExcitationGenesis")
TASK = ROOT / "phase2_production/reports/quark_v076"
FILES = [
    (
        Path("/tmp/eg_features_pilot_v06.tar"),
        "cf7bfe76bd6eec79dec1353001e38aad0737015dd53c5856947d91e65b8483f3",
    ),
    (
        Path("/data/horse/ws/yali862c-eg_phase2_20261212/features_v068_packages/eg_features_v068.tar"),
        "9740672cb327cd3f4ad6d2d91070b4ec986230d9f022be42c01736bd7e8f5830",
    ),
    (ROOT / "phase2_production/reports/features_pilot_v06.sha256", None),
    (ROOT / "phase2_production/reports/features_v068.sha256", None),
]


def main() -> None:
    TASK.mkdir(parents=True, exist_ok=True)
    root = ensure(ROOT_PARTS, TASK)
    folders = {}
    for name in FOLDERS:
        folders[name] = ensure(ROOT_PARTS + [name], TASK)
    legacy = folders["10_Legacy_Features"]
    uploaded = []
    for path, expected in FILES:
        if not path.is_file():
            raise SystemExit(f"missing local source: {path}")
        digest = sha256(path)
        if expected and digest != expected:
            raise SystemExit(f"sha256 mismatch for {path}")
        uploaded.append(upload_file(path, legacy, TASK))
    receipt = {
        "backend": "quark",
        "root": "/".join(ROOT_PARTS),
        "folders": folders,
        "legacy_parent": legacy,
        "uploaded": uploaded,
        "kept_on_baidu": [
            "v05_finished.tar",
            "v05_backup_manifest.sha256",
            "v05_closeout.json",
        ],
    }
    out = TASK / "legacy_upload_receipt.json"
    out.write_text(json.dumps(receipt, indent=2) + "\n")
    print(out.read_text(), flush=True)


if __name__ == "__main__":
    main()
