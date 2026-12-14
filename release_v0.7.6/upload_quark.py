#!/usr/bin/env python3
"""Upload checked ExcitationGenesis archives to Quark.

Reuses the ExcitationNexus Quark client and the saved authorization.
Does not log in, refresh tokens, print credentials, or delete workspace files.
"""
from __future__ import annotations

import hashlib
import json
import subprocess
import tarfile
import time
from pathlib import Path

CLI = Path.home() / ".local/share/quarkclouddrive_official/skills/quarkclouddrive/scripts/quark-drive.cjs"
SESSION = "excitationgenesis-v076"
ROOT_PARTS = ["HPC_molecule_backup", "ExcitationGenesis"]
FOLDERS = [
    "01_Chemical_Genome",
    "02_PM6_Features",
    "03_DFT_Features",
    "04_TDDFT_Features",
    "05_Spatial_Features",
    "06_Mechanism_Studies",
    "07_Edit_Response",
    "08_Material_Validation",
    "09_Manifests_QA",
    "10_Legacy_Features",
]
FORBIDDEN = {".chk", ".fchk", ".log", ".gjf", ".rwf", ".wfn", ".wfx"}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def cli(*args: str) -> dict:
    delay = 20
    command = ["node", str(CLI), *args, "--session-id", SESSION]
    for attempt in range(1, 6):
        try:
            result = subprocess.run(command, cwd=CLI.parent.parent, capture_output=True, text=True, timeout=600)
        except subprocess.TimeoutExpired:
            if attempt == 5:
                raise RuntimeError("Quark command timed out")
            time.sleep(delay)
            delay = min(delay * 2, 120)
            continue
        messages = []
        for line in result.stdout.splitlines():
            try:
                value = json.loads(line)
            except ValueError:
                continue
            if value.get("type") == "result":
                messages.append(value)
        if result.returncode == 0 and messages and messages[-1].get("code") == 0:
            return messages[-1].get("data") or {}
        detail = messages[-1].get("msg") if messages else (result.stderr or result.stdout)[-300:]
        if attempt == 5 or not any(token in str(detail).lower() for token in ("timeout", "timed out", "502", "503", "504")):
            raise RuntimeError(detail or "Quark CLI failed")
        time.sleep(delay)
        delay = min(delay * 2, 120)
    raise RuntimeError("Quark retries exhausted")


def listing(parent: str, task_dir: Path) -> dict[str, dict]:
    payload = cli("browse", "--parent-fid", parent, "--all", "--task-dir", str(task_dir))
    rows = {}
    for line in Path(payload["file_path"]).read_text().splitlines():
        if not line.strip():
            continue
        row = json.loads(line)
        name, fid = row.get("filename"), row.get("fid")
        if name and fid:
            rows[name] = row
    return rows


def ensure(parts: list[str], task_dir: Path) -> str:
    parent = "0"
    for part in parts:
        rows = listing(parent, task_dir)
        fid = rows.get(part, {}).get("fid")
        if not fid:
            cli("create-folder", "--dir-path", part, "--parent-fid", parent)
            time.sleep(2)
            fid = listing(parent, task_dir)[part]["fid"]
        parent = fid
    return parent


def reject_archive(path: Path) -> None:
    if path.suffixes[-2:] != [".tar"] and not path.name.endswith(".tar"):
        if path.suffix.lower() in FORBIDDEN:
            raise RuntimeError(f"refusing raw quantum file: {path.name}")
        return
    with tarfile.open(path, "r") as archive:
        for member in archive.getmembers():
            if member.issym() or member.islnk():
                raise RuntimeError(f"refusing link in archive: {member.name}")
            suffix = Path(member.name).suffix.lower()
            if suffix in FORBIDDEN:
                raise RuntimeError(f"refusing raw quantum member: {member.name}")


def upload_file(path: Path, parent: str, task_dir: Path) -> dict:
    reject_archive(path)
    digest = sha256(path)
    remote = listing(parent, task_dir).get(path.name)
    if not remote or int(remote.get("size", -1)) != path.stat().st_size:
        result = cli("upload", str(path), "--parent-fid", parent)
        if result.get("successCount") not in (None, 1) and int(result.get("successCount", 0)) < 1:
            raise RuntimeError(f"upload was not confirmed: {result}")
        remote = listing(parent, task_dir).get(path.name)
    if not remote or int(remote.get("size", -1)) != path.stat().st_size:
        raise RuntimeError(f"remote size mismatch for {path.name}")
    return {
        "name": path.name,
        "bytes": path.stat().st_size,
        "sha256": digest,
        "remote_size": int(remote["size"]),
        "remote_fid": remote.get("fid"),
    }
