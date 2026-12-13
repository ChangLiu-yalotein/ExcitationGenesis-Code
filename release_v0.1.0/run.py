"""Rebuild into a fresh directory. No database writes or model calls."""

import argparse, hashlib, sys, platform
from importlib.metadata import version
from eg.registry import build
from eg.alignment import common_maps
from eg.edits import enumerate_edits, records
from eg.chem import ROOT, IN, Path, write
from eg.pilot import pilot
from eg.search import smoke
from collections import Counter


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def check_frozen():
    for line in (ROOT / "FROZEN.sha256").read_text().splitlines():
        h, f = line.split("  ")
        if sha(ROOT / f) != h:
            raise ValueError("modified input " + f)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=Path("replay"))
    out = parser.parse_args().out
    check_frozen()
    out.mkdir(parents=True, exist_ok=False)
    report = build(out)
    report["alignment"] = common_maps(out)
    report["candidate_audit"] = enumerate_edits(out)
    report["pilot_n"] = pilot(out)
    smoke(out)
    regs = list(records(out / "fragments.jsonl"))
    checks = list(records(out / "roundtrip.jsonl"))
    if not all(x["exact"] for x in checks):
        raise ValueError("roundtrip")
    report["registry"] = dict(
        records=len(regs),
        distinct_keys=len({r["fragment_key"] for r in regs}),
        roles=Counter(r["role"] for r in regs),
        cut_pass=len(checks) - report["whole"],
        uncut_pass=report["whole"],
    )
    report["pairs_by_side"] = Counter(r["side"] for r in records(out / "mmp.jsonl"))
    report["anchored_cartesian_upper_bound"] = (
        report["D"]["anchored"] * report["A"]["anchored"]
    )
    write(out / "summary.json", report)
    write(
        out / "manifest.json",
        dict(
            version="0.1.0",
            python=platform.python_version(),
            seed=531,
            packages={k: version(k) for k in ["rdkit", "numpy", "crem"]},
            frozen=sha(ROOT / "FROZEN.sha256"),
            hashes={p.name: sha(p) for p in sorted(out.iterdir())},
            test_oracle="SHA256 prefix, no properties",
        ),
    )
    print(report)


if __name__ == "__main__":
    main()
