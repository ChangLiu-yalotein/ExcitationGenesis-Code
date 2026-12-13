"""Offline calculation after external verification of archive, state and protocol lineage."""

from .edits import records
from .chem import ROOT, Path, write, csv, json
from .oracle import record_return, make_pair
import argparse, hashlib


def analyse(endpoints, panel=None):
    if panel is None:
        with open(ROOT / "results/pilot12.csv", encoding="utf-8-sig") as f:
            panel = list(csv.DictReader(f))
    rows = {}
    for ep in endpoints:
        r = record_return(ep)
        if r["product_id"] in rows:
            raise ValueError("duplicate endpoint; run one protocol per analysis")
        rows[r["product_id"]] = r
    if set(rows) != {p["product_id"] for p in panel}:
        raise ValueError("incomplete or unrelated panel")
    if (
        len(
            {
                tuple(
                    r[k]
                    for k in ["fidelity", "protocol", "alignment", "state", "split"]
                )
                for r in rows.values()
            }
        )
        != 1
    ):
        raise ValueError("mixed protocol or split")
    if next(iter(rows.values()))["fidelity"] != "TDDFT":
        raise ValueError("TDDFT panel expected")
    groups = {}
    for p in panel:
        if (p["panel"], p["cell"]) in groups:
            raise ValueError("duplicate cell")
        groups[p["panel"], p["cell"]] = rows[p["product_id"]]
    out = {}
    for k in sorted({k for k, c in groups}):
        a, b, c, d = [groups[k, i]["values"] for i in ["00", "01", "10", "11"]]
        out[k] = {}
        for t in sorted(set(a) & set(b) & set(c) & set(d)):
            x, y = c[t] - a[t], d[t] - b[t]
            out[k][t] = dict(
                delta_D_given_AF=x,
                delta_D_given_AOMe=y,
                interaction=y - x,
                opposite_sign_raw=x * y < 0,
            )
        if not out[k]:
            raise ValueError("no shared property")
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("returns", type=Path)
    ap.add_argument("raw_dir", type=Path)
    ap.add_argument("out", type=Path)
    a = ap.parse_args()
    rows = list(records(a.returns))
    for r in rows:
        record_return(r)
        with open(a.raw_dir / r["source_sha256"], "rb") as f:
            if hashlib.file_digest(f, "sha256").hexdigest() != r["source_sha256"]:
                raise ValueError("bad source checksum")
    with a.out.open("x", encoding="utf8") as f:
        json.dump(analyse(rows), f, indent=2, allow_nan=False)
