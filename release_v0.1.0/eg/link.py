"""Content-based lookup against a user-curated, frozen historical crosswalk."""

import json, csv, argparse, gzip, hashlib
from collections import defaultdict
from .chem import IN, ROOT, C, key, Path, dump


def crosswalk(path, hash_expected):
    if hashlib.sha256(path.read_bytes()).hexdigest() != hash_expected:
        raise ValueError("unfrozen mapping")
    with gzip.open(IN / "inventory.csv.gz", "rt", encoding="utf-8-sig") as f:
        ids = {r["molecule_id"] for r in csv.DictReader(f)}
    lookup = defaultdict(list)
    done = set()
    with path.open(encoding="utf-8-sig") as f:
        for r in csv.DictReader(f):
            name = r["molecule_id"]
            if name in done or name not in ids or r["mapping_status"] != "VERIFIED":
                raise ValueError("duplicate, unknown or unresolved ID " + name)
            m = C.MolFromSmiles(r["archived_product_smiles"])
            if m is None or any(not a.GetAtomicNum() for a in m.GetAtoms()):
                raise ValueError(name)
            done.add(name)
            lookup[key(m)].append(name)
    return lookup, len(ids) - len(done)


def link(path, expected, out, results=ROOT / "results"):
    lookup, gaps = crosswalk(path, expected)
    with (results / "pilot12.csv").open(encoding="utf-8-sig") as f:
        items = [(r["product_id"], r["product_smiles"]) for r in csv.DictReader(f)]
    with (results / "candidates.jsonl").open() as f:
        for row in map(json.loads, f):
            items.append((row["id"], row["after"]))
    with out.open("x", encoding="utf8") as f:
        for code, s in items:
            hits = lookup.get(s, [])
            status = (
                "MULTIPLE"
                if len(hits) > 1
                else "GRAPH_HIT"
                if hits
                else "UNKNOWN"
                if gaps
                else "NO_GRAPH_HIT"
            )
            dump(
                f,
                id=code,
                hits=hits,
                unmapped_ids=gaps,
                status=status,
                labels_authorized=False,
            )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("mapping", type=Path)
    p.add_argument("sha256")
    p.add_argument("out", type=Path)
    a = p.parse_args()
    link(a.mapping, a.sha256, a.out)
