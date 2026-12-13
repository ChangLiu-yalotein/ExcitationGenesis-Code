"""Keep ambiguous core correspondences visible; no arbitrary alignment for quantum deltas."""

from .edits import records
from .chem import C, dump, maps, Counter


def common_maps(out):
    cores = {
        x["cut"]: x
        for x in records(out / "fragments.jsonl")
        if x["role"] == "anchor_core"
    }
    counts = Counter()
    with (out / "alignment.jsonl").open("w", encoding="utf8") as f:
        for r in records(out / "mmp.jsonl"):
            x, y = [cores[r[k]] for k in ("before_cut", "after_cut")]
            a, b = [C.MolFromSmiles(z["mapped"]) for z in [x, y]]
            if a.GetNumAtoms() != b.GetNumAtoms():
                raise ValueError("core size")
            for m, z in [(a, x), (b, y)]:
                v = maps(m)
                m.GetAtomWithIdx(v[z["assembly_map"]]).SetIsotope(501)
                m.GetAtomWithIdx(v[9000]).SetIsotope(502)
            choices = []
            for hit in b.GetSubstructMatches(
                a, uniquify=False, useChirality=True, maxMatches=257
            ):
                pairs = sorted(
                    (
                        t.GetAtomMapNum(),
                        b.GetAtomWithIdx(hit[t.GetIdx()]).GetAtomMapNum(),
                    )
                    for t in a.GetAtoms()
                    if t.GetAtomicNum()
                )
                if (x["assembly_map"], y["assembly_map"]) in pairs and (
                    x["edit"]["atom"],
                    y["edit"]["atom"],
                ) in pairs:
                    choices.append(pairs)
            if not choices:
                raise ValueError(r["id"])
            tag = "unique" if len(choices) == 1 else "ambiguous"
            counts[tag] += 1
            dump(
                f,
                id=r["id"],
                status=tag,
                matches_up_to_257=len(choices),
                atom_pairs=choices[0] if tag == "unique" else None,
                invariant_pairs=sorted(set.intersection(*map(set, choices)))
                if len(choices) < 257
                else None,
            )
    return dict(counts)
