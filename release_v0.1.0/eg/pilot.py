"""Three replicated 2 x 2 substitutions. All row numbers are snapshot-local."""

from .edits import *
from .v531 import assemble_monomer

D_PAIRS = [(213, 285), (330, 191), (348, 218)]
A_PAIR = (709, 711)


def pilot(out):
    catalog = {r["id"]: r["smiles"] for r in records(out / "parents.jsonl")}
    links = {}
    for pair in records(out / "mmp.jsonl"):
        if {pair["removed"], pair["added"]} != {"F[*:1]", "CO[*:1]"}:
            continue
        ids = [pair[x + "_cut"].rsplit(":", 1)[0] for x in ["before", "after"]]
        if pair["removed"] != "F[*:1]":
            ids.reverse()
        links[tuple(ids)] = pair["id"]
    rows = []
    for k, don in enumerate(D_PAIRS, 1):
        for i, j in itertools.product(range(2), repeat=2):
            d, a = "D:" + str(don[i]), "A:" + str(A_PAIR[j])
            m, (u, v) = assemble_monomer(catalog[d], catalog[a])
            check = clean(mapped(m))
            rows.append(
                dict(
                    panel=k,
                    cell=str(i) + str(j),
                    D_row=d,
                    A_row=a,
                    D_group=["F", "OMe"][i],
                    A_group=["F", "OMe"][j],
                    D_pair=links[tuple("D:" + str(x) for x in don)],
                    A_pair=links[tuple("A:" + str(x) for x in A_PAIR)],
                    D_atom0=u,
                    A_atom0=v,
                    product_smiles=sm(m),
                    product_id=uid(sm(m)),
                    status="GRAPH_ONLY",
                    archive="UNRESOLVED",
                    E1_eV="",
                    sum_f123="",
                    J_eh_eV="",
                    protocol="",
                    run_hash="",
                )
            )
    if len({x["product_smiles"] for x in rows}) != 12:
        raise ValueError("collapsed factorial panel")
    with open(out / "pilot12.csv", "w", newline="", encoding="utf-8-sig") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    return len(rows)
