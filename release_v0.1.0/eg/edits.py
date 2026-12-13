"""Bounded single-step structural enumeration. Inputs are always unassembled parents."""

from .chem import *

OPS = ("add", "delete", "replace", "swap", "move", "bridge")
HAL = {"F", "Cl", "Br"}


def records(path):
    with open(path, encoding="utf8") as f:
        for line in f:
            yield json.loads(line)


def clean(m):
    C.SanitizeMol(m)
    C.AssignStereochemistry(m, cleanIt=True, force=True)
    if (
        len(C.GetMolFrags(m)) != 1
        or C.GetFormalCharge(m)
        or any(
            a.GetNumRadicalElectrons() or not a.GetAtomicNum() or a.GetFormalCharge()
            for a in m.GetAtoms()
        )
    ):
        raise ValueError("charge, unclosed port, radical or disconnected graph")
    maps(m)
    if sm(C.MolFromSmiles(sm(m))) != sm(m):
        raise ValueError("serialization")
    return m


def consume(a):
    if not a.GetTotalNumHs():
        raise ValueError("missing H")
    if a.GetNumExplicitHs():
        a.SetNumExplicitHs(a.GetNumExplicitHs() - 1)


def assemble(d, p, a, q):
    # Exact V5.3.1 single-link convention on already mapped, possibly edited graphs.
    x = C.Mol(a)
    for atom in x.GetAtoms():
        atom.SetAtomMapNum(atom.GetAtomMapNum() + 10000)
    mol = C.RWMol(C.CombineMols(d, x))
    v = maps(mol)
    for idx in [v[p], v[10000 + q]]:
        consume(mol.GetAtomWithIdx(idx))
    mol.AddBond(v[p], v[10000 + q], C.BondType.SINGLE)
    return clean(mol.GetMol())


def proposals(m, p, idx, op, partners):
    # p is zero-based in parent, outputs use 1-based atom maps.
    x = mapped(m)
    port = p + 1
    if op in ("move", "add"):
        if op == "move" and kind(m.GetAtomWithIdx(p)) != "ar_C_0":
            return
        for atom in m.GetAtoms():
            i = atom.GetIdx()
            if i == p or kind(atom) != "ar_C_0" or atom.GetTotalNumHs() != 1:
                continue
            if op == "move":
                yield x, i + 1, dict(site=i + 1)
            else:
                t = C.RWMol(x)
                f = C.Atom("F")
                f.SetAtomMapNum(5000)
                consume(t.GetAtomWithIdx(i))
                t.AddBond(i, t.AddAtom(f), C.BondType.SINGLE)
                yield t.GetMol(), port, dict(site=i + 1)
        return
    for r in idx:
        i, j = r["edit"]["atom"] - 1, r["edit"]["partner"] - 1
        a, b = x.GetAtomWithIdx(i), x.GetAtomWithIdx(j)
        meta = dict(cut=r["cut"], site=i + 1, peer=j + 1)
        if kind(a) != "ar_C_0":
            continue
        if op in ("delete", "replace") and b.GetSymbol() in HAL and b.GetDegree() == 1:
            t = C.RWMol(x)
            if op == "delete":
                t.RemoveAtom(j)
            else:
                t.GetAtomWithIdx(j).SetAtomicNum(17 if b.GetSymbol() == "F" else 9)
                t.GetAtomWithIdx(j).SetAtomMapNum(5000)
            yield t.GetMol(), port, meta
        if (
            op == "bridge"
            and "PI:aromatic_single" in r["methods"]
            and kind(b) == "ar_C_0"
        ):
            t = C.RWMol(C.CombineMols(x, mapped(C.MolFromSmiles("c1ccccc1"), 5000)))
            n = x.GetNumAtoms()
            t.RemoveBond(i, j)
            t.AddBond(i, n, C.BondType.SINGLE)
            t.AddBond(n + 3, j, C.BondType.SINGLE)
            yield t.GetMol(), port, meta
        if op == "swap" and "same_side_r2_arC" in r["compatibility"]:
            for alt in partners[r["parent"][0], r["context_r2"]]:
                if alt["parent"] == r["parent"]:
                    continue
                z = C.MolFromSmiles(alt["mapped"])
                for at in z.GetAtoms():
                    if at.GetAtomicNum():
                        at.SetAtomMapNum(2000 + at.GetAtomMapNum())
                yield (
                    reconstruct(r["mapped"], sm(z)),
                    port,
                    meta | dict(donor_branch=alt["id"]),
                )


def verify_edit(before, p, after, q, op, meta):
    clean(after)
    u, v = maps(before), maps(after)
    if p not in v or q not in v or (p != q) != (op == "move"):
        raise ValueError("anchor")
    for k in u.keys() & v.keys():
        a, b = before.GetAtomWithIdx(u[k]), after.GetAtomWithIdx(v[k])
        if (a.GetSymbol(), a.GetIsAromatic(), a.GetIsotope()) != (
            b.GetSymbol(),
            b.GetIsAromatic(),
            b.GetIsotope(),
        ):
            raise ValueError("retained atom changed")

    def edges(m):
        return {
            tuple(
                sorted(
                    (b.GetBeginAtom().GetAtomMapNum(), b.GetEndAtom().GetAtomMapNum())
                )
            ): str(b.GetBondType())
            for b in m.GetBonds()
        }

    e, f = edges(before), edges(after)
    changed = {k for k in e if e[k] != f.get(k)}
    expected = (
        {tuple(sorted((meta["site"], meta["peer"])))} if "peer" in meta else set()
    )
    if {k for k in changed if set(k) & v.keys()} != expected:
        raise ValueError("unexpected cut")
    if any(k not in e and set(k) <= u.keys() for k in f):
        raise ValueError("unexpected retained bond")
    if any(a.GetAtomMapNum() == q and not a.GetTotalNumHs() for a in after.GetAtoms()):
        raise ValueError("port exhausted")
    return dict(removed=sorted(u.keys() - v.keys()), added=sorted(v.keys() - u.keys()))


def enumerate_edits(out, limit=24):
    bank = {pid: (m, p, r) for pid, m, p, r in load_parents()}
    known = {r["port_key"] for m, p, r in bank.values()}
    idx, partners = defaultdict(list), defaultdict(list)
    for r in records(out / "fragments.jsonl"):
        if r["hold"] or r["role"] == "whole":
            continue
        if r["role"] == "anchor_core":
            idx[r["parent"]].append(r)
        elif "same_side_r2_arC" in r["compatibility"] and not any(
            s in r["mapped"] for s in ("/", "\\")
        ):
            partners[r["parent"][0], r["context_r2"]].append(r)
    seen = set()
    report = Counter()
    with (
        open(out / "candidates.jsonl", "w") as good,
        open(out / "rejections.jsonl", "w") as bad,
    ):
        for op, side in itertools.product(OPS, "DA"):
            other = "A:1" if side == "D" else "D:13"
            z, h, _ = bank[other]
            for pid, (m, p, r) in bank.items():
                if report[side + "_" + op] >= limit:
                    break
                if (
                    pid[0] != side
                    or r["hold"]
                    or "/" in r["smiles"]
                    or "\\" in r["smiles"]
                ):
                    continue
                for y, q, meta in proposals(m, p, idx[pid], op, partners):
                    params = dict(op=op, parent=pid, fixed=other, action=meta)
                    try:
                        diff = verify_edit(mapped(m), p + 1, y, q, op, meta)
                        ykey = key(y, maps(y)[q])
                        if ykey == r["port_key"]:
                            raise ValueError("equivalent port or no change")

                        def product(x, k):
                            if side == "D":
                                return assemble(x, k, mapped(z), h + 1)
                            return assemble(mapped(z), h + 1, x, k)

                        old = product(mapped(m), p + 1)
                        new = product(y, q)
                        code = key(new)
                        if code == key(old) or code in seen:
                            raise ValueError("duplicate or unchanged product")
                    except ValueError as err:
                        dump(bad, **params, reason=str(err))
                        report["rejected"] += 1
                        continue
                    seen.add(code)
                    report[side + "_" + op] += 1
                    report["known_anchored_side"] += int(ykey in known)
                    dump(
                        good,
                        **params,
                        id=uid(code),
                        before=key(old),
                        after=code,
                        edited_side=sm(y),
                        mapped_product=sm(new),
                        old_map=p + 1,
                        new_map=q,
                        atom_change=diff,
                        side_seen_in_V3=ykey in known,
                        archive_overlap="UNKNOWN",
                        evidence="GRAPH_ONLY",
                        template=None,
                        route=None,
                        score=None,
                    )
                    break
    return dict(report, total=len(seen))
