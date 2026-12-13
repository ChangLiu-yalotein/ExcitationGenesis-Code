"""All atom numbers in exported graphs are map numbers, not RDKit array indices."""

import csv, itertools, json, gzip, hashlib
from pathlib import Path
from collections import Counter, defaultdict
from rdkit import Chem as C
from rdkit.Chem import BRICS, Recap
from crem.mol_context import get_canon_context_core
from .v531 import parent_and_port, audit_fragment_smiles

ROOT = Path(__file__).resolve().parents[1]
IN = ROOT / "inputs"


def write(file, data):
    file.write_text(
        json.dumps(data, indent=2, ensure_ascii=False, sort_keys=True) + "\n",
        encoding="utf8",
    )


def dump(f, **kw):
    print(json.dumps(kw, ensure_ascii=False, separators=(",", ":")), file=f)


def sm(m):
    return C.MolToSmiles(m, isomericSmiles=True)


def uid(s):
    return hashlib.sha256(s.encode()).hexdigest()[:24]


def maps(m):
    d = {a.GetAtomMapNum(): a.GetIdx() for a in m.GetAtoms()}
    if len(d) != m.GetNumAtoms() or 0 in d:
        raise ValueError("nonbijective atom map")
    return d


def mapped(m, start=1):
    x = C.Mol(m)
    for i, a in enumerate(x.GetAtoms(), start):
        a.SetAtomMapNum(i)
    return x


def key(m, p=None):
    x = C.Mol(m)
    for a in x.GetAtoms():
        a.SetAtomMapNum(int(a.GetIdx() == p))
    C.AssignStereochemistry(x, cleanIt=True, force=True)
    return sm(x)


def load_parents():
    with open(IN / "fragment_audit.csv", encoding="utf-8-sig") as f:
        ref = {(r["library"], int(r["line"])): r for r in csv.DictReader(f)}
    for lib in ("donor", "acceptor"):
        for n, raw in enumerate(
            (IN / (lib + ".txt")).read_text(encoding="utf-8-sig").splitlines(), 1
        ):
            s = raw.strip()
            m, p = parent_and_port(s)
            r = audit_fragment_smiles(s)
            old = ref[lib, n]
            if (s, p, sm(m)) != (
                old["smiles"],
                int(old["anchor_idx"]),
                old["canonical_smiles"],
            ):
                raise ValueError("frozen assembly mismatch " + lib + str(n))
            flags = [
                k
                for k in (
                    "metal_flag",
                    "rdkit_radical_flag",
                    "net_charge",
                    "formal_charge_sites",
                    "extended_elements",
                    "disconnected",
                )
                if r[k]
            ]
            if not r["anchor_original_h"]:
                flags.append("no_anchor_H")
            yield (
                lib[0].upper() + ":" + str(n),
                m,
                p,
                r | dict(hold=flags, port_key=key(m, p), assembly_map=p + 1),
            )


# Project RDKit RECAP reactant patterns onto individual parent bonds, retaining linker atoms.
RECAP_EDGES = [
    [(0, 1), (1, 3)],
    [(0, 2)],
    [(0, 2)],
    [(0, 1), (0, 2)],
    [(0, 1)],
    [(0, 1), (1, 2)],
    [(0, 1)],
    [(0, 1)],
    [(2, 3)],
    [(0, 1)],
    [(0, 1)],
    [(0, 1)],
]
MOTIFS = [
    "[N+](=O)[O-]",
    "[C]#[N]",
    "[C](=O)[N,O,S]",
    "[S](=O)(=O)[N,O,C,c]",
    "[N]=[N]",
    "[C,c]=[C]([C]#N)[C]#N",
    "[CX3](=[O,S])[NX3][CX3](=[O,S])",
    "[CX3](=[O,S])[CX3](=[O,S])",
    "[N]=[C]=[N]",
    "[C]#[C]",
]
PATTERNS = [C.MolFromSmarts(s) for s in MOTIFS]
CHAIN = C.MolFromSmarts("[C;X4;!R]~[C;X4;!R]~[C;X4;!R]~[C;X4;!R]")


def protected(m):
    forbidden = set()
    for q in PATTERNS:
        for match in m.GetSubstructMatches(q):
            forbidden.update(match)
    # Keep the entire connected aliphatic tail and protect its attachment bond.
    todo = [i for match in m.GetSubstructMatches(CHAIN) for i in match]
    chain = set()
    while todo:
        i = todo.pop()
        if i in chain:
            continue
        chain.add(i)
        todo.extend(
            a.GetIdx()
            for a in m.GetAtomWithIdx(i).GetNeighbors()
            if not a.IsInRing()
            and a.GetSymbol() in ["C", "O", "S", "N"]
            and a.GetHybridization() == C.HybridizationType.SP3
        )
    return forbidden, chain


def cuts(m, p):
    tags = defaultdict(list)
    for (a, b), labs in BRICS.FindBRICSBonds(m):
        tags[m.GetBondBetweenAtoms(a, b).GetIdx()].append("BRICS:" + ",".join(labs))
    for j, rx in enumerate(Recap.reactions):
        for match in m.GetSubstructMatches(rx.GetReactantTemplate(0)):
            for a, b in RECAP_EDGES[j]:
                tags[m.GetBondBetweenAtoms(match[a], match[b]).GetIdx()].append(
                    "RECAP:" + str(j)
                )
    fg, tail = protected(m)
    for b in m.GetBonds():
        a, c = b.GetBeginAtom(), b.GetEndAtom()
        u, v = a.GetIdx(), c.GetIdx()
        k = b.GetIdx()
        reasons = []
        if b.IsInRing():
            continue
        if b.GetBondType() != C.BondType.SINGLE:
            reasons.append("nonsingle")
        if p in (u, v):
            reasons.append("anchor")
        if u in fg and v in fg:
            reasons.append("motif")
        if tail.intersection([u, v]):
            reasons.append("tail")
        if b.GetBondDir() != C.BondDir.NONE or any(
            t.GetStereo() != C.BondStereo.STEREONONE
            for x in (a, c)
            for t in x.GetBonds()
        ):
            reasons.append("stereo")
        hit = tags[k]
        if a.GetIsAromatic() and c.GetIsAromatic() and b.GetIsConjugated():
            hit.append("PI:aromatic_single")
        yield k, sorted(set(hit)), reasons


def split(m, p, k):
    model = mapped(m)
    pieces = C.FragmentOnBonds(model, [k], dummyLabels=[(0, 0)])
    for a in pieces.GetAtoms():
        if not a.GetAtomicNum():
            a.SetAtomMapNum(9000)
    fs = C.GetMolFrags(pieces, asMols=True)
    if len(fs) != 2:
        raise ValueError("cut is not binary")
    return sorted(fs, key=lambda x: p + 1 not in maps(x))


def reconstruct(s, t):
    x, y = C.MolFromSmiles(s), C.MolFromSmiles(t)
    if maps(x).keys() & maps(y).keys() != {9000}:
        raise ValueError("ports")
    for z in (x, y):
        a = z.GetAtomWithIdx(maps(z)[9000])
        if a.GetAtomicNum() or a.GetDegree() != 1:
            raise ValueError("invalid edit end")
    out = C.molzip(x, y)
    C.SanitizeMol(out)
    C.AssignStereochemistry(out, cleanIt=True, force=True)
    maps(out)
    return out


def wildcard(m, anchor=None):
    x = C.Mol(m)
    for a in x.GetAtoms():
        a.SetAtomMapNum(
            1 if not a.GetAtomicNum() else 2 if a.GetAtomMapNum() == anchor else 0
        )
    C.AssignStereochemistry(x, cleanIt=True, force=True)
    return sm(x)


def endpoint(f):
    return f.GetAtomWithIdx(maps(f)[9000]).GetNeighbors()[0]


def kind(a):
    return (
        ("ar" if a.GetIsAromatic() else str(a.GetHybridization()))
        + "_"
        + a.GetSymbol()
        + "_"
        + str(a.GetFormalCharge())
    )


def stats_inventory():
    stat = Counter()
    ids = set()
    with gzip.open(IN / "inventory.csv.gz", "rt", encoding="utf-8-sig") as inp:
        for r in csv.DictReader(inp):
            ids.add(r["molecule_id"])
            stat[r["cohort"]] += 1
            stat[r["core_status"]] += 1
            stat["strict_certified"] += int(r["strict_scientific_certified"])
    return dict(stat, unique_ids=len(ids))


def audit(out):
    rows = list(load_parents())
    metrics = {}
    for side in "DA":
        rr = [r for name, _, _, r in rows if name[0] == side]
        metrics[side] = dict(
            n=len(rr),
            graphs=len({r["canonical_smiles"] for r in rr}),
            anchored=len({r["port_key"] for r in rr}),
            hold=sum(bool(r["hold"]) for r in rr),
            flags=Counter(v for r in rr for v in r["hold"]),
            charge_separated=sum(r["charge_separated"] for r in rr),
        )
    metrics["inventory"] = stats_inventory()
    return rows, metrics
