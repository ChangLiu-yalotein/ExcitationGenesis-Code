from .chem import *


def build(out):
    rows, report = audit(out)
    rejects, counts, envgroups, pairs = (
        Counter(),
        Counter(),
        defaultdict(list),
        defaultdict(list),
    )
    coverage = defaultdict(set)
    uniq = defaultdict(set)
    with (
        open(out / "parents.jsonl", "w") as parents,
        open(out / "fragments.jsonl", "w") as registry,
        open(out / "roundtrip.jsonl", "w") as rt,
        open(out / "cut_decisions.jsonl", "w") as decisions,
    ):
        for pid, m, p, r in rows:
            ref = sm(mapped(m))
            dump(parents, id=pid, mapped=ref, **r)
            n = 0
            for k, hit, why in cuts(m, p):
                cid = pid + ":" + str(k)
                if why:
                    rejects.update(why)
                    dump(decisions, id=cid, native=hit, blocked=why)
                    continue
                core, group = split(m, p, k)
                size = group.GetNumHeavyAtoms()
                if size <= 12 and size * 2 <= m.GetNumHeavyAtoms():
                    hit.extend(["MMP:single", "CReM:r2"])
                if not hit:
                    rejects["no_rule"] += 1
                    dump(decisions, id=cid, native=[], blocked=["no_rule"])
                    continue
                s, t = sm(core), sm(group)
                rebuilt = reconstruct(s, t)
                ok = (
                    sm(rebuilt) == ref
                    and key(rebuilt, maps(rebuilt)[p + 1]) == r["port_key"]
                )
                dump(
                    rt,
                    id=cid,
                    exact=ok,
                    reference=uid(ref),
                    restored=uid(sm(rebuilt)),
                    assembly_map=p + 1,
                )
                if not ok:
                    raise ValueError(cid + " reconstruction failed")
                n += 1
                names = sorted({a.split(":")[0] for a in hit})
                ctx = None
                if "MMP" in names:
                    ctx, side = get_canon_context_core(
                        wildcard(core), wildcard(group), 2, keep_stereo=True
                    )
                    if not ctx or not side:
                        raise ValueError("no context " + cid)
                    if not r["hold"]:
                        pairs[pid[0], wildcard(core, p + 1)].append(
                            (cid, r["port_key"], wildcard(group))
                        )
                        envgroups[pid[0], ctx].append((cid, side))
                for method in names:
                    counts[method] += 1
                    coverage[method].add(pid)
                    uniq[method].add(wildcard(group))
                for role, f, g in [
                    ("anchor_core", core, group),
                    ("branch", group, core),
                ]:
                    own, peer = endpoint(f), endpoint(g)
                    allow = ["restore_exact"]
                    if (
                        not r["hold"]
                        and "CReM" in names
                        and kind(own) == kind(peer) == "ar_C_0"
                    ):
                        allow.append("same_side_r2_arC")
                    dump(
                        registry,
                        id=cid + ":" + role,
                        parent=pid,
                        cut=cid,
                        mapped=sm(f),
                        fragment_key=uid(wildcard(f, p + 1)),
                        role=role,
                        methods=hit,
                        context_r2=ctx,
                        assembly_map=p + 1 if f is core else None,
                        edit=dict(
                            dummy=9000,
                            atom=own.GetAtomMapNum(),
                            type=kind(own),
                            partner=peer.GetAtomMapNum(),
                            expected=kind(peer),
                            bond="SINGLE",
                        ),
                        compatibility=allow,
                        integrity="mapped_roundtrip_pass",
                        hold=r["hold"],
                    )
            if not n:
                dump(
                    registry,
                    id=pid + ":whole",
                    parent=pid,
                    role="whole",
                    mapped=ref,
                    methods=[],
                    fragment_key=uid(r["port_key"]),
                    assembly_map=p + 1,
                    edit=None,
                    hold=r["hold"],
                    compatibility=["restore_exact"],
                    integrity="uncut",
                )
                dump(rt, id=pid + ":whole", exact=sm(C.MolFromSmiles(ref)) == ref)
                counts["whole"] += 1
    seen = set()
    with open(out / "mmp.jsonl", "w") as f:
        for (lib, core), items in sorted(pairs.items()):
            for (a, ka, x), (b, kb, y) in itertools.combinations(items, 2):
                if ka == kb or x == y:
                    continue
                pair = tuple(sorted((ka, kb)))
                if pair in seen:
                    continue
                seen.add(pair)
                dump(
                    f,
                    id=uid("|".join(pair)),
                    side=lib,
                    before_cut=a,
                    after_cut=b,
                    common_core=core,
                    removed=x,
                    added=y,
                    partner=None,
                    delta=None,
                    status="STRUCTURE_ONLY",
                )
    with open(out / "crem.jsonl", "w") as f:
        for (lib, ctx), items in sorted(envgroups.items()):
            if len({x[1] for x in items}) >= 2:
                counts["mutable_contexts"] += 1
                dump(f, side=lib, context=ctx, branches=items)
    report.update(
        methods={
            k: dict(cuts=counts[k], parents=len(coverage[k]), branch_types=len(uniq[k]))
            for k in coverage
        },
        whole=counts["whole"],
        cut_veto_counts=rejects,
        mmp_unique=len(seen),
        mutable_contexts=counts["mutable_contexts"],
    )
    write(out / "summary.json", report)
    return report
