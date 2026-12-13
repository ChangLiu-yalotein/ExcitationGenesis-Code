"""Single-junction graph GA, implicit Cartesian pool and fixed-cap comparator."""

import random
from typing import Protocol
from .edits import *
from .oracle import Budget


class Policy(Protocol):
    def propose(self, history, space, rng) -> tuple[int, int]: ...
    def observe(self, indices, output, cost) -> None: ...


EXTENSIONS = {"PPO": None, "NSGA-II": None, "GFlowNet": None}


def pool(out):
    space = {"D": [], "A": []}
    for r in records(out / "candidates.jsonl"):
        space[r["parent"][0]].append(
            (C.MolFromSmiles(r["edited_side"]), r["new_map"], r["id"])
        )
    return tuple(space.values())


def run(space, method, budget, fitness, seed=531, cap=32, policy=None):
    d, a = space
    rng = random.Random(seed)
    order = itertools.product(range(len(d)), range(len(a)))
    pop = []
    log = []
    seen = set()
    if method in EXTENSIONS and policy is None:
        raise NotImplementedError(method)

    def draw():
        return rng.randrange(len(d)), rng.randrange(len(a))

    def tournament():
        return max(rng.sample(pop, min(3, len(pop))))[1]

    for _ in range(100 * cap):
        if len(seen) >= cap:
            break
        if method == "enumerate":
            ij = next(order, None)
            if ij is None:
                break
        elif method == "random":
            ij = draw()
        elif method == "graph_ga":
            if len(pop) < 8:
                ij = draw()
            else:
                # Cross at the D/A edge, then mutate by replacing a port-compatible component.
                i, j = tournament()[0], tournament()[1]
                if rng.random() < 0.6:
                    if rng.random() < 0.5:
                        i = draw()[0]
                    else:
                        j = draw()[1]
                ij = (i, j)
        elif method in EXTENSIONS:
            ij = policy.propose(tuple(log), space, rng)
        else:
            raise ValueError(method)
        i, j = ij
        if not (0 <= i < len(d) and 0 <= j < len(a)):
            raise ValueError("invalid action")
        x = assemble(*d[i][:2], *a[j][:2])
        s = key(x)
        if s in seen:
            continue
        seen.add(s)
        value = budget.query("test", s, lambda: fitness(s))
        log.append((ij, s, value))
        if method in EXTENSIONS:
            policy.observe(ij, value, 1)
        if method == "graph_ga":
            pop.append((value, ij))
            pop = sorted(pop, reverse=True)[:12]
    return log


def smoke(out):
    space = pool(out)
    info = {}
    for alg in ["enumerate", "random", "graph_ga"]:
        b = Budget({"test": 32})
        log = run(space, alg, b, lambda s: int(uid(s), 16))
        if len(log) != 32:
            raise ValueError("not enough unique graphs")
        info[alg] = dict(charged=b.calls["test"], ids=[uid(x[1]) for x in log])
    write(
        out / "test_only.json",
        dict(
            mode="TEST_ONLY_HASH_NO_PROPERTIES",
            pool=list(map(len, space)),
            algorithms=info,
        ),
    )
