"""Offline boundary, no checkpoint or network access. Optional student service is injected."""

from collections import Counter
from math import isfinite
import json, hashlib, re
from typing import Protocol
from .chem import C, IN, sm, key, uid

SCALARS = {"E1_eV", "sum_f123", "J_eh_eV", "HOMO_eV", "LUMO_eV"}
LATENTS = {"shell", "ov", "K", "Q", "frontier", "response"}
GATE = IN / "PRODUCTION_GATE_V531.json"


class Student(Protocol):
    def __call__(self, *, smiles: str, tier: str, xyz_A: tuple | None) -> dict: ...


def number(x):
    return type(x) in (int, float) and isfinite(x)


def digest(x):
    return hashlib.sha256(
        json.dumps(x, sort_keys=True, allow_nan=False).encode()
    ).hexdigest()


def validate_output(res):
    if set(res) != {"scalars", "std", "student_features"}:
        raise ValueError("invalid channels")
    v, s, f = res["scalars"], res["std"], res["student_features"]
    if not v or not set(v) <= SCALARS or set(s) != set(v):
        raise ValueError("target mismatch")
    if not all(number(x) for x in v.values()) or not all(
        number(x) and x >= 0 for x in s.values()
    ):
        raise ValueError("uncertainty")
    if not set(f) <= LATENTS or any(
        not isinstance(vec, (list, tuple)) or not vec or not all(map(number, vec))
        for vec in f.values()
    ):
        raise ValueError("only pooled, student-predicted features")


class Budget:
    def __init__(self, limits):
        if not all(type(v) == int and v >= 0 for v in limits.values()):
            raise ValueError("limits")
        self.limits = dict(limits)
        self.calls = Counter()
        self.cache = {}
        self.events = []

    def query(self, tier, k, fn):
        if (tier, k) in self.cache:
            self.events.append((tier, k, "hit"))
            return self.cache[tier, k]
        if self.calls[tier] >= self.limits.get(tier, 0):
            raise RuntimeError("budget exhausted")
        self.calls[tier] += 1
        try:
            result = fn()
        except Exception:
            self.events.append((tier, k, "failed"))
            raise
        self.events.append((tier, k, "new"))
        self.cache[tier, k] = result
        return result


class QuantumOracleAdapter:
    def __init__(self, model: Student, budget, *, test_only=True, certificate=None):
        gate = json.loads(GATE.read_text())
        self.mode = "TEST_ONLY" if test_only else "STUDENT"
        self.model, self.budget = model, budget
        self.identity = "fixture"
        if not test_only:
            if (
                not gate.get("production_approved")
                or not certificate
                or certificate != gate.get("student_certificate_sha256")
            ):
                raise PermissionError(
                    "Production Gate closed or certificate not approved"
                )
            self.identity = certificate

    def predict(self, smiles, *, tier="SMILES", xyz_A=None):
        m = C.MolFromSmiles(smiles)
        if (
            m is None
            or len(C.GetMolFrags(m)) != 1
            or any(not a.GetAtomicNum() or a.GetAtomMapNum() for a in m.GetAtoms())
        ):
            raise ValueError("use one unmarked product")
        if tier not in ("SMILES", "RDKit", "PM6") or (tier == "SMILES") != (
            xyz_A is None
        ):
            raise ValueError("input tier")
        if xyz_A is not None:
            if len(xyz_A) != m.GetNumAtoms() or any(
                len(row) != 3 or not all(map(number, row)) for row in xyz_A
            ):
                raise ValueError("coordinates must follow input atom order")
            xyz_A = tuple(tuple(row) for row in xyz_A)
        else:
            smiles = sm(m)
        k = digest([self.identity, self.mode, tier, smiles, xyz_A])

        def run():
            ans = self.model(smiles=smiles, tier=tier, xyz_A=xyz_A)
            validate_output(ans)
            return dict(**ans, mode=self.mode, query_id=k)

        return self.budget.query(tier, k, run)


def record_return(r):
    required = {
        "product_smiles",
        "product_id",
        "fidelity",
        "protocol",
        "state",
        "source_sha256",
        "split",
        "values",
        "alignment",
        "status",
    }
    if (
        set(r) != required
        or r["status"] != "VERIFIED"
        or r["fidelity"] not in ["DFT", "TDDFT", "PM6"]
    ):
        raise ValueError("unverified return")
    m = C.MolFromSmiles(r["product_smiles"])
    if (
        m is None
        or uid(key(m)) != r["product_id"]
        or not re.fullmatch("[a-f0-9]{64}", r["source_sha256"])
    ):
        raise ValueError("identity")
    if not all(r[k] for k in ("protocol", "state", "alignment")) or r["split"] not in (
        "train",
        "valid",
        "test",
    ):
        raise ValueError("lineage")
    if (
        not r["values"]
        or not set(r["values"]) <= SCALARS
        or not all(map(number, r["values"].values()))
    ):
        raise ValueError("unknown property")
    return r


def make_pair(left, right, *, edit_id, partner_id, common_core):
    for x in (left, right):
        record_return(x)
    if (
        not all([edit_id, partner_id, common_core])
        or left["product_id"] == right["product_id"]
    ):
        raise ValueError("pair keys")
    for k in ("split", "alignment", "state", "protocol", "fidelity"):
        if left[k] != right[k]:
            raise ValueError("inconsistent " + k)
    diff = {
        k: right["values"][k] - v
        for k, v in left["values"].items()
        if k in right["values"]
    }
    if not diff:
        raise ValueError("no common target")
    return dict(
        left=left,
        right=right,
        delta=diff,
        edit_id=edit_id,
        partner_id=partner_id,
        common_core=common_core,
    )
