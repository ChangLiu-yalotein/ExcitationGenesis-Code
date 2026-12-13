import unittest as u
import tempfile
import jsonschema
from eg.edits import *
from eg.v531 import assemble_monomer
from eg.oracle import *
from eg.link import crosswalk
from eg.search import run, pool
from run import check_frozen, sha

R = ROOT / "results"


def lines(name):
    return records(R / (name + ".jsonl"))


def fixture(**kw):
    return {
        "scalars": {"E1_eV": 1.0},
        "std": {"E1_eV": 0.1},
        "student_features": {"ov": [0.0]},
    }


class Release(u.TestCase):
    def test_hashes(self):
        check_frozen()
        for f, h in json.loads((R / "manifest.json").read_text())["hashes"].items():
            self.assertEqual(sha(R / f), h)

    def test_branch_and_ring(self):
        for s, i in [
            ("N([A])C", 0),
            ("CC(Cl)[A]C", 1),
            ("c1ccccc[A]1", 5),
            ("c[A]1ccccc1", 0),
        ]:
            self.assertEqual(parent_and_port(s)[1], i)

    def test_bad_port(self):
        for s in ("CC", "C[A]C[A]", "[A]CC"):
            with self.assertRaises(ValueError):
                parent_and_port(s)

    def test_anchor_is_identity(self):
        m = C.MolFromSmiles("Cc1ccccc1")
        self.assertNotEqual(key(m, 2), key(m, 4))
        self.assertEqual(key(m, 2), key(m, 6))

    def test_agreement(self):
        rows = {r["id"]: r for r in lines("parents")}
        for i, j in [(1, 1), (13, 28), (23, 16), (52, 20)]:
            d, a = rows["D:" + str(i)]["smiles"], rows["A:" + str(j)]["smiles"]
            x, p = parent_and_port(d)
            y, q = parent_and_port(a)
            self.assertEqual(
                key(assemble(mapped(x), p + 1, mapped(y), q + 1)),
                sm(assemble_monomer(d, a)[0]),
            )

    def test_locked(self):
        m, p = parent_and_port("c1cc[A]ccc1-c1ccccc1CCCCCC")
        for k, _, why in cuts(m, p):
            b = m.GetBondWithIdx(k)
            self.assertFalse(b.IsInRing())
            if b.GetEndAtomIdx() >= 12:
                self.assertIn("tail", why)

    def test_stereo_161(self):
        m, p = parent_and_port((IN / "donor.txt").read_text().splitlines()[160])
        a, b = split(m, p, 26)
        x = reconstruct(sm(a), sm(b))
        self.assertEqual(key(x, maps(x)[p + 1]), key(m, p))
        self.assertEqual(sm(x), sm(mapped(m)))

    def test_wrong_dummy(self):
        with self.assertRaises(ValueError):
            reconstruct("[CH3:1][*:9000]", "[F:2][*:9001]")

    def test_all_fragments(self):
        parents = {r["id"]: r for r in lines("parents")}
        core = {}
        for r in lines("fragments"):
            if r["role"] == "whole":
                self.assertEqual(r["mapped"], parents[r["parent"]]["mapped"])
            elif r["role"] == "anchor_core":
                core[r["cut"]] = r
            else:
                a = core.pop(r["cut"])
                self.assertEqual(a["edit"]["atom"], r["edit"]["partner"])
                self.assertEqual(a["edit"]["partner"], r["edit"]["atom"])
                self.assertEqual(
                    sm(reconstruct(a["mapped"], r["mapped"])),
                    parents[r["parent"]]["mapped"],
                )
        self.assertFalse(core)

    def test_no_held(self):
        hold = {r["id"] for r in lines("parents") if r["hold"]}
        self.assertEqual(len(hold), 47)
        for r in lines("candidates"):
            self.assertNotIn(r["parent"], hold)
            self.assertNotIn(r["fixed"], hold)

    def test_products(self):
        seen = set()
        for r in lines("candidates"):
            n = clean(C.MolFromSmiles(r["mapped_product"]))
            self.assertEqual(key(n), r["after"])
            self.assertNotEqual(key(n), r["before"])
            self.assertIsNone(r["score"])
            self.assertEqual(r["evidence"], "GRAPH_ONLY")
            seen.add(key(n))
        self.assertEqual(len(seen), 288)

    def test_counts(self):
        self.assertEqual(
            Counter(r["op"] for r in lines("candidates")), {k: 48 for k in OPS}
        )

    def test_mmp(self):
        schema = json.loads((ROOT / "contracts/mmp.schema.json").read_text())
        for r in lines("mmp"):
            jsonschema.validate(r, schema)
            self.assertNotEqual(r["added"], r["removed"])

    def test_pilot(self):
        with open(R / "pilot12.csv", encoding="utf-8-sig") as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(set(x["product_id"] for x in rows)), 12)
        self.assertEqual(
            Counter(r["cell"] for r in rows), {i: 3 for i in ["00", "01", "10", "11"]}
        )
        self.assertFalse(any(x["E1_eV"] for x in rows))

    def test_ledger(self):
        b = Budget({"test": 1})
        for _ in range(2):
            self.assertEqual(b.query("test", "A", lambda: 5), 5)
        with self.assertRaises(RuntimeError):
            b.query("test", "B", lambda: 6)

    def test_error_charged(self):
        b = Budget({"test": 1})
        with self.assertRaises(ZeroDivisionError):
            b.query("test", "x", lambda: 1 / 0)
        self.assertEqual(b.calls["test"], 1)

    def test_gate(self):
        with self.assertRaises(PermissionError):
            QuantumOracleAdapter(fixture, Budget({}), test_only=False)

    def test_student(self):
        b = Budget({"SMILES": 1, "RDKit": 1})
        o = QuantumOracleAdapter(fixture, b)
        self.assertEqual(o.predict("CC")["mode"], "TEST_ONLY")
        self.assertEqual(
            o.predict("CC", tier="RDKit", xyz_A=[[0, 0, 0], [1, 0, 0]])["mode"],
            "TEST_ONLY",
        )
        with self.assertRaises(ValueError):
            o.predict("CC", tier="PM6", xyz_A=[[0, 0, 0]])
        with self.assertRaises(ValueError):
            o.predict("CC", tier="DFT")
        with self.assertRaises(TypeError):
            o.predict("CC", true_wave=[])

    def test_channels(self):
        with self.assertRaises(ValueError):
            validate_output(fixture() | {"student_features": {"raw_MO": [1]}})
        with self.assertRaises(ValueError):
            validate_output(fixture() | {"std": {"E1_eV": -1}})

    def test_return(self):
        left = dict(
            product_smiles="C",
            product_id=uid("C"),
            fidelity="TDDFT",
            protocol="fixture",
            alignment="fixture",
            state="S1",
            split="train",
            source_sha256="a" * 64,
            status="VERIFIED",
            values={"E1_eV": 1},
        )
        right = left | dict(
            product_id=uid("CF"), product_smiles="CF", values={"E1_eV": 2}
        )

        def pair(a, b):
            return make_pair(
                a, b, edit_id="fixture", partner_id="fixture", common_core="fixture"
            )

        self.assertEqual(pair(left, right)["delta"]["E1_eV"], 1)
        jsonschema.validate(
            pair(left, right),
            json.loads((ROOT / "contracts/qerm.schema.json").read_text()),
        )
        for change in [
            dict(split="test"),
            dict(protocol="other"),
            dict(state="S2"),
            dict(values={"raw_MO": 0}),
            dict(product_id="bad"),
        ]:
            with self.assertRaises(ValueError):
                pair(left, right | change)

    def test_hold_crosswalk(self):
        with tempfile.TemporaryDirectory() as tmp:
            f = Path(tmp) / "fixture.csv"
            f.write_text(
                "molecule_id,archived_product_smiles,mapping_status\nD1_A1,C,UNVERIFIED\n"
            )
            with self.assertRaises(ValueError):
                crosswalk(f, sha(f))
            with self.assertRaises(ValueError):
                crosswalk(f, "changed")

    def test_search(self):
        s = pool(R)
        for method in ("graph_ga", "random", "enumerate"):
            log = run(s, method, Budget({"test": 32}), lambda m: int(uid(m), 16))
            self.assertEqual(
                [uid(t[1]) for t in log],
                json.loads((R / "test_only.json").read_text())["algorithms"][method][
                    "ids"
                ],
            )
        with self.assertRaises(NotImplementedError):
            run(s, "PPO", Budget({}), None)
