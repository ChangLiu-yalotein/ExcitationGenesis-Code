"""Invented fixture numbers and small molecules. No research labels."""

from eg.contrast import analyse
from eg.chem import uid
import unittest


def fixture():
    panel = []
    rows = []
    for s, cell, y in zip(
        ["C", "CC", "CCC", "CCCC"], ["00", "01", "10", "11"], [1, 2, 3, 1]
    ):
        panel.append(dict(product_id=uid(s), cell=cell, panel="test"))
        rows.append(
            dict(
                product_id=uid(s),
                product_smiles=s,
                values={"E1_eV": y},
                fidelity="TDDFT",
                state="fixture",
                alignment="fixture",
                split="test",
                protocol="fixture",
                status="VERIFIED",
                source_sha256="a" * 64,
            )
        )
    return rows, panel


class Contrast(unittest.TestCase):
    def test_interaction(self):
        r = analyse(*fixture())["test"]["E1_eV"]
        self.assertEqual(r["interaction"], -3)
        self.assertTrue(r["opposite_sign_raw"])

    def test_missing(self):
        rows, panel = fixture()
        with self.assertRaises(ValueError):
            analyse(rows[:-1], panel)

    def test_mismatched(self):
        rows, panel = fixture()
        rows[2]["protocol"] = "different"
        with self.assertRaises(ValueError):
            analyse(rows, panel)
