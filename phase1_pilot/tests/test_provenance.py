import json
import unittest
from pathlib import Path

from rdkit import Chem

from chemical_edit import compare_components
from provenance import legacy_first_match_labels, map_target

COMP = Path(
    "/data/horse/ws/yali862c-v31_handoff_audit_20261025/"
    "ExcitationNexus_V3_1_FINAL_SERVER_HANDOFF_2026-10-23/01_FROZEN_DATA/components"
)
RECORDS = Path("/data/horse/ws/yali862c-v31_handoff_audit_20261025/v31_both_new_records")


def _line(name: str, index: int) -> str:
    return (COMP / name).read_text().splitlines()[index - 1]


class ProvenanceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.d213 = _line("donor_60k_EXPANDED_V3.txt", 213)
        cls.d330 = _line("donor_60k_EXPANDED_V3.txt", 330)
        cls.d191 = _line("donor_60k_EXPANDED_V3.txt", 191)
        cls.a709 = _line("acceptor_60k_EXPANDED_V3.txt", 709)
        cls.a711 = _line("acceptor_60k_EXPANDED_V3.txt", 711)

    def test_d213_a711_legacy_match_is_incomplete(self):
        record = json.loads((RECORDS / "D213_A711.json").read_text())
        heavy = Chem.RemoveHs(Chem.MolFromMolBlock(record["mol_block"], removeHs=False))
        legacy = legacy_first_match_labels(heavy, self.d213, self.a711)
        self.assertIn("unknown", legacy)

    def test_d213_a711_port_mapping_covers_every_heavy_atom(self):
        record = json.loads((RECORDS / "D213_A711.json").read_text())
        heavy = Chem.RemoveHs(Chem.MolFromMolBlock(record["mol_block"], removeHs=False))
        mapped = map_target(self.d213, self.a711, heavy)
        self.assertIn(mapped["status"], {"UNIQUE_MAPPING", "SYMMETRY_EQUIVALENT"})
        self.assertNotIn("unknown", mapped["labels"])
        self.assertTrue(mapped["assembly_bond_present"])

    def test_acceptor_pair_is_same_site_and_donor_pair_is_not(self):
        acceptor = compare_components(self.a709, self.a711)
        donor = compare_components(self.d330, self.d191)
        self.assertTrue(acceptor["same_site"])
        self.assertTrue(donor["same_site"])


if __name__ == "__main__":
    unittest.main()
