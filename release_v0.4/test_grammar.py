import unittest

from rdkit import Chem

from grammar_v04 import alkyl_chains, propose_ring_chalcogen, propose_sidechains


class GrammarTest(unittest.TestCase):
    def test_shorten_and_lengthen_keep_the_ring(self):
        mol = Chem.MolFromSmiles("c1ccc(CCCC)cc1")
        port = next(atom.GetIdx() for atom in mol.GetAtoms() if atom.GetTotalNumHs() == 1)
        edits = list(propose_sidechains(mol, port))
        modes = {meta["mode"] for _mol, meta in edits}
        self.assertIn("shorten", modes)
        self.assertIn("lengthen", modes)
        for edited, meta in edits:
            Chem.SanitizeMol(edited)
            self.assertEqual(len(Chem.GetMolFrags(edited)), 1)
            if meta["mode"] == "shorten":
                self.assertEqual(edited.GetNumHeavyAtoms(), mol.GetNumHeavyAtoms() - 1)

    def test_no_chain_on_bare_benzene(self):
        mol = Chem.MolFromSmiles("c1ccccc1")
        self.assertEqual(alkyl_chains(mol, 0), [])
        self.assertEqual(list(propose_sidechains(mol, 0)), [])

    def test_port_is_not_part_of_the_chain(self):
        mol = Chem.MolFromSmiles("c1ccc(CCCC)cc1")
        port = next(atom.GetIdx() for atom in mol.GetAtoms() if atom.GetSymbol() == "C" and not atom.GetIsAromatic())
        self.assertTrue(all(port not in chain for chain, _port_map in alkyl_chains(mol, port)))

    def test_furan_oxygen_becomes_sulfur_and_port_oxygen_does_not(self):
        furan = Chem.MolFromSmiles("c1ccoc1")
        oxygen = next(atom.GetIdx() for atom in furan.GetAtoms() if atom.GetSymbol() == "O")
        edits = list(propose_ring_chalcogen(furan, 0))
        self.assertEqual(len(edits), 1)
        edited, meta = edits[0]
        Chem.SanitizeMol(edited)
        self.assertEqual(meta["mode"], "O_to_S")
        self.assertEqual(sum(atom.GetSymbol() == "S" for atom in edited.GetAtoms()), 1)
        blocked = list(propose_ring_chalcogen(furan, oxygen))
        self.assertEqual(blocked, [])


if __name__ == "__main__":
    unittest.main()
