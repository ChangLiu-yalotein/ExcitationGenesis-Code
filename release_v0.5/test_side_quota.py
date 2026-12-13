import unittest
from collections import Counter


def fill_sides(supply, per_side):
    """supply maps (edit, side) to the number of legal products."""
    taken = Counter()
    for key, available in supply.items():
        taken[key] = min(per_side, available)
    return taken


class SideQuotaTest(unittest.TestCase):
    def test_donor_cannot_consume_the_acceptor_budget(self):
        taken = fill_sides({("add", "D"): 100, ("add", "A"): 3}, per_side=10)
        self.assertEqual(taken[("add", "D")], 10)
        self.assertEqual(taken[("add", "A")], 3)
        self.assertEqual(sum(taken.values()), 13)


if __name__ == "__main__":
    unittest.main()
