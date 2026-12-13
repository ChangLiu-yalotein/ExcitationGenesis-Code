import unittest
from collections import Counter


def fill(streams, quotas):
    produced = Counter()
    for name, quota in quotas.items():
        produced[name] = min(quota, len(streams.get(name, [])))
    return produced


class QuotaTest(unittest.TestCase):
    def test_short_class_is_not_backfilled_by_add(self):
        produced = fill({"add": list(range(100)), "bridge": [1, 2, 3]}, {"add": 10, "bridge": 10})
        self.assertEqual(produced["add"], 10)
        self.assertEqual(produced["bridge"], 3)


if __name__ == "__main__":
    unittest.main()
