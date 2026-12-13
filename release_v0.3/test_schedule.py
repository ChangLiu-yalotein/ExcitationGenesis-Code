import unittest
from enumerate_v03 import schedule_pairs


class ScheduleTest(unittest.TestCase):
    def test_first_partner_does_not_consume_the_quota(self):
        pairs = schedule_pairs(4, 8, 24)
        partners = {partner for _edit, partner in pairs}
        self.assertGreater(len(partners), 1)
        self.assertEqual(pairs[0], (0, 0))
        self.assertEqual(pairs[4], (0, 1))
        self.assertEqual(len(pairs), 24)


if __name__ == "__main__":
    unittest.main()
