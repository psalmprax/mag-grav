import unittest
from omega.omega_hypothesis_quotient import quotient_probe
class QuotientTests(unittest.TestCase):
    def test_duplicates_do_not_block_discrimination(self):
        r=quotient_probe([[0,0,1],[0,0,0]],[1,1])
        self.assertEqual(r['probe'],0);self.assertEqual(r['observational_classes'],((0,1),(2,)))
    def test_all_equivalent(self):
        r=quotient_probe([[0,0],[1,1]],[1,1])
        self.assertEqual(r['status'],'IDENTIFIED');self.assertEqual(r['observational_classes'],((0,1),))
    def test_malformed(self):
        with self.assertRaises(ValueError):quotient_probe([[0,1],[2]],[1,1])
