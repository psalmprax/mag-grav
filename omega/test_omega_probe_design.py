import unittest
from omega.omega_probe_design import choose_probe
class ProbeTests(unittest.TestCase):
    def test_weighted_optimal(self):
        p=((0,0,1,1),(0,1,0,1),(0,0,0,1));r=choose_probe(p,(1,1,4),range(4));self.assertEqual(r['worst_cost'],2);self.assertIn(r['probe'],(0,1))
    def test_unidentifiable(self):
        self.assertEqual(choose_probe(((1,1),),(1,),(0,1))['status'],'UNRESOLVED')
        with self.assertRaises(ValueError):choose_probe(((0,1),),(0,),range(2))
    def test_exhaustive_policy(self):
        p=((0,0,1,1),(0,1,0,1),(0,0,0,1))
        for true in range(4):
            live=tuple(range(4));steps=0
            while len(live)>1:
                q=choose_probe(p,(1,1,4),live)['probe'];live=tuple(i for i in live if p[q][i]==p[q][true]);steps+=1
            self.assertEqual(live,(true,));self.assertEqual(steps,2)
