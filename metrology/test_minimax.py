from random import Random
from unittest import TestCase, main
from fractions import Fraction as F
from metrology.certified_minimax import analyze_certified, min_error, verify
from metrology.force_contrast import LABELS
from metrology.test_forces import fixture

class Minimax(TestCase):
    def test_seeded_exact_certificate(self):
        r=Random(6613)
        wins=0
        for n in range(60):
            data=fixture(jitter=F(r.randrange(-9,10),10),signal=F(5,2))
            for reading in data["readings"]:
                reading["error_bound_uN"]=str(F(r.randrange(1,21),8))
            a=analyze_certified(data)
            self.assertEqual(a["weighting"],"certified_minimax_linear")
            eq=F(a["moment_only_halfwidth_uN"]); opt=F(a["noise_halfwidth_uN"])
            self.assertLessEqual(opt,eq)
            self.assertEqual(a["interaction_uN"],"13/4")
            wins+=opt<eq
        self.assertEqual(wins,60)
    def test_uniform_perfect_layout(self):
        a=analyze_certified(fixture())
        self.assertEqual(a["noise_halfwidth_uN"],"1/4")
        self.assertEqual(a["moment_only_halfwidth_uN"],"1/4")
        self.assertEqual(a["result"],"zero_not_excluded")
    def test_assumptions_absent(self):
        data=fixture()
        del data["independent_artifact_bound_uN"]
        self.assertEqual(analyze_certified(data)["result"],"not_identified")
    def test_forgery(self):
        cols=[(F(1),F(i),F(i*i),F(s),F(p),F(s*p)) for i,(s,p) in sorted(LABELS.items())]
        w,dual=min_error(cols,[F(0)]*5+[F(1)],[F(1,4)]*24)
        self.assertTrue(verify(cols,[F(0)]*5+[F(1)],[F(1,4)]*24,w,dual))
        self.assertFalse(verify(cols,[F(0)]*5+[F(1)],[F(1,4)]*24,[w[0]+1]+w[1:],dual))
        self.assertFalse(verify(cols,[F(0)]*5+[F(1)],[F(1,4)]*24,w,[dual[0]+1]+dual[1:]))

if __name__=="__main__":main()
