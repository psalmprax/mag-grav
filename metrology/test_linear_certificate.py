from unittest import TestCase
from copy import deepcopy
from metrology.linear_certificate import check,replay,FIELD


class LinearProofTests(TestCase):
    def test_universal_observation(self):
        s=dict(modulus=FIELD,matrix=[[1,1,0],[1,0,0],[0,0,7]],
               left=[0,1,0],right=[1,0,5])
        c=dict(modulus=FIELD,lag=[FIELD-1,FIELD-1],initial=[0,1],observed=16)
        receipt=check(s,c)
        self.assertTrue(replay(s,c,receipt))
        for field in ("lag","initial"):
            bad=deepcopy(c);bad[field][0]=(bad[field][0]+1)%FIELD
            with self.assertRaises(ValueError):
                check(s,bad)
        bad=deepcopy(receipt);bad["checks"]=0
        with self.assertRaises(ValueError):
            replay(s,c,bad)
    def test_delayed_visible_mode(self):
        d=20
        s=dict(modulus=FIELD,matrix=[[int(i==j+1) for j in range(d)] for i in range(d)],
               left=[0]*(d-1)+[1],right=[1]+[0]*(d-1))
        c=dict(modulus=FIELD,lag=[],initial=[],observed=12)
        with self.assertRaises(ValueError):
            check(s,c)
    def test_zero_and_transient(self):
        s=dict(modulus=FIELD,matrix=[[0]],left=[1],right=[1])
        self.assertEqual(check(s,dict(modulus=FIELD,lag=[0],initial=[1],observed=8))["order"],1)
        s["left"]=[0]
        self.assertEqual(check(s,dict(modulus=FIELD,lag=[],initial=[],observed=8))["order"],0)

    def test_cache_accounting(self):
        from metrology.linear_certificate import cache_assessment
        r=dict(proof=dict(dimension=4,order=2),cache_bytes=dict(cached=8*(4*16+8),compact=8*(4*4+6)),
               prepare_ns=10,cache_ns=50,compact_ns=20,discovery_ns=40,proof_ns=40,
               rows=[dict(index=9,dimension=4,order=2,ns=dict(cached=[10]*3,compact=[6]*3))])
        self.assertEqual(cache_assessment(r)["queries"][0]["break_even_queries"],13)
        r["cache_bytes"]["compact"]-=8
        with self.assertRaises(ValueError):
            cache_assessment(r)
