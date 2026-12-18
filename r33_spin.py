"""Rest-frame symmetry classification, not a covariant operator or gravity model.
Polar E and grad(q), axial B and S; q is an ordinary T-even scalar.
Independent reversals are an algebraic design, not guaranteed experimental controls.
"""
from itertools import product
import unittest
import numpy as np

# P, T, spin flip, electric flip, magnetic flip, scalar-gradient flip
V={'S':(1,-1,-1,1,1,1),'B':(1,-1,1,1,-1,1),
   'E':(-1,1,1,-1,1,1),'G':(-1,1,1,1,1,-1)}
OPS={'S.B':('S','B'),'S.E':('S','E'),'S.G':('S','G'),
     'E.B':('E','B'),'S.(E cross B)':('S','E','B'),
     'S.S':('S','S'),'E.E':('E','E'),'B.B':('B','B')}

def signature(name):
    if name not in OPS: raise ValueError('unknown operator')
    return tuple(int(np.prod([V[v][i] for v in OPS[name]])) for i in range(6))

def registry():
    return [{'operator':s,'P':signature(s)[0],'T':signature(s)[1],
             'reversal_signature':signature(s)[2:], 'P_T_even':signature(s)[:2]==(1,1),
             'status':'rest_frame_symmetry_only_no_gravity_mapping'} for s in OPS]

def design(independent=True):
    # Hold gradient orientation fixed; spin, E, B signs independently vary if possible.
    rows=list(product((-1,1),repeat=3)) if independent else [(s,e,s) for s,e in product((-1,1),repeat=2)]
    cols=['S.B','S.E','S.G','E.B','S.(E cross B)']
    X=np.array([[1]+[int(np.prod([v if exponent==-1 else 1 for v,exponent in zip((*row,1),signature(o)[2:])])) for o in cols] for row in rows])
    return {'columns':['even_background']+cols,'rows':X.tolist(),'rank':int(np.linalg.matrix_rank(X)),'independent_controls_assumed':independent}

class SpinTests(unittest.TestCase):
    def test_SB(self): self.assertEqual(signature('S.B')[:2],(1,1))
    def test_SE(self): self.assertEqual(signature('S.E')[:2],(-1,-1))
    def test_SG(self): self.assertEqual(signature('S.G')[:2],(-1,-1))
    def test_triple(self): self.assertEqual(signature('S.(E cross B)')[:2],(-1,1))
    def test_even(self): self.assertEqual(sum(r['P_T_even'] for r in registry()),4)
    def test_rank(self): self.assertEqual(design()['rank'],6)
    def test_locked(self): self.assertLess(design(False)['rank'],6)
    def test_orthogonality(self):
        X=np.array(design()['rows']); np.testing.assert_array_equal(X.T@X,8*np.eye(6))
    def test_even_background(self): self.assertEqual(signature('S.S')[2:],(1,1,1,1))
    def test_invalid(self):
        with self.assertRaises(ValueError): signature('unknown')
