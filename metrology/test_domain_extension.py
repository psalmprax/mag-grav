from unittest import TestCase
from .integer_trajectory import certify
from .linear_certificate import check,FIELD


class ExactDomainTests(TestCase):
    def test_equal_witnesses_and_delayed_error(self):
        for d in (1,9,24):
            system=dict(matrix=[[int(i==j+1) for j in range(d)] for i in range(d)],
                        left=[0]*(d-1)+[1],right=[1]+[0]*(d-1),modulus=FIELD)
            candidate=dict(modulus=FIELD,initial=[],lag=[],observed=12)
            for backend in ("numpy","python"):
                with self.assertRaises(ValueError):
                    check(system,candidate,backend=backend)
            system["left"]=[0]*d
            self.assertEqual(check(system,candidate),check(system,candidate,backend="python"))

    def test_degree_bound_rejects_late_divergence(self):
        # x'=x+1+x(x-1)(x-2)(x-3) first agrees with four transitions.
        transition=[[[1,[0]],[-5,[1]],[11,[2]],[-6,[3]],[1,[4]]]]
        with self.assertRaises(ValueError):
            certify([0],transition,[[0,1]])
