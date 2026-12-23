import unittest
from fractions import Fraction as Q
from omega.validated_diamond import S,_arc,integrate
from omega.joint_diamond import cover,replay,grid


class JointTests(unittest.TestCase):
    def test_phase_extrema(self):
        for a,b in ((-1,1),('-.75','-.25'),('0.2','.7')):
            x,y=_arc((a,b))
            for i in range(21):
                u=Q(a)+(Q(b)-Q(a))*i/20
                self.assertTrue(x[0]<=(1-u*u)/(1+u*u)*S<=x[1])
                self.assertTrue(y[0]<=2*u/(1+u*u)*S<=y[1])
        with self.assertRaises(ValueError):_arc((0,2))

    def test_joint_cell_and_tamper(self):
        domain=[('.8','1.2'),('.98','1.02'),('.45','.55')]
        r=cover(domain,(1,1,1),T=2)
        self.assertEqual(replay(r),1)
        point=integrate(T=2,phase=(Q(3,5),Q(4,5)))
        for k,(a,b) in r['hull'].items():
            self.assertTrue(a<=point[k][0]<=point[k][1]<=b)
        r['cells'][0]['loss'][1]+=1
        with self.assertRaises(ArithmeticError):replay(r)
        partial=cover(domain,(2,1,1),T=2,budget=1)
        self.assertNotIn('hull',partial)
        with self.assertRaises(ValueError):replay(partial)
        with self.assertRaises(ValueError):grid(domain,(2,0,1))
