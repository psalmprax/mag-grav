import unittest
from fractions import Fraction as Q
from omega.validated_diamond import S,_arc,integrate
from omega.joint_diamond import cover,replay,grid,adaptive_cover


class JointTests(unittest.TestCase):
    def test_phase_extrema(self):
        for a,b in ((-1,1),('-.75','-.25'),('0.2','.7')):
            x,y=_arc((a,b))
            for i in range(21):
                u=Q(a)+(Q(b)-Q(a))*i/20
                self.assertTrue(x[0]<=(1-u*u)/(1+u*u)*S<=x[1])
                self.assertTrue(y[0]<=2*u/(1+u*u)*S<=y[1])
        with self.assertRaises(ValueError):_arc((0,2))
        # Quadrant 2 covers the rear semicircle including destructive interference phi = pi (-1, 0).
        r_pi=integrate(T=2,phase_chart=(2,'-0.1','0.1'))
        r_pt=integrate(T=2,phase=(Q(-1),Q(0)))
        for k in ('target','signed_work','loss','bare'):
            self.assertTrue(r_pi[k][0]<=r_pt[k][0]<=r_pt[k][1]<=r_pi[k][1])
        with self.assertRaises(ValueError):integrate(T=2,order=12.0)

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
        ac=adaptive_cover(domain,T=2,max_width=Q(1,100),max_cells=16)
        self.assertEqual(ac['status'],'covered')
        for k,(a,b) in ac['hull'].items():
            self.assertTrue(a<=point[k][0]<=point[k][1]<=b)
