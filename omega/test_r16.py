import unittest
from fractions import Fraction as Q
from omega.r16 import *


def point(m,z): return Cell(m,((0,0),(0,0),(z,z)))


class TestR16(unittest.TestCase):
    def test_density(self):
        a=(point(1,0),); b=(Cell(8,((1,3),(0,2),(-5,-3))),)
        c=geometry(b,3)
        self.assertEqual(len(c),8); self.assertEqual(sum(v.mass for v in c),8)
        for kind in (('power',1),('power',3),('yukawa',2)):
            f,u=kernel(a,b,kind); g,v=kernel(a,c,kind)
            for (lo,hi),(l,h) in zip(f+(u,),g+(v,)):
                self.assertTrue(lo<=l<=h<=hi)
            self.assertLess(g[2][1]-g[2][0],f[2][1]-f[2][0])
    def test_independent_volume_integral(self):
        import numpy as np
        from numpy.polynomial.legendre import leggauss
        a=(point(1,0),); b=(Cell(8,((1,3),(0,2),(-5,-3))),)
        nodes,weights=leggauss(12); reference=np.zeros(3)
        for i,j,k in product(range(12),repeat=3):
            d=np.array([2+nodes[i],1+nodes[j],-4+nodes[k]])
            reference+=float(G)*weights[i]*weights[j]*weights[k]*d/np.linalg.norm(d)**3
        f,_=kernel(a,geometry(b,5),('power',1))
        for (lo,hi),v in zip(f,reference): self.assertTrue(float(lo)<v<float(hi))
        # Independent exact axial integral for a uniform line segment.
        rod=(Cell(2,((0,0),(0,0),(-4,-2))),)
        for n in range(1,5):
            f,_=kernel(a,geometry(rod,5),('power',n)); expected=-G*(Q(1,2**n)-Q(1,4**n))
            self.assertTrue(f[2][0]<=expected<=f[2][1])
    def test_point_power(self):
        for n in range(1,5):
            f,u=kernel((point(2,0),),(point(3,-2),),('power',n))
            self.assertEqual(f[2],(-6*G*n/2**(n+1),)*2); self.assertEqual(u,(-6*G/2**n,)*2)
    def test_gradient_and_reciprocity(self):
        a=(point(2,0),); b=(point(3,-2),)
        for k in (('power',4),('yukawa',1)):
            f,u=kernel(a,b,k); h,v=kernel(b,a,k)
            self.assertEqual(f[2],(-h[2][1],-h[2][0])); self.assertEqual(u,v)
    def test_mixed_discovery(self):
        lib=((('power',2),1),(('power',4),3),(('power',3),2))
        def d(lab,i,r,s):
            r,s=Q(r),Q(s); m=10**10; a=(point(1,0),); b=(point(m,-r),)
            f=-G*m/r**2+4*G*m*s/r**3-12*G*m*s**3/r**5
            return Record(lab,str(i),a,b,s,(f,f))
        a=[d('a',i,r,s) for i,(r,s) in enumerate(((1,1),(2,1),(3,1),(1,Q(1,2)),(2,Q(1,2))))]
        b=[d('b',10,4,Q(1,3)),d('b',11,5,Q(2,3))]
        out=discover(a,b,lib,10)
        self.assertEqual([(x['terms'],x['robust']) for x in out],[(lib[:2],((Q(-2),Q(3)),))])
        bad=Record('b','99',b[0].a,b[0].b,b[0].activation,(99,99))
        self.assertFalse(discover(a,[bad],lib,10))
    def test_null(self):
        a=(point(1,0),); b=(point(1,-2),)
        x=Record('a','1',a,b,0,(-G/4,)*2); y=Record('b','2',a,b,1,(-G/4,)*2)
        self.assertTrue(any(x['terms']==() and x['robust'] for x in discover([x],[y],((('power',2),1),),1)))
    def test_profile(self):
        a=(point(2,0),); b=(point(10**10,-2),); p=Pack(1,1000,1000,10,100,1,100,100)
        args=(a,b,p,1,(),(),1,1,1,3,2,1)
        good=profile(*args,Authority('natural_field',10,2,1))
        self.assertTrue(good['conditional_profile_budget']); self.assertFalse(good['actuator_verified']); self.assertFalse(good['physical_success'])
        self.assertEqual(len(good['stages']),5)
        for route in ('none','internal','manufactured'):
            self.assertFalse(profile(*args,Authority(route,100,0,0))['conditional_profile_budget'])
        self.assertFalse(profile(*args,Authority('natural_field',0,2,1))['control_ok'])
        self.assertFalse(profile(*args,Authority('natural_field',100,1000,1))['conditional_profile_budget'])
    def test_geometry_mass(self):
        p=Pack(1,1000,1000,10,100,1,100,100)
        with self.assertRaises(ValueError): profile((point(1,0),),(point(1,-2),),p,1,(),(),1,1,1,3,2,1,Authority('none',0,0,0))
    def test_pipeline(self):
        a=(point(2,0),); b=(point(10**10,-2),); p=Pack(1,1000,1000,10,100,1,100,100)
        lib=((('power',2),1),); f=-G*2*10**10/4
        tr=Record('a','1',a,b,0,(f,f)); ho=Record('b','2',a,b,1,(f,f))
        params=(1,1,1,3,2,1,Authority('natural_field',10,2,1))
        r=validated_profile([tr],[ho],lib,10,a,b,p,1,(),(),params)
        self.assertTrue(r['evidence_ok']); self.assertTrue(r['conditional_profile_budget'])
        self.assertFalse(validated_profile([tr],[ho],lib,10,a,b,p,1,lib,(1,),params)['evidence_ok'])
    def test_domains(self):
        with self.assertRaises(ValueError): kernel((point(1,0),),(point(1,0),),('power',1))
        with self.assertRaises(ValueError): geometry((point(1,0),),7)
        with self.assertRaises(ValueError): Authority('rocket',1,1,1)
