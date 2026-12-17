import unittest
from fractions import Fraction as Q
from decimal import Decimal,localcontext
from omega.r15 import *

class TestR15(unittest.TestCase):
    def test_sphere_shell(self):
        solid=exterior([Layer(1,0,1)],1,2,1); shell=exterior([Layer(1,1,1)],1,2,1)
        self.assertEqual(solid['newton'],shell['newton']); self.assertEqual(solid['newton'],(-G/4,)*2)
        self.assertLess(shell['unit_force'][1],solid['unit_force'][0])
        with localcontext() as c:
            c.prec=80; e=Decimal(1).exp(); sinh=(e-1/e)/2; cosh=(e+1/e)/2
            for result,form in ((solid,3*(cosh-sinh)),(shell,sinh)):
                v=-Decimal(G.numerator)/Decimal(G.denominator)*3*form/(4*e*e)
                d=lambda x:Decimal(x.numerator)/Decimal(x.denominator)
                l,h=result['unit_force']; self.assertTrue(d(l)<=v<=d(h))
    def test_partition(self):
        a=exterior([Layer(1,0,1)],1,2,1); b=exterior([Layer(Q(1,8),0,Q(1,2)),Layer(Q(7,8),Q(1,2),1)],1,2,1)
        for k in ('unit_force','unit_potential'):
            self.assertLessEqual(max(a[k][0],b[k][0]),min(a[k][1],b[k][1]))
    def test_mixed(self):
        layers=(Layer(10**10,0,Q(1,2)),); probe=1
        def d(lab,i,r,s):
            f=exterior(layers,probe,r,1)['unit_force']; base=exterior(layers,probe,r,1)['newton']; f2=exterior(layers,probe,r,2)['unit_force']
            v=add(base,add(scale(f,-3*s),scale(f2,2*s*s))); mid=sum(v)/2
            # decimal rational outward observation independent of full-precision fit
            n=10**6; q=Q((mid*n).__floor__(),n); return Datum(lab,str(i),r,s,(q-Q(1,n),q+Q(2,n)))
        a=[d('a',i,Q(r),Q(s,2)) for i,(r,s) in enumerate(((1,1),(1,2),(2,1),(2,2),(3,1)))]; b=[d('b',10,4,Q(3,4)),d('b',11,3,1)]
        res=discover(layers,probe,a,b,(1,2),10)
        self.assertEqual({x['terms'] for x in res},{((Q(1),1),(Q(2),2))}); self.assertTrue(any(x['robust'] for x in res))
        self.assertFalse(discover(layers,probe,a,[Datum('c','z',4,1,(100,101))],(1,2),10))
    def test_null(self):
        a=[Datum('a','1',1,0,(-G,-G))]; b=[Datum('b','2',2,1,(-G/4,-G/4))]
        self.assertTrue(any(x['terms']==() and x['robust'] for x in discover([Layer(1,0,0)],1,a,b,(1,),1)))
        with self.assertRaises(ValueError): discover([Layer(1,0,0)],1,a,a,(1,),1)
    def test_budget(self):
        p=Pack(2,100,100,10,20,Q(1,2),10,10)
        s=Stage(2,4,3,1,1); d=budget(p,8,[s])
        self.assertEqual((d['mass'],d['energy_upper'],d['peak_upper'],d['heat_upper']),(10,12,8,9)); self.assertTrue(d['conditional_budget'])
        self.assertFalse(budget(p,8,[Stage(1,0,20,0,0)])['peak_ok'])
        self.assertFalse(budget(p,8,[Stage(1,0,0,0,101)])['thermal_ok'])
        self.assertFalse(budget(p,8,[Stage(100,50,1,0,0)])['energy_ok'])
    def test_ramp(self):
        layers=[Layer(10**10,0,Q(1,2))]; p=Pack(1,100,10,1,10,Q(4,5),10,10)
        stage=activation_stage(layers,2,2,[(1,1),(2,2)],[-3,2],0,1,2,1)
        self.assertGreater(stage.delivered_peak,0); self.assertTrue(budget(p,1,[stage])['conditional_budget'])
    def test_domains(self):
        with self.assertRaises(ValueError): exterior([Layer(1,0,1)],1,1,1)
        with self.assertRaises(ValueError): Pack(1,1,2,0,1,1,1,1)
        with self.assertRaises(ValueError): Stage(1,2,1,0,0)
    def test_profile(self):
        layers=(Layer(10**10,0,Q(1,2)),); p=Pack(1,1000,1000,10,100,Q(4,5),100,100)
        args=(layers,p,1,((1,1),),(-4,),1,2,1,2,3,4,1)
        d=radial_mission(*args,20); self.assertEqual(d['mass'],2); self.assertEqual(len(d['stages']),5)
        self.assertTrue(d['conditional_profile_budget']); self.assertFalse(d['physical_success'])
        self.assertFalse(radial_mission(*args,0)['control_limit_ok'])
        self.assertFalse(radial_mission(layers,Pack(1,10,10,1,100,Q(4,5),100,100),*args[2:],20)['conditional_profile_budget'])
    def test_evidence_to_profile(self):
        layers=(Layer(10**10,0,Q(1,2)),); p=Pack(1,1000,1000,10,100,Q(4,5),100,100)
        def d(lab,r,s):
            v=force_range(layers,2,(r,r),(s,s),((1,1),),(-4,)); n=10**6; mid=sum(v)/2; q=Q((mid*n).__floor__(),n)
            return Datum(lab,str(r)+str(s),r,s,(q-Q(1,n),q+Q(2,n)))
        a=[d('a',1,1),d('a',2,Q(1,2))]; b=[d('b',3,1)]
        profile=(1,2,1,2,3,4,1,20)
        result=validated_mission(layers,p,1,a,b,(1,),10,((1,1),),(-4,),profile)
        self.assertTrue(result['evidence_ok']); self.assertTrue(result['conditional_profile_budget'])
        self.assertFalse(validated_mission(layers,p,1,a,b,(1,),10,((1,1),),(-3,),profile)['evidence_ok'])
    def test_inverse_cube_shell(self):
        d=Q(2); r=Q(1); q=(r/d)**2; result=inverse_cube([Layer(1,r,r)],1,d)
        u=-G/d**3/(1-q); f=-G/d**4*(3-q)/(1-q)**2
        for k,x in (('unit_potential',u),('unit_force',f)):
            l,h=result[k]; self.assertTrue(l<=x<=h)
    def test_cross_family(self):
        layers=(Layer(10**10,Q(1,2),Q(1,2)),)
        def d(lab,i,r,s):
            # Independent analytic shell controls, not the discovery evaluator.
            q=(Q(1,2)/r)**2; cube=-G*10**10/r**4*(3-q)/(1-q)**2
            with localcontext() as ctx:
                ctx.prec=80; dec=lambda x:Decimal(x.numerator)/Decimal(x.denominator)
                x=dec(r); h=Decimal('0.5'); form=(h.exp()-(-h).exp())/(2*h)
                y=-dec(G)*Decimal(10**10)*(1+x)*(-x).exp()*form/x**2
                v=-dec(G)*Decimal(10**10)/x**2-3*dec(s)*y+2*dec(s*s*cube)
                n=10**7; mid=Q(int(v*n),n)
            return Datum(lab,str(i),r,s,(mid-Q(2,n),mid+Q(2,n)))
        a=[d('a',i,Q(r),Q(s,2)) for i,(r,s) in enumerate(((1,1),(1,2),(2,1),(2,2),(3,1)))]; b=[d('b',10,Q(4),Q(3,4)),d('b',11,Q(3),Q(1))]
        res=discover(layers,1,a,b,(1,2),10)
        self.assertEqual({x['terms'] for x in res},{((Q(1),1),('inverse_cube',2))})
        self.assertTrue(any(x['robust'] for x in res))
