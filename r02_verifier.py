"""MAG-GRAV R0.2: exact reduced-order model, finite candidate screen, and boundary ledger.
No experimental gravity modification is assumed. Python 3.10+, standard library.
Run `python r02_verifier.py` for regression tests and deterministic results.
"""
from fractions import Fraction as Q
from dataclasses import dataclass
from itertools import product
import unittest
import json
from r01_consistency import C, G, gravity_cycle


def rational(x):
    return Q(str(x)) if isinstance(x, float) else Q(x)


def phase(A, u, mass, height, beta):
    """All constrained stationary points of quartic toy potential, q in [0,1].
    Energies in J. Endpoints represent imposed material states; no kinetics claimed.
    """
    A,u,m,z,b = map(rational,(A,u,mass,height,beta))
    if A <= 0 or m <= 0 or not 0 <= b <= 1:
        raise ValueError('Require A,m>0 and beta in [0,1]')
    h = u+m*G*z*b
    def V(q):
        return A*q*q*(1-q)**2-h*(3*q*q-2*q**3)+m*G*z
    points = [(Q(0),'minimum' if h < A/3 else 'maximum'),
              (Q(1),'minimum' if h > -A/3 else 'maximum')]
    q = (1-3*h/A)/2
    if 0 < q < 1:
        points.append((q,'maximum'))
    vmin=min(V(q) for q,_ in points)
    return {'h':h,'points':[(q,kind,V(q)) for q,kind in sorted(points)],
            'global_minima':tuple(q for q,_ in points if V(q)==vmin)}


def poly(c,q):
    q=rational(q)
    return sum((v*q**i for i,v in enumerate(c)),Q(0))


def deriv(c):
    return tuple(i*v for i,v in enumerate(c) if i)


def coupling_candidates():
    """Finite grammar: s(q)=3q²-2q³+a q²(1-q)².
    |a|<=3 implies s'=2q(1-q)[3+a(1-2q)] >=0 on [0,1].
    All candidates normalized; nonzero beta remains an unsupported assumption.
    """
    for a,beta in product(range(-4,5),map(Q,('0','0.000001','0.01','0.5','0.99','1'))):
        c=(Q(0),Q(0),Q(3+a),Q(-2-2*a),Q(a))
        monotone=abs(a)<=3
        yield {'a':a,'beta':beta,'coefficients':c,'admissible_shape':monotone,
               'physical_evidence': 'standard-null' if beta==0 else 'unverified',
               'strict_isolation_propulsion':False}


def generalized_forces(c,A,u,m,z,beta,q):
    """Force conjugates from one scalar potential; exact mixed-derivative check."""
    A,u,m,z,b,q=map(rational,(A,u,m,z,beta,q))
    if A<=0 or m<=0 or not 0<=b<=1 or not 0<=q<=1:
        raise ValueError('Invalid model parameters')
    s=poly(c,q); ds=poly(deriv(c),q)
    return (-m*G*(1-b*s), -2*A*q*(1-q)*(1-2*q)+(u+m*G*z*b)*ds,
            m*G*b*ds) # Fz, Fq, shared partial derivatives


@dataclass(frozen=True)
class FourMomentum:
    """Energy and c*p components in joules. Exact ledger, not a GR solver."""
    E: Q
    cp: tuple
    def __post_init__(self):
        object.__setattr__(self,'E',rational(self.E))
        object.__setattr__(self,'cp',tuple(map(rational,self.cp)))
        if len(self.cp)!=3: raise ValueError('Expected three momentum components')
    def __add__(self,other):
        return FourMomentum(self.E+other.E,tuple(a+b for a,b in zip(self.cp,other.cp)))
    def __neg__(self):
        return FourMomentum(-self.E,tuple(-p for p in self.cp))
    def mass_squared(self):
        return (self.E**2-sum(p*p for p in self.cp))/C**4
    def future_causal(self):
        return self.E>=0 and self.mass_squared()>=0

ZERO=FourMomentum(0,(0,0,0))


def boundary_ledger(before,after,entering=(),leaving=(),strict=True):
    """Check total physical snapshots + explicit transfer four-vectors.
    Strict isolation permits no entering or leaving transfers (even balanced ones).
    Assumes full accounting, flat spacetime, no unmodeled external impulse.
    """
    before,after,entering,leaving=map(tuple,(before,after,entering,leaving))
    if not before or not after: raise ValueError('Complete snapshots required')
    if not all(x.future_causal() for x in (*before,*after,*entering,*leaving)):
        raise ValueError('Ledger requires future causal entries')
    initial=sum(before,ZERO); final=sum(after,ZERO)
    residual=final+(-initial)+(-sum(entering,ZERO))+sum(leaving,ZERO)
    isolated=not any(x!=ZERO for x in (*entering,*leaving))
    return {'balanced':residual==ZERO,'isolated':isolated,
            'accepted':residual==ZERO and (isolated or not strict),
            'residual':residual,'mass_squared_before':initial.mass_squared(),
            'mass_squared_after':final.mass_squared()}


def artifact_budget(mass, dipole, gradient, directional_power, other_bound, signal):
    """Worst-case force bound (N), not a significance test. All inputs nonnegative.
    Assumes dipole approximation and outgoing radiation power bound. Other bound
    must include all remaining known systematics + measurement uncertainty.
    """
    m,mu,dB,P,other,sig=map(rational,(mass,dipole,gradient,directional_power,other_bound,signal))
    if m<=0 or min(mu,dB,P,other,sig)<0: raise ValueError('Invalid bound')
    bound=mu*dB+P/C+other
    return {'force_bound_N':bound,'unexplained_lower_N':max(Q(0),sig-bound),
            'equivalent_mass_bound_kg':bound/G,'relative_weight_bound':bound/(m*G)}


class Regression(unittest.TestCase):
    def test_phase_degenerate(self):
        r=phase(3,0,1,0,1)
        self.assertEqual(r['global_minima'],(0,1)); self.assertEqual(r['points'][1],(Q(1,2),'maximum',Q(3,16)))
    def test_phase_selection(self):
        for u in (-2,-1,Q(-1,2),Q(1,2),1,2):
            self.assertEqual(phase(3,u,1,0,1)['global_minima'],(int(u>0),))
    def test_spinodal(self):
        self.assertEqual(phase(3,1,1,0,1)['points'][0][1],'maximum')
        self.assertEqual(phase(3,-1,1,0,1)['points'][-1][1],'maximum')
    def test_height_switch(self):
        self.assertEqual(phase(3,-1,1,1,1)['global_minima'],(1,))
    def test_null_height_independence(self):
        self.assertEqual(phase(3,-1,1,100,0)['global_minima'],(0,))
    def test_phase_grid(self):
        for A,u,m,z,b in product((1,3,100),(-10,0,10),(1,1500),(0,1,1000),(0,Q(99,100),1)):
            r=phase(A,u,m,z,b); best=min(v for _,_,v in r['points'])
            for i in range(101):
                q=Q(i,100); v=A*q*q*(1-q)**2-r['h']*(3*q*q-2*q**3)+m*G*z
                self.assertGreaterEqual(v,best)
    def test_candidate_count(self):
        cs=list(coupling_candidates()); self.assertEqual(len(cs),54); self.assertEqual(sum(c['admissible_shape'] for c in cs),42)
    def test_candidate_shape(self):
        for c in coupling_candidates():
            p=c['coefficients']; self.assertEqual((poly(p,0),poly(p,1)),(0,1))
            if c['admissible_shape']:
                for i in range(101): self.assertGreaterEqual(poly(deriv(p),Q(i,100)),0)
            else:
                self.assertLess(poly(deriv(p),Q(1,100) if c['a']<0 else Q(99,100)),0)
    def test_force_endpoints(self):
        for c in coupling_candidates():
            for q in (0,1):
                self.assertEqual(generalized_forces(c['coefficients'],3,0,1,0,c['beta'],q)[0],-G*(1-c['beta']*q))
    def test_reciprocity(self):
        for c in coupling_candidates():
            p=c['coefficients']; b=c['beta']; q=Q(2,5); d=Q(1,1000000)
            _,f,k=generalized_forces(p,3,4,1,2,b,q)
            _,f2,_=generalized_forces(p,3,4,1,2+d,b,q)
            self.assertEqual((f2-f)/d,k)
            left=generalized_forces(p,3,4,1,2,b,q-d)[0]
            right=generalized_forces(p,3,4,1,2,b,q+d)[0]
            self.assertLess(abs((right-left)/(2*d)-k),Q(1,100000000))
    def test_cycles(self):
        for c in coupling_candidates():
            self.assertEqual(sum(gravity_cycle(1500,1000,c['beta'])),0)
    def test_internal_momentum(self):
        r=boundary_ledger([FourMomentum(100,(0,0,0))],[FourMomentum(60,(10,0,0)),FourMomentum(40,(-10,0,0))]); self.assertTrue(r['accepted']); self.assertEqual(r['mass_squared_before'],r['mass_squared_after'])
    def test_unbalanced_thrust(self):
        self.assertFalse(boundary_ledger([FourMomentum(100,(0,0,0))],[FourMomentum(100,(1,0,0))])['accepted'])
    def test_radiation_recoil(self):
        a=[FourMomentum(100,(0,0,0))]; b=[FourMomentum(90,(-10,0,0))]; photon=[FourMomentum(10,(10,0,0))]
        self.assertFalse(boundary_ledger(a,b,leaving=photon)['accepted']); self.assertTrue(boundary_ledger(a,b,leaving=photon,strict=False)['accepted'])
    def test_balanced_boundary_still_open(self):
        a=[FourMomentum(100,(0,0,0))]; x=[FourMomentum(1,(1,0,0))]; self.assertFalse(boundary_ledger(a,a,x,x)['accepted'])
    def test_invalid_momentum(self):
        with self.assertRaises(ValueError): boundary_ledger([FourMomentum(1,(2,0,0))],[ZERO])
    def test_artifacts(self):
        r=artifact_budget(1,92,Q('1e-7'),0,0,Q('9.81e-6')); self.assertEqual(r['force_bound_N'],Q('9.2e-6')); self.assertEqual(r['unexplained_lower_N'],Q('0.61e-6'))
    def test_artifacts_mask(self):
        self.assertEqual(artifact_budget(1,92,Q('1e-6'),0,0,Q('9.81e-6'))['unexplained_lower_N'],0)
    def test_invalid_parameters(self):
        for f,args in [(phase,(0,1,1,0,1)),(phase,(1,1,1,0,2)),(artifact_budget,(1,-1,0,0,0,0))]:
            with self.assertRaises(ValueError): f(*args)


def summary():
    cs=list(coupling_candidates()); ok=[c for c in cs if c['admissible_shape']]
    return {'candidate_count':len(cs),'shape_admissible':len(ok),'shape_rejected':len(cs)-len(ok),
            'admissible_null_parameterizations':sum(c['beta']==0 for c in ok),
            'admissible_unverified_nonzero':sum(c['beta']!=0 for c in ok),
            'validated_gravity_modulation':0,'strict_isolation_propulsion_candidates':0,
            'phase_grid_configurations':162,'phase_grid_points_each':101,
            'example_gradient_for_1mg_at_92_Am2_T_per_m':float(Q('9.81e-6')/92),
            'example_directional_radiation_power_for_1mg_W':float(Q('9.81e-6')*C)}

if __name__=='__main__':
    r=unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(Regression))
    print(json.dumps(summary(),indent=2)); raise SystemExit(not r.wasSuccessful())
