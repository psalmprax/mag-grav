"""Linearized vacuum EFT predictions, not a model of activated magnetite.

Natural units hbar=c=1 internally (energy eV); SI only at input/output.
Assume ordinary test matter is minimally coupled to Jordan metric, ignoring
its electromagnetic binding sensitivity. Prescribed spherical EM invariant
is a manufactured source, not a Maxwell solution or isolated apparatus.
"""
import math
from dataclasses import dataclass
from fractions import Fraction as Q
import unittest
import numpy as np
from scipy.integrate import quad
from scipy.special import gammainc
import sympy as sp
from r31_explorer import search, grammar

C=299792458.0
G=6.67430e-11
EV=1.602176634e-19
HBAR=1.054571817e-34
HC=HBAR*C/EV # eV m
MU0=1.25663706127e-6 # H/m, approximate
MPL=math.sqrt(HBAR*C**5/(8*math.pi*G))/EV # reduced Planck energy

@dataclass(frozen=True)
class LinearEFT:
    a: float
    b: float
    m2: float
    lam: float
    scale_eV: float
    def __post_init__(self):
        if not (all(math.isfinite(x) for x in (self.a,self.b,self.m2,self.lam,self.scale_eV)) and abs(self.a)==.25 and abs(self.b)==.25 and self.m2 in (0,1) and self.lam in (0,1) and (self.m2 or self.lam) and 1e-12<=self.scale_eV<=MPL):
            raise ValueError('outside supported shortlist or scale domain')
    @property
    def norm(self):
        # d chi/dq at q=0 (eV); hypot avoids cancellation.
        return math.hypot(self.scale_eV,math.sqrt(1.5)*self.a*MPL)
    @property
    def mass_eV(self): return math.sqrt(self.m2)*self.scale_eV**2/self.norm
    @property
    def alpha_m(self): return -self.a/(2*self.norm)
    @property
    def g_em(self): return self.b/self.norm
    @property
    def yukawa_strength(self): return 2*(MPL*self.alpha_m)**2
    @property
    def range_m(self): return HC/self.mass_eV if self.mass_eV else None

def shortlisted():
    by_label={c.label():c for c in grammar()}
    for r in search():
        if r['status'].startswith('passes') and r['linear_curvature_source'] and r['linear_EM_source']:
            yield r['id'],float(by_label[r['A']].coefficient),float(by_label[r['f']].coefficient),float(Q(r['m2'])),float(Q(r['lambda']))

def shape(x):
    """Center and surface Green function factors and surface gradient factor.
    For constant S, chi(0)=-S R^2 C0, chi(R)=-S R^2 F,
    chi'(R)=S R (1+x)F. x=mR>=0. """
    if not math.isfinite(x) or x<0: raise ValueError('finite nonnegative mR required')
    if x==0: return .5,1/3,1/3
    if x<.5:
        f=math.exp(-x)*sum(2*(k+1)*x**(2*k)/math.factorial(2*k+3) for k in range(8))
        center=sum((-x)**k/(math.factorial(k)*(k+2)) for k in range(18))
    else:
        inv=1/x
        f=.5*inv*inv*((1-inv)+(1+inv)*math.exp(-2*x))
        center=float(gammainc(2,x))*inv*inv
    return center,f,(1+x)*f

def em_sphere(model,radius_m,delta_u_J_m3):
    """Linear response to signed F^2/4 = u_B-u_E in SI equivalent units.
    Acceleration is radial outward positive, scalar contribution only.
    No material mass source or full gravitational solution included.
    """
    if not (math.isfinite(radius_m) and 1e-9<=radius_m<=1e4 and math.isfinite(delta_u_J_m3) and abs(delta_u_J_m3)<=1e20):
        raise ValueError('outside supported source domain')
    rn=radius_m/HC; u=delta_u_J_m3*HC**3/EV
    x=model.mass_eV*rn
    center,f,grad=shape(x)
    q0=-model.b*u*(rn/model.norm)**2*center
    acc=-C*C/HC*model.alpha_m*model.g_em*u*rn*grad
    # |alpha_m*g_em| <= |b/a|/(3 M_Pl^2); gradient <= |S| R/3.
    bound=8*math.pi*G*abs(delta_u_J_m3)*radius_m/(9*C*C)*abs(model.b/model.a)
    # Heuristic local weak-field diagnostics, not sufficient validity certificate.
    quartic_ratio=(model.lam*model.scale_eV**4/model.norm**2)*q0*q0*rn*rn/(1+x*x)
    return {'mR':x,'q_center_linear':q0,'q_surface_linear':-model.b*u*(rn/model.norm)**2*f,
            'scalar_acceleration_outward_m_s2':acc,'linear_bound_m_s2':bound,
            'quartic_to_linear_scale_estimate':quartic_ratio,
            'small_field_diagnostic':bool(abs(q0)<1e-3 and quartic_ratio<1e-3),
            'status':'conditional_linear_vacuum_prediction_only',
            'experimental_status':'unassessed_no_material_mapping'}

def benchmark():
    bfield=10.; radius=.1; u=bfield*bfield/(2*MU0)
    rows=[]
    for ident,a,b,m2,lam in shortlisted():
        for scale in (1.,1e3,1e6,1e9,1e12,MPL):
            model=LinearEFT(a,b,m2,lam,scale)
            rows.append({'id':ident,'a':a,'b':b,'m2':m2,'lambda':lam,'scale_eV':scale,'canonical_mass_eV':model.mass_eV,'range_m':model.range_m,'point_mass_yukawa_strength':model.yukawa_strength,**em_sphere(model,radius,u)})
    bound=rows[0]['linear_bound_m_s2']
    return {'candidate_count':12,'sign_equivalence_classes':len({(a*b,m,l) for _,a,b,m,l in shortlisted()}),'linear_prediction_classes_at_fixed_scale':len({(a*b,m) for _,a,b,m,l in shortlisted()}),'scale_count':6,'evaluations':len(rows),'source_radius_m':radius,'B_equivalent_T':bfield,'invariant_energy_density_J_m3':u,'bound_m_s2':bound,'fraction_standard_g':bound/9.80665,'gap_to_90pct_g':.9*9.80665/bound,'max_sampled_abs_acceleration_m_s2':max(abs(r['scalar_acceleration_outward_m_s2']) for r in rows),'empirically_validated':0,'rows':rows}

def symbolic_check():
    a,b,M,P=sp.symbols('a b M P',real=True, nonzero=True)
    q=sp.symbols('q',real=True); A=1+a*q
    K=M**2/A+sp.Rational(3,2)*P**2*(sp.diff(A,q)/A)**2
    D=M**2+sp.Rational(3,2)*a*a*P*P
    return sp.simplify(K.subs(q,0)-D)==0 and sp.simplify((sp.diff(-sp.log(A)/2,q)*sp.diff(1+b*q,q)/K).subs(q,0)+a*b/(2*D))==0

class Tests(unittest.TestCase):
    def model(self,scale=1e6,m=1,l=0,a=.25,b=.25): return LinearEFT(a,b,m,l,scale)
    def test_shortlist(self): self.assertEqual(len(list(shortlisted())),12)
    def test_classes(self): self.assertEqual(benchmark()['sign_equivalence_classes'],6)
    def test_linear_classes(self): self.assertEqual(benchmark()['linear_prediction_classes_at_fixed_scale'],4)
    def test_symbolic(self): self.assertTrue(symbolic_check())
    def test_massless_shape(self): self.assertEqual(shape(0),(.5,1/3,1/3))
    def test_center_integral(self):
        for x in (1e-8,.01,.049,.05,.1,1,10,100): self.assertAlmostEqual(shape(x)[0],quad(lambda t:t*math.exp(-x*t),0,1,epsabs=1e-14)[0],places=13)
    def test_surface_integral(self):
        for x in (1e-8,.01,.049,.05,.1,1,10,100):
            f=quad(lambda t:t*math.exp(-x*(1-t))*(-math.expm1(-2*x*t))/(2*x),0,1,epsabs=1e-14)[0]
            self.assertAlmostEqual(shape(x)[1],f,places=13)
    def test_gradient_bound(self):
        for x in np.geomspace(1e-12,1e25,250): self.assertTrue(0<=shape(x)[2]<=1/3+1e-15)
    def test_large_x(self): self.assertAlmostEqual(shape(1e20)[2]*1e20,.5)
    def test_zero_source(self): self.assertEqual(em_sphere(self.model(),.1,0)['scalar_acceleration_outward_m_s2'],0)
    def test_invariant_sign(self):
        p=em_sphere(self.model(),.1,1e7); n=em_sphere(self.model(),.1,-1e7)
        self.assertEqual(p['scalar_acceleration_outward_m_s2'],-n['scalar_acceleration_outward_m_s2'])
    def test_field_redefinition(self):
        a=em_sphere(self.model(),.1,1e7); b=em_sphere(self.model(a=-.25,b=-.25),.1,1e7)
        self.assertEqual(a['scalar_acceleration_outward_m_s2'],b['scalar_acceleration_outward_m_s2']); self.assertEqual(a['q_center_linear'],-b['q_center_linear'])
    def test_mass_range(self): self.assertAlmostEqual(self.model().mass_eV*self.model().range_m,HC)
    def test_massless_range(self): self.assertIsNone(self.model(m=0,l=1).range_m)
    def test_yukawa_bound(self):
        for s in np.geomspace(1,MPL,50): self.assertLessEqual(self.model(s).yukawa_strength,1/3+1e-15)
    def test_massless_limit(self): self.assertAlmostEqual(self.model().yukawa_strength,1/3)
    def test_si_bound(self):
        for row in benchmark()['rows']: self.assertLessEqual(abs(row['scalar_acceleration_outward_m_s2']),row['linear_bound_m_s2']*(1+1e-8))
    def test_no_claim(self): self.assertEqual(benchmark()['empirically_validated'],0)
    def test_invalid_model(self):
        with self.assertRaises(ValueError): self.model(a=0)
    def test_invalid_shape(self):
        with self.assertRaises(ValueError): shape(float('nan'))
    def test_invalid_source(self):
        with self.assertRaises(ValueError): em_sphere(self.model(),0,1)
    def test_quartic_linear_degeneracy(self):
        a=em_sphere(self.model(l=0),.1,1e7); b=em_sphere(self.model(l=1),.1,1e7)
        self.assertEqual(a['scalar_acceleration_outward_m_s2'],b['scalar_acceleration_outward_m_s2'])
