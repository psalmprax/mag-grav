"""Finite hypothesis grammar and scope-aware evidence screen; no discovery claims.

Natural units: q=phi/M is dimensionless, M>0. A multiplies M_Pl^2 R/2,
f multiplies -F^2/4, V=M^4*(m2*q^2/2+lam*q^4/4). Canonical phi kinetic.
Only local coupling positivity and a chosen Jordan vacuum/potential policy are screened.
"""
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import product
import math, unittest
import numpy as np

@dataclass(frozen=True)
class Coupling:
    power: int
    coefficient: Q
    def __post_init__(self):
        if self.power not in (0,1,2) or not isinstance(self.coefficient,Q) or (self.power==0)!=(self.coefficient==0):
            raise ValueError('canonical rational coupling required')
    def minimum(self):
        # exact on closed q in [-1,1]
        a=self.coefficient
        return 1-abs(a) if self.power==1 else 1+min(Q(0),a)
    def slope_at_vacuum(self):
        return self.coefficient if self.power==1 else Q(0)
    def label(self):
        return '1' if self.power==0 else f'1+({self.coefficient})q^{self.power}'

def grammar():
    return [Coupling(0,Q(0))]+[Coupling(p,Q(a)) for p,a in product((1,2),('-2','-1','-1/4','1/4','1','2'))]

def screen(A,f,m2,lam):
    if not isinstance(A,Coupling) or not isinstance(f,Coupling) or not all(isinstance(v,Q) for v in (m2,lam)):
        raise ValueError('exact grammar inputs required')
    reasons=[]
    if A.minimum()<=0: reasons.append('nonpositive_curvature_coupling')
    if f.minimum()<=0: reasons.append('nonpositive_EM_kinetic_coupling')
    if m2<0: reasons.append('unstable_zero_field_vacuum')
    if lam<0: reasons.append('fails_Jordan_potential_boundedness_policy')
    return {'status':'rejected_by_policy' if reasons else 'passes_necessary_screen_only',
            'reasons':reasons,'A_min':str(A.minimum()),'f_min':str(f.minimum()),
            'linear_curvature_source':bool(A.slope_at_vacuum()),
            'linear_EM_source':bool(f.slope_at_vacuum()),
            'empirical_status':'not_mapped_to_experimental_observable',
            'discovery':False}

def search():
    out=[]
    for i,(A,f,V) in enumerate(product(grammar(),grammar(),[(Q(1),Q(0)),(Q(1),Q(1)),(Q(0),Q(1)),(Q(-1),Q(1)),(Q(1),Q(-1))]),1):
        out.append({'id':f'EFT-{i:04d}','A':A.label(),'f':f.label(),'m2':str(V[0]),'lambda':str(V[1]),**screen(A,f,*V)})
    return out

def microscope(prediction,scope):
    """Illustrative Gaussian combined-error 95% consistency, not official likelihood.
    Only exact Ti/Pt, Earth-source observable mapping accepted. Other scopes unassessed.
    """
    if scope!='MICROSCOPE_Ti_Pt_Earth_eta': return {'status':'not_applicable_or_mapping_missing'}
    if prediction is None: return {'status':'not_applicable_or_mapping_missing'}
    if isinstance(prediction,bool) or not math.isfinite(prediction): raise ValueError('finite prediction required')
    mean=-1.5e-15; sigma=math.hypot(2.3e-15,1.5e-15)
    z=(prediction-mean)/sigma
    return {'status':'inconsistent_with_approx_95pct_screen' if abs(z)>1.96 else 'not_excluded_by_this_screen', 'z':z,'interval':[mean-1.96*sigma,mean+1.96*sigma]}

def eta(ratio_a,ratio_b):
    """Exact Eotvos ratio for positive acceleration ratios (including large deviations)."""
    if not all(math.isfinite(x) and x>0 for x in (ratio_a,ratio_b)): raise ValueError('positive finite ratios')
    scale=max(ratio_a,ratio_b); a=ratio_a/scale; b=ratio_b/scale
    return 2*(a-b)/(a+b)

def target_budget(mass,reduction,energy):
    if not all(math.isfinite(x) for x in (mass,reduction,energy)) or mass<=0 or not 0<=reduction<1 or energy<0: raise ValueError('invalid budget')
    c=299792458; dm=mass*reduction
    return {'target_mass_kg':dm,'rest_energy_difference_J':dm*c*c,'target_weight_change_N_at_standard_g':dm*9.80665,
            'internal_energy_mass_equivalent_kg':energy/(c*c), 'internal_energy_fraction_of_rest_energy':energy/(mass*c*c)}

def design_matrix(rows):
    """Rows: phase marker, heating proxy, polarity, drift proxy. Intercept included.
    This is an idealized linear identifiability exercise, not a physical instrument model.
    """
    a=np.asarray(rows,dtype=float)
    if a.ndim!=2 or a.shape[1]!=4 or not np.isfinite(a).all() or len(a)<5: raise ValueError('at least five finite rows')
    return np.column_stack((np.ones(len(a)),a))

def estimate(rows,observed,sigma):
    X=design_matrix(rows); y=np.asarray(observed,dtype=float)
    if y.shape!=(len(X),) or not np.isfinite(y).all() or not math.isfinite(sigma) or sigma<=0: raise ValueError('invalid observations or noise')
    u,s,vt=np.linalg.svd(X,full_matrices=False)
    rank=int(np.sum(s>max(X.shape)*np.finfo(float).eps*s[0]))
    if rank!=5 or s[0]/s[-1]>1e8: return {'status':'unidentifiable_or_ill_conditioned','rank':rank}
    coef=vt.T@((u.T@y)/s); cov=(vt.T*(sigma/s)**2)@vt
    return {'status':'synthetic_identifiable','rank':rank,'coefficients':coef.tolist(),'phase_standard_error':float(np.sqrt(cov[1,1])),'condition_number':float(s[0]/s[-1])}

def example_designs():
    # Full factorial: idealized independent controllability, not asserted experimentally possible.
    good=list(product((0.,1.),(0.,1.),(-1.,1.),(-1.,1.)))
    bad=[(p,p,s,d) for p,h,s,d in good]
    beta=np.array([.02,.001,.04,.03,.01]); sigma=.002
    rng=np.random.default_rng(20261215)
    return {'confounded':estimate(bad,design_matrix(bad)@beta,sigma),
            'balanced':estimate(good,design_matrix(good)@beta+rng.normal(0,sigma,len(good)),sigma),
            'injected_phase_coefficient':float(beta[1]),'noise_sigma':sigma,'sample_count':len(good)}

class Tests(unittest.TestCase):
    def test_grammar(self): self.assertEqual(len(set(grammar())),13)
    def test_count(self): self.assertEqual(len(search()),845)
    def test_unique(self): self.assertEqual(len({(r['A'],r['f'],r['m2'],r['lambda']) for r in search()}),845)
    def test_screen_count(self): self.assertEqual(sum(r['status'].startswith('passes') for r in search()),147)
    def test_linear_min(self): self.assertEqual(Coupling(1,Q(-2)).minimum(),-1)
    def test_quadratic_min(self): self.assertEqual(Coupling(2,Q(2)).minimum(),1)
    def test_boundary_zero(self): self.assertEqual(Coupling(2,Q(-1)).minimum(),0)
    def test_invalid_coupling(self):
        with self.assertRaises(ValueError): Coupling(0,Q(1))
    def test_slope(self): self.assertEqual(Coupling(1,Q(1,4)).slope_at_vacuum(),Q(1,4))
    def test_quadratic_slope(self): self.assertEqual(Coupling(2,Q(1,4)).slope_at_vacuum(),0)
    def test_policy_reasons(self): self.assertEqual(len(screen(Coupling(1,Q(2)),Coupling(1,Q(-2)),Q(-1),Q(-1))['reasons']),4)
    def test_no_discovery(self): self.assertTrue(all(not r['discovery'] for r in search()))
    def test_microscope_null(self): self.assertEqual(microscope(0,'MICROSCOPE_Ti_Pt_Earth_eta')['status'],'not_excluded_by_this_screen')
    def test_microscope_large(self): self.assertTrue(microscope(.1,'MICROSCOPE_Ti_Pt_Earth_eta')['status'].startswith('inconsistent'))
    def test_scope(self): self.assertEqual(microscope(.1,'activated_magnetite')['status'],'not_applicable_or_mapping_missing')
    def test_missing(self): self.assertEqual(microscope(None,'MICROSCOPE_Ti_Pt_Earth_eta')['status'],'not_applicable_or_mapping_missing')
    def test_nonfinite(self):
        with self.assertRaises(ValueError): microscope(float('nan'),'MICROSCOPE_Ti_Pt_Earth_eta')
    def test_eta_large(self): self.assertAlmostEqual(eta(.1,1),-18/11)
    def test_eta_symmetry(self): self.assertEqual(eta(2,3),-eta(3,2))
    def test_eta_invalid(self):
        with self.assertRaises(ValueError): eta(0,1)
    def test_energy(self): self.assertAlmostEqual(target_budget(1000,.9,1e6)['rest_energy_difference_J'],900*299792458**2)
    def test_invalid_budget(self):
        with self.assertRaises(ValueError): target_budget(1000,1.2,0)
    def test_confounded(self): self.assertEqual(example_designs()['confounded']['rank'],4)
    def test_balanced(self): self.assertEqual(example_designs()['balanced']['rank'],5)
    def test_exact_fit(self):
        r=list(product((0.,1.),(0.,1.),(-1.,1.),(-1.,1.))); b=np.arange(5.)
        np.testing.assert_allclose(estimate(r,design_matrix(r)@b,.1)['coefficients'],b,atol=1e-12)
    def test_noise(self): self.assertAlmostEqual(example_designs()['balanced']['phase_standard_error'],.001)
    def test_bad_rows(self):
        with self.assertRaises(ValueError): design_matrix([[1,2]])
    def test_bad_sigma(self):
        with self.assertRaises(ValueError): estimate(list(product((0.,1.),(0.,1.),(-1.,1.),(-1.,1.))),[0]*16,0)
