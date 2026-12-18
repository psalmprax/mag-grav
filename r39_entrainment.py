"""Galilean two-component entrainment and leading-order GR current benchmarks.
Synthetic continuum parameters; no calibrated superconducting or plasma apparatus.
"""
import math
import unittest
import numpy as np
import sympy as sp
from r38_rotation import G, C, axis_drag, drag_integral


def _masses(m1,m2):
    if not all(math.isfinite(x) and 0<x<1e12 for x in (m1,m2)):
        raise ValueError('positive finite component masses in supported range required')
    return m1+m2, m1*m2/(m1+m2)


def entrainment(m1,m2,d,v1,v2):
    """K=1/2 v^T M v; row sums fixed by Galilean invariance.
    d is a lumped entrainment mass, not a new gravitational charge.
    Velocities are phase velocities of co-spatial homogeneous neutral fluids.
    """
    mt,mu=_masses(m1,m2)
    if not math.isfinite(d) or abs(d)>1e12 or mu-d <= 1e-10*mu:
        raise ValueError('strict positive relative stiffness required')
    if not all(math.isfinite(v) and abs(v)<=.01*C for v in (v1,v2)):
        raise ValueError('slow velocity domain required')
    V=(m1*v1+m2*v2)/mt; w=v1-v2
    M=np.array([[m1-d,d],[d,m2-d]])
    j=M@np.array([v1,v2]); p=m1*v1+m2*v2
    K=.5*mt*V**2+.5*(mu-d)*w**2
    return {'matrix':M,'component_currents':j,'total_current':p,'K':K,
            'bulk_velocity':V,'relative_velocity':w,'relative_stiffness':mu-d,
            'matrix_energy':float(.5*np.array([v1,v2])@j)}


def symbolic_identities():
    m1,m2,d,v1,v2,u=sp.symbols('m1 m2 d v1 v2 u',real=True)
    M=sp.Matrix([[m1-d,d],[d,m2-d]]); v=sp.Matrix([v1,v2]); one=sp.ones(2,1)
    K=lambda x:(x.T*M*x)[0]/2
    P=m1*v1+m2*v2; mt=m1+m2; mu=m1*m2/mt
    return {k:sp.factor(e) for k,e in {
       'total_current':(one.T*M*v)[0]-P,
       'boost_energy':K(v+u*one)-K(v)-u*P-mt*u*u/2,
       'relative_decomposition':K(v)-P*P/(2*mt)-(mu-d)*(v1-v2)**2/2,
       'determinant':M.det()-mt*(mu-d),
       'relative_current_change':(one.T*M*v).diff(d)[0]
    }.items()}


def paired_axis(J,R1,R2,z):
    """Opposite angular momenta +J,-J at distinct radii; stable axis difference.
    Leading-order weak-field current kernel only; no supporting material model.
    """
    if not all(math.isfinite(x) for x in (J,R1,R2,z)) or not (1e-6<=R1<=1e6 and 1e-6<=R2<=1e6) or abs(z)>1e12 or abs(J)>1e15:
        raise ValueError('unsupported geometry or angular momentum')
    a=math.hypot(R1,z); b=math.hypot(R2,z)
    # b-a=(R2²-R1²)/(a+b), avoiding far-field cancellation.
    diff=(R2-R1)*(R2+R1)/(a+b)
    kernel=diff*(a*a+a*b+b*b)/(a**3*b**3)
    return 2*G*J/C**2*kernel


def benchmark():
    # Arbitrary low-speed mathematical reference; not calibrated material parameters.
    m1,m2=2.,3.; mt,mu=_masses(m1,m2); v1,v2=.03,-.01
    rows=[]
    for fraction in [0,.25,.5,.75,.9,.99]:
        x=entrainment(m1,m2,mu*fraction,v1,v2)
        counter=entrainment(m1,m2,mu*fraction,.03,-.02)
        rows.append({'entrainment_fraction':fraction,'component_currents_kg_m_s':x['component_currents'].tolist(),
          'total_current_kg_m_s':x['total_current'],'relative_stiffness_kg':x['relative_stiffness'],
          'kinetic_J':x['K'],'counterflow_energy_J':counter['K'],
          'counterflow_total_current_kg_m_s':counter['total_current'],
          'co_spatial_axis_drag_rad_s':axis_drag(mt,1.,x['bulk_velocity'],0.)})
    J=.03; r1,r2=1.,2.
    pairs=[]
    for z in [0.,1.,2.,10.,100.,1e4,1e8]:
        stable=paired_axis(J,r1,r2,z)
        plain=axis_drag(1.,r1,J/r1,z)+axis_drag(1.,r2,-J/r2,z)
        numeric=None
        if z<=10:
            numeric=float((drag_integral(1.,r1,J/r1,[0,0,z])+drag_integral(1.,r2,-J/r2,[0,0,z]))[2])
        pairs.append({'z_m':z,'paired_drag_rad_s':stable,'direct_difference_rad_s':plain,'quadrature_rad_s':numeric})
    return {'scope':'synthetic co-spatial neutral-fluid and distinct-radius current benchmarks; no new gravity coupling',
       'masses_kg':[m1,m2],'phase_velocities_m_s':[v1,v2], 'entrainment':rows,
       'paired_currents':pairs,'paired_total_angular_momentum':0.,
       'symbolic_residuals':{k:str(v) for k,v in symbolic_identities().items()}}


class TestEntrainment(unittest.TestCase):
    def test_symbolic(self): self.assertTrue(all(x==0 for x in symbolic_identities().values()))
    def test_row_sums(self): np.testing.assert_allclose(entrainment(2,3,.8,.03,-.01)['matrix'].sum(axis=1),[2,3])
    def test_component_changes(self):
        a=entrainment(2,3,0,.03,-.01); b=entrainment(2,3,1,.03,-.01)
        self.assertFalse(np.allclose(a['component_currents'],b['component_currents']))
        self.assertAlmostEqual(a['total_current'],b['total_current'])
    def test_energy_forms(self):
        for d in [-3,0,.8,1.19]:
            x=entrainment(2,3,d,.03,-.01); self.assertAlmostEqual(x['K'],x['matrix_energy'],places=14)
    def test_boost(self):
        x=entrainment(2,3,.8,.03,-.01); y=entrainment(2,3,.8,.13,.09)
        self.assertAlmostEqual(y['K']-x['K'],.1*x['total_current']+.5*5*.1**2)
    def test_counterflow(self):
        x=entrainment(2,3,.8,.03,-.02); self.assertAlmostEqual(x['total_current'],0); self.assertGreater(x['K'],0)
    def test_bulk_inertia(self):
        for d in [0,.9,1.19]: self.assertAlmostEqual(entrainment(2,3,d,.1,.1)['K'],.025)
    def test_stability(self):
        for d in [1.2,1.3,float('nan')]:
            with self.assertRaises(ValueError): entrainment(2,3,d,.01,.02)
    def test_invalid(self):
        for args in [(0,3,0,0,0),(2,3,0,C,0),(2,3,0,float('inf'),0)]:
            with self.assertRaises(ValueError): entrainment(*args)
    def test_positive_eigenvalues(self): self.assertTrue(np.all(np.linalg.eigvalsh(entrainment(2,3,1.19,0,0)['matrix'])>0))
    def test_pair_zero_equal_radius(self): self.assertEqual(paired_axis(.03,1,1,0),0)
    def test_pair_reversal(self): self.assertAlmostEqual(paired_axis(.03,1,2,1)/(-paired_axis(.03,2,1,1)),1,places=14)
    def test_pair_axis_symmetry(self): self.assertEqual(paired_axis(.03,1,2,3),paired_axis(.03,1,2,-3))
    def test_pair_quadrature(self):
        for row in benchmark()['paired_currents'][:4]: self.assertAlmostEqual(row['quadrature_rad_s']/row['paired_drag_rad_s'],1,places=10)
    def test_pair_far_field(self):
        J=.03; z=1e8; expected=3*G*J*(4-1)/(C*C*z**5)
        self.assertAlmostEqual(paired_axis(J,1,2,z)/expected,1,places=12)
    def test_pair_far_scaling(self): self.assertAlmostEqual(paired_axis(.03,1,2,1e6)/paired_axis(.03,1,2,2e6),32,places=8)
    def test_pair_invalid(self):
        with self.assertRaises(ValueError): paired_axis(.03,0,2,1)
    def test_benchmark(self):
        b=benchmark(); self.assertEqual(len(b['entrainment']),6)
        self.assertTrue(all(x['total_current_kg_m_s']==b['entrainment'][0]['total_current_kg_m_s'] for x in b['entrainment']))

if __name__=='__main__':
    import json
    print(json.dumps(benchmark(),indent=2,allow_nan=False))
