"""MAG-GRAV: spin-force diagnostic and identifiability checks.
Reference: Nayak et al., Science Advances (2026), DOI 10.1126/sciadv.aeh0566.
Synthetic examples are NOT measured data. Uses ideal linear static force models.
Run with Python 3.10+; no external dependencies.
"""
from fractions import Fraction as Q
from itertools import product
import unittest
import json
from r02_verifier import rational, artifact_budget
from r01_consistency import G


def spin_force(delta_mu, gradient):
    """Signed axial dipole-force change, newtons; fixed moment approximation."""
    return rational(delta_mu)*rational(gradient)


def gradient_pair(f_plus, f_minus, gradient):
    """Return slope and even residual in delta F=delta_mu*gradient+offset.
    Offset is NOT identified as gravity; any gradient-even artifact is confounded.
    """
    fp,fm,d=map(rational,(f_plus,f_minus,gradient))
    if d<=0: raise ValueError('Gradient magnitude must be positive')
    return {'delta_mu_Am2':(fp-fm)/(2*d),'even_offset_N':(fp+fm)/2}


def weight_inertia_protocol(weight, accel_plus, accel_minus, applied_force, g=G):
    """Independent ideal weight and inertia estimates. Constant bias cancels in +/- force.
    Weight must already be corrected for nongravitational forces. A calibration force
    is external and for measurement only; this does not demonstrate propulsion.
    """
    w,ap,am,f,g=map(rational,(weight,accel_plus,accel_minus,applied_force,g))
    if g<=0 or f<=0 or ap<=am or w<0: raise ValueError('Invalid observations')
    mi=2*f/(ap-am); mg=w/g
    return {'mg_kg':mg,'mi_kg':mi,'mg_over_mi':mg/mi,'constant_accel_bias':(ap+am)/2}


def rank(rows):
    a=[list(map(rational,row)) for row in rows]
    if not a: return 0
    n=len(a[0])
    if any(len(row)!=n for row in a): raise ValueError('Ragged matrix')
    r=0
    for j in range(n):
        pivot=next((k for k in range(r,len(a)) if a[k][j]),None)
        if pivot is None: continue
        a[r],a[pivot]=a[pivot],a[r]
        v=a[r][j]; a[r]=[x/v for x in a[r]]
        for k in range(len(a)):
            if k!=r:
                v=a[k][j]; a[k]=[x-v*y for x,y in zip(a[k],a[r])]
        r+=1
        if r==len(a): break
    return r


def design_rank(gradients, gravity_signs, include_constant_artifact=True):
    """Columns: magnetic slope, gravity-dependent signal, constant artifact.
    Gravity reversal means reversing its projection on a test axis, not gravity itself.
    Real orientation-dependent artifacts can still mimic a gravity signal.
    """
    rows=[(d,s,1) if include_constant_artifact else (d,s) for d,s in product(gradients,gravity_signs)]
    return rank(rows)


class Tests(unittest.TestCase):
    def test_force(self): self.assertEqual(spin_force('1e-10',50),Q('5e-9'))
    def test_gradient_flip(self): self.assertEqual(spin_force('1e-10',-50),Q('-5e-9'))
    def test_pair(self):
        for mu,offset,d in product((0,Q('1e-10'),Q('-1e-10')),(0,Q('1e-9')),(10,100)):
            self.assertEqual(gradient_pair(mu*d+offset,-mu*d+offset,d),{'delta_mu_Am2':mu,'even_offset_N':offset})
    def test_even_artifact_not_identified(self): self.assertEqual(design_rank((-1,1),(1,)),2)
    def test_crossed_design(self): self.assertEqual(design_rank((-1,0,1),(-1,1)),3)
    def test_no_gradient_variation(self): self.assertEqual(design_rank((1,),(-1,1)),2)
    def test_weight_inertia(self):
        for mg,mi,bias,f in product((0,Q('0.9'),1),(Q('0.8'),1,2),(-2,0,3),(1,4)):
            r=weight_inertia_protocol(mg*G,bias+f/mi,bias-f/mi,f)
            self.assertEqual((r['mg_kg'],r['mi_kg'],r['constant_accel_bias']),(mg,mi,bias))
    def test_equal_ratios_ambiguous_free_fall(self):
        self.assertEqual(weight_inertia_protocol(G,1,-1,1)['mg_over_mi'],weight_inertia_protocol(G/2,2,-2,1)['mg_over_mi'])
    def test_artifact(self): self.assertEqual(artifact_budget('0.0001','1e-10',50,0,0,'5e-9')['unexplained_lower_N'],0)
    def test_invalid(self):
        with self.assertRaises(ValueError): gradient_pair(0,0,0)
        with self.assertRaises(ValueError): weight_inertia_protocol(1,1,1,1)


def summary():
    f=Q('5e-9'); m=Q('0.0001')
    return {'reference_force_N':float(f),'reference_resonator_mass_kg':float(m),'equivalent_weight_change_ug':float(f/G*10**9),'force_fraction_of_weight':float(f/(m*G)), 'magnetic_force_can_account_for_reference':True,'fixed_gravity_design_rank':design_rank((-1,1),(1,)), 'crossed_design_rank':design_rank((-1,0,1),(-1,1)), 'physical_gravity_modulation_demonstrated':False,'strict_isolation_propulsion_demonstrated':False}

if __name__=='__main__':
    result=unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(Tests))
    print(json.dumps(summary(),indent=2)); raise SystemExit(not result.wasSuccessful())
