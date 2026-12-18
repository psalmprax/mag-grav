"""Prespecified contrast, bounded calibration, CSV ingestion. SI units.
Noise covariance is supplied/assumed, not inferred from real laboratory data.
Calibration errors are conservative force-equivalent row-wise bounds.
"""
import csv,io
import numpy as np
from r04_inference import fit
import unittest
FIELDS=('gradient_T_m','gravity_projection','activation','force_N','sigma_N','gradient_error_T_m','force_calibration_bound_N','other_bound_N')

def load_csv(path):
    with open(path,newline='',encoding='utf-8') as f: return parse_csv(f)

def parse_csv(f):
    reader=csv.DictReader(f)
    if tuple(reader.fieldnames or ())!=FIELDS: raise ValueError('CSV schema mismatch')
    rows=[]
    for row in reader:
        if None in row or any(row[k] is None for k in FIELDS): raise ValueError('malformed row')
        try: rows.append([float(row[k]) for k in FIELDS])
        except (ValueError,TypeError) as e: raise ValueError('non-numeric row') from e
    a=np.asarray(rows,float)
    if a.ndim!=2 or len(a)<5 or not np.all(np.isfinite(a)): raise ValueError('finite nonempty dataset required')
    if np.any(np.abs(a[:,1])>1) or not np.all(np.isin(a[:,2],[0,1])) or np.any(a[:,4]<=0) or np.any(a[:,5:]<0): raise ValueError('invalid physical fields')
    return a

def estimate(a,moment_bound_Am2,common_noise_N=0,confidence=.95):
    a=np.asarray(a,float)
    if a.ndim!=2 or a.shape[1]!=8 or len(a)<5 or not np.all(np.isfinite(a)) or np.any(np.abs(a[:,1])>1) or not np.all(np.isin(a[:,2],[0,1])) or np.any(a[:,4]<=0) or np.any(a[:,5:]<0): raise ValueError('invalid measurements')
    if not np.all(np.isfinite([moment_bound_Am2,common_noise_N])) or min(moment_bound_Am2,common_noise_N)<0: raise ValueError('invalid bounds')
    d,g,on,y,s,db,cal,other=a.T
    # Separate baseline and activated magnetic slopes; gravity-like activation projection.
    X=np.column_stack([np.ones(len(a)),d,g,on,d*on,g*on]); C=np.diag(s*s)+common_noise_N**2*np.ones((len(a),len(a)))
    bounds=moment_bound_Am2*db+cal+other
    r=fit(X,y,C,bounds,[0,0,0,0,0,1],confidence=confidence)
    return {k:v for k,v in r.items() if k not in ('weights','coefficients')}

def synthetic():
    from itertools import product
    rows=[]
    for d,g,on in product((-10,0,10),(-1,1),(0,1)):
        y=1e-9+2e-10*d+3e-10*g+1e-9*on+1e-10*d*on+5e-9*g*on
        rows.append([d,g,on,y,1e-9,.1,1e-10,2e-10])
    return np.array(rows)

class Tests(unittest.TestCase):
    def test_recover(self):
        r=estimate(synthetic(),3e-10); self.assertAlmostEqual(r['estimate'],5e-9,places=18); self.assertTrue(r['excludes_zero'])
    def test_calibration(self):
        a=synthetic(); a[:,6]=1e-8; self.assertFalse(estimate(a,3e-10)['excludes_zero'])
    def test_confounded(self):
        a=synthetic(); a[:,1]=1
        with self.assertRaises(ValueError): estimate(a,3e-10)
    def test_csv_roundtrip(self):
        s=io.StringIO(); w=csv.writer(s); w.writerow(FIELDS); w.writerows(synthetic()); s.seek(0); np.testing.assert_array_equal(parse_csv(s),synthetic())
    def test_bad_csv(self):
        with self.assertRaises(ValueError): parse_csv(io.StringIO('foo,bar\n1,2\n'))
    def test_bad_bound(self):
        with self.assertRaises(ValueError): estimate(synthetic(),-1)
