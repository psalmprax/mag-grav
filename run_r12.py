"""Reproducible mathematical benchmarks, not experimental data."""
import json
from pathlib import Path
import sympy as s
from r12_nonminimal import verify_nonminimal,planar_curvature_benchmark
from r12_domain import certify_metric
from r09_covariant import planar_shift

def main():
    t,x,y,z=s.symbols('t x y z',real=True); p=s.Symbol('p',real=True); g=s.diag(-1,1,1,1)
    q=verify_nonminimal(g,(t,x,y,z),s.zeros(4),t-z,p,1-4*s.pi*p**2)
    r={'local_flat_nonconstant_scalar':{k:str(v) for k,v in q.items()},'positive_A_region':'abs(t-z) < 1/sqrt(4*pi), geometrized units; no global localized solution', 'planar_transverse_coupling':{k:str(v) for k,v in planar_curvature_benchmark().items()}, 'metric_boxes':{'regular':certify_metric(s.diag(-1,x,1,1),{x:(1,2)}),'signature_change':certify_metric(s.diag(-1,x,1,1),{x:(-1,2)}),'planar':certify_metric(planar_shift(y,y),{y:(s.Rational(-1,2),s.Rational(1,2))})}}
    out=json.dumps(r,default=str,indent=2); print(out); Path(__file__).with_name('results_r12.json').write_text(out+'\n')
if __name__=='__main__': main()
