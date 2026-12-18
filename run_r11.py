"""Reproduce R1.1 illustrative results, not experimental data."""
import json
from pathlib import Path
import sympy as s
from scipy.constants import electron_mass
from r11_bismuth import bands,effective_mass
from r11_scalar_action import verify,null_energy
from r11_signature import point_signature
from r09_covariant import geometry,planar_shift
from r10_maxwell import rn

def main():
    v=[1e5,2e5,5e5]; q=bands([1e7,2e7,3e7],v); t,x,y,z=s.symbols('t x y z',real=True); coords=(t,x,y,z); p=s.Symbol('p',real=True); g=s.diag(-1,1,1,1)
    F=s.zeros(4); F[0,1]=x; F[1,0]=-x
    off=verify(g,coords,F,x*x,p,1+p*p,p*p); b=s.Function('b')(y); warp=planar_shift(b,y); T=geometry(warp,coords)['required_T']
    result={'bismuth':{'gap_mev':15.3,'velocity_m_s_illustrative':v,'effective_mass_over_electron_mass':(effective_mass(v)/electron_mass).tolist(),'k_m_inverse':[1e7,2e7,3e7],'spectrum_mev':q['spectrum_mev'].tolist(),'group_velocity_m_s':q['group_velocity'].tolist()},'scalar_action':{'RN_zero_scalar_verified':verify(*rn(),0,p,1+p*p,p*p)['equations_verified'],'offshell_noether_residual':str(off['noether_residual']),'planar_null_energy':str(null_energy(warp,T,[1,b,0,1]))},'metric':{'flat':point_signature(g),'wrong_signature':point_signature(s.diag(-1,-1,-1,1)),'symbolic_domain_certified':False}}
    out=json.dumps(result,indent=2); print(out); Path(__file__).with_name('results_r11.json').write_text(out+'\n')
if __name__=='__main__': main()
