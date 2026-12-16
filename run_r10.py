import json, sympy as s
from scipy.constants import c,G,mu_0
from r10_material_phases import aluminium,bfo_equilibrium,bfo_coefficients
from r10_maxwell import verify_electrovac,rn

def main():
    t,r,z,p,B=s.symbols('t r z phi B',positive=True); L=1+B**2*r**2/4
    g=s.diag(-L**2,L**2,L**2,r*r/L**2); F=s.zeros(4); F[1,3]=B*r/L**2; F[3,1]=-F[1,3]
    result={'Al':{str(T):aluminium(T) for T in (0,.6,.9,1.2,300)},'BFO':{axis:{str(E):bfo_equilibrium(300,E,axis) for E in (0,1e7,-1e7)} for axis in ('001','111')},
    'electrovac':{'RN_local_equations':verify_electrovac(*rn())['equations_verified'],'Melvin_local_equations':verify_electrovac(g,(t,r,z,p),F)['equations_verified'], 'domain_certified':False},
    'Melvin_scale_example':{'B_T':10,'r_m':2,'Lambda_minus_1':float(s.pi)*G*100*4/(mu_0*c**4),'note':'Ideal infinite cylindrical solution; local metric factor, not lift or realizable vehicle source.'}}
    print(json.dumps(result,indent=2,allow_nan=False))
if __name__=='__main__': main()
