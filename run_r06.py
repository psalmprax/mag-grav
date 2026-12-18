"""Deterministic reduced-model benchmarks; no laboratory observations."""
import json
import numpy as np
from scipy.constants import c
from r06_nv_kinetics import cycle
from r06_magnetite import spectrum,cluster,MEV,MUB
from r05_manybody import equilibrium
from r06_openquantum import gibbs,evolve,thermal_jumps
from r06_closed import simulate

def main():
    p=cycle([1/3]*3+[0]*4,19.1,10,5)
    H=np.diag([0,1e8]); g=gibbs(H,.001); r=evolve(np.diag([1,0]),H,thermal_jumps(H,.001,1e8),1e-6)
    s=spectrum(); eig=np.linalg.eigvalsh(cluster()[0].toarray()/MEV)
    e1=spectrum(B=.001)[0]; m=-(e1-s[0])*MEV/.001/MUB
    out={'nv_after_pump_dark_populations':p.tolist(),'nv_pump_per_us':19.1,'nv_pump_us':10,'nv_dark_us':5,'thermal_relaxation_max_abs_error':float(np.max(abs(r-g))),'magnetite_cluster_dimension':len(s),'magnetite_spectrum_max_abs_error_meV':float(max(abs(s-eig))),'magnetite_ground_multiplicity':int(np.count_nonzero(np.isclose(s,s[0],atol=1e-10))),'magnetite_model_ground_moment_muB':float(m),'cluster_thermal_equilibrium_120K_1T':equilibrium(*cluster(B=1),120),'closed_internal_actuator':simulate(initial=(0,1.3,0,0,0,1)),'mass_equivalent_1J_kg':1/c**2}
    print(json.dumps(out,indent=2,allow_nan=False))
if __name__=='__main__': main()
