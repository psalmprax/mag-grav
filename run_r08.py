import json
from r08_materials import MATERIALS,enumerate_pairs
from r08_laminate import Layer,response
from r08_geometry import lower_bound,tapered_integral,energy_magnitude,alcubierre_density,screen_eulerian_density
from r07_warp import radial_integral
from dataclasses import asdict
import numpy as np
R,d,v=2,.5,100
base=energy_magnitude(radial_integral(R,d),v)
bound=energy_magnitude(lower_bound(R,d),v)
profiles=[]
for edge in (.5,.1,.05,.01,.001):
    value=energy_magnitude(tapered_integral(R,d,edge),v)
    profiles.append({'edge_fraction':edge,'negative_energy_magnitude_J':value,'reduction_vs_quintic_pct':100*(1-value/base)})
density=alcubierre_density(R,d,v,R+d/2,np.pi/2)
print(json.dumps({'materials':{k:asdict(m) for k,m in MATERIALS.items()},'pairs':enumerate_pairs(),'laminate':{'units':'dimensionless illustrative coefficients, not calibrated materials','response':response([Layer(.5,2,1,piezo=1),Layer(.5,4,2,magnetostrictive=2)],.4,.8)},'warp':{'R_m':R,'wall_m':d,'v_m_s':v,'quintic_negative_energy_magnitude_J':base,'lower_bound_J':bound,'profiles':profiles,'quintic_midwall_equator_density_J_m3':density,'source_screen':screen_eulerian_density(density)},'physical_mechanisms_validated':0},indent=2,allow_nan=False))
