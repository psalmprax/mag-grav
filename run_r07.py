import json
from r07_trimeron import thermal,trajectory
from r07_field import simulate
from r07_certificate import bracket
import numpy as np
r=trajectory([.1,.2],[0,0],[0,0,1,0,0,0]); f=simulate(initial=(0,0,.5,0,0,0,.4,0)); lo,hi=bracket([[0,1],[1,1]],steps=40)
out={'trimeron':{'thermal_125K_charge':thermal([.1,.2],125)['charge'].tolist(),'norm_error':r['norm_error'],'energy_error_meV':r['energy_error_meV'],'max_distortion_change':float(np.max(abs(r['q']-r['q'][0])))},'scalar_field_dimensionless':{'peak_body_momentum':float(np.max(abs(f['body_p']))),'momentum_error':f['momentum_error'],'energy_error':f['energy_error'],'initial_total_momentum':float(f['total_p'][0])},'certificate':{'lower':str(lo),'upper':str(hi),'width':float(hi-lo)}}
from r07_warp import eulerian_energy
from scipy.constants import c
E=eulerian_energy(2,.5,100)
out['warp_prescribed_metric']={'inner_radius_m':2,'wall_thickness_m':.5,'coordinate_speed_m_s':100,'eulerian_volume_energy_J':E,'mass_equivalent_kg':E/c**2}
with open('results_r07.json','w') as file: json.dump(out,file,indent=2)
print(json.dumps(out,indent=2))
