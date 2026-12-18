import json
import numpy as np
from scipy.integrate import quad
from r14_initial_data import Profile,symbolic_constraint
from r14_radial_wave import energy,outward_power
p=Profile(.05,.7); x=np.linspace(0,2,201)
q=p.solve(x); ref=np.array([p.reference(t) for t in x]); coarse=p.solve(x,1e-5)
e0=energy(0,.05); times=[0,.5,1,1.5,2,3,5]; values=[energy(t,.05) for t in times]; r=1.2; t0=.3; t1=1.4
flux=quad(lambda t:outward_power(t,r,.05),t0,t1,epsabs=1e-12)[0]
out=dict(scope='manufactured dimensionless Einstein-scalar initial data and separate flat-space wave benchmark; no material-gravity or vehicle predictions',initial_data=dict(amplitude=p.amplitude,mu=p.mu,adm_mass_over_R=q['adm_mass_scaled'],flat_mass_over_R=p.flat_mass(),sampled_max_compactness=float(max(q['compactness'])),analytic_compactness_upper=q['compactness_upper'],analytic_upper_exact_fraction=str(p.compactness_upper()),max_mass_error_coarse=float(max(abs(coarse['M']-ref))),max_mass_error_fine=float(max(abs(q['M']-ref))),curvature_identity=str(symbolic_constraint()),radii=x.tolist(),mass_over_R=q['M'].tolist()),flat_wave=dict(amplitude=.05,initial_energy=e0,times=times,total_energies=values,max_energy_drift=float(max(abs(np.array(values)-e0))),fixed_ball_radius=r,start_time=t0,end_time=t1,energy_change=energy(t1,.05,r)-energy(t0,.05,r),integrated_outward_flux=flux,energy_flux_residual=energy(t1,.05,r)-energy(t0,.05,r)+flux))
with open('results_r14.json','w') as f: json.dump(out,f,indent=2,allow_nan=False)
print(json.dumps({**out,'initial_data':{k:v for k,v in out['initial_data'].items() if k not in ('radii','mass_over_R')}},indent=2))
