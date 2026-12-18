"""Reproduce the local-field synthetic benchmarks."""
import json, math
from pathlib import Path
import numpy as np
from r35_local import Model,probe_acceleration,C

def run():
    results={}
    for q0 in (0.,.7):
        m=Model(n=256,q0=q0); r=m.evolve(m.initial(width=1.5),tmax=8.)
        p=r.pop('final_state')[0]; grad=(np.roll(p,-1)-np.roll(p,1))/(2*m.h)
        peak=float(np.max(abs(grad))); target=.9*9.80665; length=.1
        results[str(q0)]={**r,'peak_phi':max(z['max_phi'] for z in r['records']),'final_max_abs_gradient':peak,'example_probe_acceleration_abs':abs(probe_acceleration(peak,1e-18,1.,length)),'required_abs_beta_field_scale_for_target':target*length/(C*C*peak) if peak else None}
    convergence=[]
    for n in (64,128,256,512):
        m=Model(n=n,g=0); k=2*np.pi/m.L; om=math.sqrt(m.K/m.J+m.cmat**2*k*k); d=math.sqrt(m.K/m.J+4*m.cmat**2/m.h**2*math.sin(math.pi/n)**2); convergence.append({'n':n,'continuum_frequency_error':abs(om-d)})
    nonlinear=[]
    for n in (64,128,256,512):
        m=Model(n=n,q0=.7); r=m.evolve(m.initial(width=1.5),tmax=8.)
        nonlinear.append({'n':n,'final_center_phi':float(r['final_state'][0,n//2]),'final_max_phi':r['records'][-1]['max_phi']})
    return {'nonlinear_refinement':nonlinear,'scope':'synthetic 1D periodic two-field model; no magnetite calibration or backreaction','material_speed_over_c':.35,'scalar_speed_over_c':1.,'cases':results,'dispersion_convergence':convergence,'probe_assumptions':'weak stationary test-body conformal force; arbitrary beta*field_scale=1e-18, length=.1 m; not a prediction of vehicle weight or acceleration'}
if __name__=='__main__':
    data=run(); Path(__file__).with_name('results_r35.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n');
    for k,v in data['cases'].items(): print(k,{a:b for a,b in v.items() if a!='records'})
    print(data['dispersion_convergence'])
