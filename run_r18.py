"""Reproducible normalized synthetic benchmarks, no experimental data."""
import json
from pathlib import Path
import numpy as np
from r18_scalar_em import ScalarEM,homogeneous_exact

def main():
    m=ScalarEM(64,coupling=1.5,mu=.5,lam=.2)
    r=m.evolve(m.initial(a=.5*np.cos(m.x),d=.4*np.sin(2*m.x)),2)
    out={'scope':'1D periodic flat spacetime; normalized units; no material calibration or gravitational evolution','exchange':{'scalar_initial':float(r['scalar'][0]),'scalar_final':float(r['scalar'][-1]),'em_initial':float(r['em'][0]),'em_final':float(r['em'][-1]),'max_energy_drift':r['energy_error'],'max_displacement_integral_drift':r['displacement_error']},'refinement':[]}
    for n in (32,64,128,256):
        m=ScalarEM(n,coupling=1.5,mu=.5,lam=.2)
        y=m.initial(q=.1*np.cos(m.x),p=.03*np.sin(2*m.x),a=.5*np.cos(m.x+.4),d=.4*np.sin(2*m.x+.2))
        z=m.evolve(y,1.1); out['refinement'].append({'cells':n,'momentum_estimate_drift':z['momentum_estimate_drift'],'energy_drift':z['energy_error']})
    g=1.5; d=.7;t=1.3;m=ScalarEM(16,coupling=g,mu=0);z=m.evolve(m.initial(d=d),t);a=homogeneous_exact(g,d,t)
    out['homogeneous']={'q':a[0],'p':a[1],'a':a[2],'max_error':float(np.max(abs(z['state'][-1].reshape(4,m.n)-np.array([*a,d])[:,None])))}
    Path(__file__).with_name('results_r18.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
