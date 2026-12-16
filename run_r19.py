"""Synthetic coupled Bianchi I benchmark, no measured material parameters."""
import json
from pathlib import Path
import numpy as np
from r19_bianchi import BianchiEM,symbolic_identities

def main():
    m=BianchiEM(coupling=1.2,mu=.5,lam=.2,electric=.2,magnetic=.07); y=m.initial(q=.7,p=.03); z=m.evolve(y,1.5,rtol=1e-12); v=z['state']; rho=z['rho'];
    result={'scope':'homogeneous Bianchi I, normalized units; no localized source, no material calibration or vehicle','parameters':m.__dict__,'initial_q':.7,'symbolic_identities':[str(x) for x in symbolic_identities()], 'history':[{'time':float(z['time'][i]),'q':float(v[i,6]),'scale_x':float(np.exp(v[i,0])),'scale_y':float(np.exp(v[i,1])),'H_x':float(v[i,3]),'H_y':float(v[i,4]),'rho':float(rho[i]),'electric':float(z['electric'][i]),'magnetic':float(z['magnetic'][i])} for i in (0,25,50,75,100)],'max_constraint':z['max_constraint'],'max_continuity':z['max_continuity'],'tolerance_refinement':[]}
    b=BianchiEM(electric=.3,magnetic=.1,mu=2,lam=2); y=b.initial(q=.5,p=.1)
    for tol in (1e-5,1e-8,1e-11):
        a=b.evolve(y,2,rtol=tol);result['tolerance_refinement'].append({'rtol':tol,'max_constraint':a['max_constraint']})
    Path(__file__).with_name('results_r19.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
