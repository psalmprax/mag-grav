import json
from r20_boundary import BoundaryEM,pulse
import numpy as np

def main():
    out={}
    for key in ('outgoing','material'):
        records=[]
        for n in (80,160,320):
            kw={} if key=='outgoing' else {'base':tuple(2+np.tanh((np.linspace(0,8,n+1)-4)/.6))}
            m=BoundaryEM(n,coupling=0,**kw); r=m.evolve(pulse(m,center=6 if key=='outgoing' else 2),4,cut=n//2)
            records.append(dict(n=n,energy_initial=float(r['energy'][0].sum()),energy_final=float(r['energy'][-1].sum()),escaped=r['escaped'][-1].tolist(),energy_error=r['balance_error'],cut_error=r['cut_error'],momentum_initial=float(r['momentum'][0]),momentum_final=float(r['momentum'][-1]),momentum_transfers=r['momentum_transfers'][-1].tolist(),momentum_error=r['momentum_error']))
        out[key]=records
    m=BoundaryEM(80,coupling=2,lam=.4);r=m.evolve(m.initial(q=.2*np.sin(m.x),p=.1*np.cos(m.x),ay=np.sin(m.x),dy=.1,az=.1*np.cos(m.x),dz=.2),.5,cut=35)
    out['coupled']={k:r[k] for k in ('balance_error','cut_error','momentum_error')}
    with open('results_r20.json','w') as f:json.dump(out,f,indent=2,allow_nan=False)
if __name__=='__main__': main()
