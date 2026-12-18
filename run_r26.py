"""Reproducible free-boundary continuum benchmarks."""
import json, math
import numpy as np
from r26_elastic import Rod

def main():
    rod=Rod(amplitude=.6)
    d=rod.ledger(0)
    # Boost the complete rod into its zero-total-momentum frame.
    b=-math.atanh(d['momentum']/d['energy'])
    rest=Rod(amplitude=.6,rapidity=b)
    rows=[rest.ledger(float(t)) for t in np.linspace(0,6,25)]
    base=rows[0]
    r=Rod(amplitude=.5); e=r.state(.27,.43)
    out=dict(rapidity=b,parameters=dict(length=1,amplitude=.6),samples=rows,
             max_energy_error=max(abs(z['energy']-base['energy']) for z in rows),
             max_momentum_error=max(abs(z['momentum']-base['momentum']) for z in rows),
             max_center_error=max(abs(z['center']-base['center']-base['momentum']/base['energy']*z['time']) for z in rows),
             min_length=min(z['length'] for z in rows),max_length=max(z['length'] for z in rows),
             max_abs_boundary_pressure=max(abs(rest.at_time(z['time'],s)['pressure']) for z in rows for s in (0,1)),
             local_residuals=[dict(dt=h,dx=h/2,residual=r.local_residual(e['t'],e['x'],h,h/2)) for h in (.002,.001,.0005,.00025)])
    with open('results_r26.json','w') as f: json.dump(out,f,indent=2,allow_nan=False)
    print(json.dumps({k:v for k,v in out.items() if k!='samples'},indent=2))
if __name__=='__main__': main()
