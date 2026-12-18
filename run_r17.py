"""Reproduce R1.7 synthetic results; no observational data."""
import json
from pathlib import Path
import numpy as np
from r17_frames import FrameGrid, initial_constraint_error

def main():
    g=FrameGrid(400,beta=1,mu=2,lam=10)
    results={'scope':'normalized synthetic spherical scalar-tensor model, no material or EM coupling', 'initial_constraint':[], 'slices':[]}
    for n in (200,400,800,1600):
        results['initial_constraint'].append({'cells':n,'max_residual':initial_constraint_error(FrameGrid(n,beta=.8,mu=2,lam=10),.04)})
    for t in (0,.2,.4,.6):
        z=g.evolve_frames(.04,t); j=z['jordan']
        results['slices'].append({'time':t,'min_A':float(min(j['A'])),'max_A':float(max(j['A'])),'min_local_jordan_mass':float(min(j['m_ms'])),'outer_jordan_mass':float(j['m_ms'][-1]),'outer_einstein_mass':float(z['mass'][-1]),'max_outer_mass_drift':float(max(abs(z['mass']-z['mass'][0]))),'min_radius_derivative':float(min(j['radius_r']))})
    Path(__file__).with_name('results_r17.json').write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')
if __name__=='__main__': main()
