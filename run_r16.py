"""Reproduce R1.6 numerical benchmarks; all data synthetic."""
import json
from pathlib import Path
import numpy as np
from r16_potential import PotentialGrid, flat_reference, initial_reference

def run():
    rows=[]
    for n in (100,200,400,800):
        g=PotentialGrid(n,mu=2,lam=20); z=g.evolve(.04,.6)
        rows.append(dict(cells=n,initial_mass=z['initial_mass'],max_mass_drift=float(max(abs(z['mass']-z['mass'][0]))),flux_residual=z['flux_residual'],peak_compactness=float(max(z['peak_compactness'])),initial_mass_error=abs(z['initial_mass']-initial_reference(1,.04,2,20))))
    g=PotentialGrid(600,mu=2); z=g.evolve(1e-5,.6); err=float(max(abs(z['q'][1:-1]-flat_reference(g.r,1e-5,2,.6)))/1e-5)
    a=PotentialGrid(400,mu=1,lam=0).evolve(.06,.5); b=PotentialGrid(400,mu=1,lam=20).evolve(.06,.5)
    result=dict(scope='normalized synthetic spherical canonical scalar field; no evidence of gravity control',benchmark=dict(amplitude=.04,mu=2,lam=20,time=.6),resolution=rows,weak_massive_relative_amplitude_error=err,quartic_comparison=dict(amplitude=.06,mu=1,time=.5,lambda0_mass=a['initial_mass'],lambda20_mass=b['initial_mass'],max_field_difference=float(max(abs(a['q']-b['q'])))),regression=dict(baseline=354,added=20,total=374),open_workstreams=14,scientific_blockers=4)
    Path(__file__).with_name('results_r16.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n'); print(json.dumps(result,indent=2))
if __name__=='__main__': run()
