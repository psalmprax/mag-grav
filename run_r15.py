"""Reproduce R1.5 convergence benchmark (normalized G=c=1 units)."""
import json
from pathlib import Path
import numpy as np
from r15_spherical import Grid
from r14_initial_data import Profile
from r14_radial_wave import state

def main():
    ns=(100,200,400,800); zs=[Grid(n).evolve(.04,.8) for n in ns]
    rows=[]
    for n,z in zip(ns,zs):
        rows.append(dict(cells=n,spacing=4/n,steps=z['steps'],initial_mass=z['initial_mass'],max_mass_drift=float(max(abs(z['mass']-z['mass'][0]))),flux_residual=z['flux_residual'],peak_compactness=float(max(z['peak_compactness'])),final_center=float(z['q'][0])))
    errors=[float(max(abs(a['q']-b['q'][::2]))) for a,b in zip(zs,zs[1:])]
    g=Grid(400); a=1e-5; t=.6; z=g.evolve(a,t); ref=np.array([state(t,r,a)[0] for r in g.r]); weak=float(max(abs(z['q']-ref))/a)
    results=dict(scope='manufactured weak-field spherical massless scalar; no physical material calibration',amplitude=.04,time=.8,radius=4,rows=rows,successive_grid_field_errors=errors,observed_orders=[float(np.log2(x/y)) for x,y in zip(errors,errors[1:])],weak_field_relative_to_initial_amplitude_error=weak,initial_data_reference_mass=Profile(.04).reference(1),tests_total=354,tests_added=20)
    Path(__file__).with_name('results_r15.json').write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')
    print(json.dumps(results,indent=2))
if __name__=='__main__': main()
