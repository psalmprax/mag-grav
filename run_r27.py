import json, platform, numpy as np, scipy, sympy
from r27_radiation_rod import LoadedRod

def main():
    m=LoadedRod(); a=m.ledger(0); rows=[m.ledger(float(t)) for t in np.linspace(0,2.99,51)]; jumps=[m.interface(float(t)) for t in np.linspace(0,2.99,51)]
    result={'model':'finite hard-phase rod, incident/reflected null radiation, pre-far-end interaction only','parameters':m.__dict__,'initial':a,'final':rows[-1],'max_errors':{k:max(abs(d[k]-a[k]) for d in rows) for k in ('energy','momentum','invariant_mass')},'center_error':max(abs(d['center']-a['center']-a['momentum']/a['energy']*d['time']) for d in rows),'interface_errors':{k:max(abs(d[k]) for d in jumps) for k in ('energy_jump','momentum_jump','rest_flux_mismatch')},'local_convergence':[{'h':h,'error':max(map(abs,m.local_residual(.7,.47,h)))} for h in (.002,.001,.0005,.00025)],'environment':{'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__,'sympy':sympy.__version__},'samples':rows}
    with open('results_r27.json','w') as f: json.dump(result,f,indent=2); f.write('\n')
if __name__=='__main__': main()
