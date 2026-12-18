"""Reproduce R2.5 numerical evidence; no measured material parameters."""
import json
from pathlib import Path
from r24_enclosure import State, Mirror, Photon, evolve as free_evolve
from r25_bound import Spring, evolve, static_cavity

def main():
    z=State(Mirror(-1,-.3,10),Mirror(1,0,10),(Photon(0,.3,1),))
    sp=Spring(2,2)
    results={}
    for tag,k in [('free',0),('bound',2)]:
        a=evolve(z,Spring(k,2),15)
        results[tag]={key:value for key,value in a.items() if key not in ('state','samples','events')}
        results[tag]['events']=len(a['events'])
        results[tag]['final_length']=a['state'].right.x-a['state'].left.x
        results[tag]['initial_total_momentum']=z.ledger()[1]
        results[tag]['final_photon_energy']=a['state'].photons[0].e
    results['static']=static_cavity(Spring(3,2),.8,20,.6)
    results['refinement'] = []
    for rtol,atol,step in [(1e-5,1e-7,.5),(1e-8,1e-10,.2),(1e-11,1e-13,.05)]:
        a=evolve(z,sp,15,rtol=rtol,atol=atol,max_step=step)
        results['refinement'].append(dict(rtol=rtol,atol=atol,max_step=step,energy_error=a['max_energy_error'],center_defect=a['max_center_defect'],corrected_center_error=a['max_corrected_center_error']))
    Path(__file__).with_name('results_r25.json').write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')
    print(json.dumps(results,indent=2))
if __name__=='__main__': main()
