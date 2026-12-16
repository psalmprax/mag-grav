import json
from r21_recoil import Recoil,sample

def record(m,r):
    return dict(n=m.n,energy_initial=r['energy'][0].tolist(),energy_final=r['energy'][-1].tolist(),energy_error=r['energy_error'],momentum_error=r['momentum_error'],independent_force_error=r['force_error'],field_momentum_initial=float(r['field_momentum'][0]),field_momentum_final=float(r['field_momentum'][-1]),body_momentum_initial=float(r['body_momentum'][0]),body_momentum_final=float(r['body_momentum'][-1]),integrated_field_force=float(r['force_integral'][-1]),body_displacement=float(r['position'][-1]-r['position'][0]))
if __name__=='__main__':
    m=Recoil();out={'baseline':record(m,m.evolve(sample(m),3)),'refinement':[]}
    y=sample(m);y[-1]=0.;out['zero_total']=record(m,m.evolve(y,3))
    for n in (17,33,65,129):
        m=Recoil(n=n,contrast=1.5,coupling=2);out['refinement'].append(record(m,m.evolve(sample(m),3)))
    with open('results_r21.json','w') as f:json.dump(out,f,indent=2,allow_nan=False)
