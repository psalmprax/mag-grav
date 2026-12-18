import json
from pathlib import Path
import numpy as np
from r28_reflections import ReflectingRod
m=ReflectingRod(); d=m.ledger(0); rows=[m.ledger(float(t)) for t in np.linspace(0,300,301)]
errors={k:max(abs(a[k]-d[k]) for a in rows) for k in ('energy','momentum','invariant_mass')}
errors['center']=max(abs(a['center']-d['center']-a['time']*d['momentum']/d['energy']) for a in rows)
cycle=(m.fcycle+m.gcycle)/2; shift=(m.fcycle-m.gcycle)/2
sample=[m.ledger(float(t)) for t in np.linspace(1,1+cycle,241)]
result=dict(initial=d,after_load=m.ledger(1),final=m.ledger(300),max_errors=errors,cycle_time=cycle,cycle_shift=shift,cycles_in_300=300/cycle,minimum_sampled_length=min(a['length'] for a in sample),maximum_sampled_length=max(a['length'] for a in sample),max_free_pressure=max(abs(a[k]) for a in rows if a['time']>=m.finish for k in ('left_pressure','right_pressure')),selected=[m.ledger(t) for t in (0,1,3,3.3,4,6,6.3,7,9,12,30,300)])
Path('results_r28.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps({k:v for k,v in result.items() if k!='selected'},indent=2))
