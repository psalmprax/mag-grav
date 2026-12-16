import json
import numpy as np
import sympy as s
from r13_evolution import Model,symbolic_constraint_identity
from r13_null import integrated
m=Model(2,.4,.01); y0=m.initial(.2,.3)
results=[]
ref=m.evolve(y0,3,1e-12,1e-14)[1]
for tol in [1e-6,1e-9,1e-12]:
    t,y,c=m.evolve(y0,3,tol,tol*.01)
    results.append(dict(rtol=tol,max_constraint_residual=float(max(abs(c))),max_difference_vs_tight=float(np.max(abs(y-ref))),final_state=y[-1].tolist()))
x=s.Symbol('lambda',real=True)
out=dict(scope='dimensionless manufactured benchmarks, not laboratory or vehicle predictions',initial_state=y0.tolist(),constraint_identity=str(symbolic_constraint_identity()),evolution=results,null_bump=integrated(1+x*x*(1-x)**2,0,x,0,1),null_negative_boundary=integrated(2-x*x,0,x,0,1))
with open('results_r13.json','w') as f: json.dump(out,f,indent=2,allow_nan=False)
print(json.dumps(out,indent=2))
