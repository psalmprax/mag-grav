"""Deterministic synthetic examples, not observations."""
import json
import numpy as np
from r04_dynamics import simulate,Drive
from r04_inference import fit
from r04_quantum import ground
from r04_gravity import exterior

def main():
    X=np.array([(d,g,1) for d in (-1,0,1) for g in (-1,1)])
    y=X@[2e-9,5e-9,1e-9]; C=np.eye(6)*1e-18
    results={'phase':simulate(1,1,Drive(0,2,2),.4,8),'spin':ground(4,1e-23,.5e-23,9.274e-24,1,50),'gravity_exterior':exterior(1500,5,1)}
    for key,b in [('ideal_diagnostic',0),('artifact_limited_diagnostic',6e-9)]:
        r=fit(X,y,C,np.full(6,b),[0,1,0]); results[key]={k:v for k,v in r.items() if k not in ('weights','coefficients')}
    print(json.dumps(results,indent=2))
if __name__=='__main__': main()
