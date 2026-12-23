"""Reproducible interval receipts and independent numerical comparison."""
import json
from time import perf_counter
from fractions import Fraction as Q
import numpy as np
from .validated_diamond import integrate,cover_rate,S
from .phase_design import simulate

def run():
    output=[]
    for T,ov,phase,rate in [(8,Q(1,2),(1,0),('1','1')),
        (17,Q(3,8),(Q(3,5),Q(4,5)),('1','1')),
        (24,Q(3,4),(0,1),('1','1')),
        (8,Q(1,2),(Q(3,5),Q(4,5)),('.999999','1.000001'))]:
        start=perf_counter()
        r=integrate(T=T,overlap=ov,rate=rate,phase=phase)
        secs=perf_counter()-start
        refs=[]
        for v in set(rate):
            ref=simulate(T,float(ov),.002,np.array([np.arctan2(float(phase[1]),float(phase[0]))]),np.array([float(v)]))
            values={k:float(x[0]) for k,x in zip(('target','signed_work','loss'),ref[:3])}
            for k,x in values.items():
                lo,hi=(float(Q(v,S)) for v in r[k])
                if not lo-2e-8<=x<=hi+2e-8:raise ArithmeticError('independent solver disagreement')
            refs.append(dict(rate=v,values=values))
        output.append(dict(T=T,overlap=str(ov),phase=list(map(str,phase)),rate=rate,seconds=secs,
                           enclosure=r,numerical_reference=refs))
    return dict(records=output,rate_cover=cover_rate(('.8','1.2'),T=8,phase=(Q(3,5),Q(4,5)),
                     max_width=Q(1,2500),cells=32),physical_success=False)
if __name__=='__main__':print(json.dumps(run(),indent=2))
