"""Exact interval replay plus a separate RK4 check on corners and interiors."""
import json
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from fractions import Fraction as Q
import numpy as np
from .joint_diamond import cover,design,grid,FIELDS,S
from .phase_design import simulate


def check(r):
    boxes=grid(r['domain'],r['counts'])
    samples=[]
    for i,box in enumerate(boxes):
        for v in list(product(*box))+[tuple((a+b)/2 for a,b in box)]:
            samples.append((i,*map(float,v)))
    _,rate,seed,phase=np.asarray(samples).T
    target,work,loss,_,residual=simulate(r['T'],float(Q(r['overlap'])),.005,
                                         2*np.arctan(phase),rate,seed_scale=seed)
    for (i,*_),values in zip(samples,zip(target,work,loss,4+.075*seed**2-loss)):
        for k,v in zip(FIELDS,values):
            a,b=r['cells'][i][k]
            if not float(Q(a,S))-2e-8<=v<=float(Q(b,S))+2e-8:
                raise ArithmeticError('numerical reference outside tolerance')
    return dict(samples=len(samples),residual=residual,tolerance=2e-8)

if __name__=='__main__':
    with ProcessPoolExecutor(4) as pool:
        r=cover([('.8','1.2'),('.98','1.02'),('.45','.55')],(4,2,2),mapper=pool.map)
        if r['status']!='covered':raise ArithmeticError('incomplete cover')
        print(json.dumps(dict(receipt=r,reference=check(r),design=design(r,mapper=pool.map)),indent=2))
