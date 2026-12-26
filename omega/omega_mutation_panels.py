"""Finite experiment-panel selection on actual arithmetic observations.

Synthetic fault hypotheses are distinguishable only on the stated probe set;
an intentional alias remains unseparable. No physical measurement is claimed.
"""
from omega.omega_probe_reduction import reduce_probes
from omega.omega_discrimination_panel import design
from apedp_dyn.omega_panel_certificate import verify_panel

def run(models,limit=12):
    results=[]
    for r in models[:limit]:
        T=r["model"]["tensor"];n=len(T);names=["nominal","f0","f1","f2","alias"]
        touched=[(0,0),(n//2,1),(n-1,n-1)]
        probes=[]
        for i in range(n):
            for j in range(n):
                v=T[i][j];values=[v]+[v^(1<<k) if (i,j)==p else v for k,p in enumerate(touched)]+[v]
                probes.append({"cost":1+(i+j)%3,"intervals":{h:[x,x] for h,x in zip(names,values)}})
        selected=reduce_probes(names,probes)
        reduced=[probes[i] for i in selected];d=design(names,reduced);proof=verify_panel(names,reduced,d)
        if proof["unseparable"]!=1:raise ValueError("alias")
        results.append({"id":r["start"],"probes":len(probes),"reduced":len(reduced),"cost":d["cost"],"selected":[selected[i] for i in d["selected"]],"proof":proof})
    return {"scope":"actual tensor synthetic fault hypotheses","panels":results,"source_probes":sum(r["probes"] for r in results),"selected_probes":sum(len(r["selected"]) for r in results),"alias_unseparable":len(results)}
