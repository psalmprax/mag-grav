"""Compress a large finite probe set into distinguishability masks before
exact finite experiment selection. Real tensor basis probes are a test case;
the selection is not itself a universal arithmetic or physical proof.
"""
from itertools import combinations
def reduce_probes(hypotheses,probes):
    if not 2<=len(hypotheses)<=7:raise ValueError('hypothesis bound')
    pairs=list(combinations(hypotheses,2));best={}
    for i,p in enumerate(probes):
        if type(p['cost'])!=int or p['cost']<=0:raise ValueError('cost')
        v=p['intervals']
        if set(v)!=set(hypotheses) or any(lo>hi for lo,hi in v.values()):raise ValueError('interval')
        mask=sum(1<<j for j,(a,b) in enumerate(pairs) if v[a][1]<v[b][0] or v[b][1]<v[a][0])
        if mask and (mask not in best or (p['cost'],i)<(probes[best[mask]]['cost'],best[mask])):best[mask]=i
    kept=[i for mask,i in best.items() if not any(mask!=b and mask&b==mask and probes[j]['cost']<probes[i]['cost'] for b,j in best.items())]
    return sorted(kept)
