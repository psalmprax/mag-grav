"""Cost-optimal finite experiment design for disjoint prediction intervals.
Intervals are conditional on declared model bounds, not evidence that any
physical hypothesis is true. Unseparable pairs remain explicitly reported.
"""
from itertools import combinations
def design(hypotheses,probes):
    if not 2<=len(hypotheses)<=12 or not 1<=len(probes)<=16 or len(set(hypotheses))!=len(hypotheses):raise ValueError('bounds')
    pairs=list(combinations(hypotheses,2));covers=[];dp={0:(0,())}
    for i,p in enumerate(probes):
        if type(p['cost'])!=int or p['cost']<=0:raise ValueError('cost')
        v=p['intervals']
        if set(v)!=set(hypotheses) or any(lo>hi for lo,hi in v.values()):raise ValueError('interval')
        mask=sum(1<<j for j,(a,b) in enumerate(pairs) if v[a][1]<v[b][0] or v[b][1]<v[a][0]);covers.append(mask)
        for z,(c,ids) in list(dp.items()):
            q=z|mask;candidate=(c+p['cost'],ids+(i,))
            if q not in dp or candidate<dp[q]:dp[q]=candidate
    target=0
    for z in covers:target|=z
    cost,ids=dp[target]
    return {'selected':list(ids),'cost':cost,'distinguished':target.bit_count(),'unseparable':[list(p) for j,p in enumerate(pairs) if not target>>j&1]}
