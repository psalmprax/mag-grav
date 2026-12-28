"""Exact bounded experiment design on finite distinguishable model predictions.

Designed for mathematical or simulated observations only; no physical force
or levitation inference. Costs are positive integer experimental units.
"""
from functools import lru_cache

def choose_probe(predictions,costs,live):
    predictions=tuple(tuple(r) for r in predictions);costs=tuple(costs);live=tuple(sorted(set(live)))
    if not predictions or len(predictions)!=len(costs) or not live or len(live)>16 or len(predictions)>32 or any(type(c) is not int or c<=0 for c in costs):raise ValueError('bounded positive-cost experiment contract')
    count=len(predictions[0])
    if any(len(r)!=count for r in predictions) or any(type(i) is not int or not 0<=i<count for i in live):raise ValueError('invalid model table')
    @lru_cache(maxsize=None)
    def solve(states):
        if len(states)==1:return (0,None)
        best=None
        for j,row in enumerate(predictions):
            groups={}
            for i in states:groups.setdefault(row[i],[]).append(i)
            if len(groups)<2:continue
            children=[solve(tuple(xs))[0] for xs in groups.values()]
            if any(x is None for x in children):continue
            trial=(costs[j]+max(children),j)
            if best is None or trial<best:best=trial
        return best if best is not None else (None,None)
    cost,query=solve(live)
    return {'status':'IDENTIFIED' if len(live)==1 else 'UNRESOLVED' if query is None else 'QUERY','probe':query,'worst_cost':cost,'states_evaluated':solve.cache_info().currsize}
