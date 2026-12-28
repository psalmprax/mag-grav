"""Experimental abstract hardware profile scheduling and FT resource model.
No device fidelity, decoder performance or real speed is inferred.
"""
from heapq import heapify,heappop,heappush
from fractions import Fraction

def schedule(n,gates,profile):
    edges={tuple(sorted(e)) for e in profile['edges']};duration=profile['durations'];f=profile['factories'];period=profile['factory_period'];last=[0]*n;ready=[(period,i) for i in range(f)];heapify(ready);rows=[]
    for i,(op,*q) in enumerate(gates):
        if len(q)==2 and tuple(sorted(q)) not in edges:raise ValueError('nonlocal hardware gate')
        if not q:rows.append({'gate':i,'start':0,'end':0,'factory':None});continue
        d=duration[op];a=max(last[j] for j in q);factory=None
        if op in ('T','TDG'):
            time,factory=heappop(ready);a=max(a,time);heappush(ready,(a+period,factory))
        b=a+d
        for j in q:last[j]=b
        rows.append({'gate':i,'start':a,'end':b,'factory':factory})
    return rows

def estimate(n,gates,profile,rows):
    cycles=max(r['end'] for r in rows) if rows else 0;t=sum(op in ('T','TDG') for op,*_ in gates);locations=n*cycles+t*profile['factory_location_cost'];risk=Fraction(profile['risk_ppb'],10**9);p=Fraction(profile['physical_error_ppm'],profile['threshold_ppm']);distance=None
    for d in range(3,profile['max_distance']+1,2):
        if Fraction(locations,10)*p**((d+1)//2)<=risk:distance=d;break
    if distance is None:return {'status':'MODEL_BUDGET_NOT_MET','logical_cycles':cycles,'logical_locations_proxy':locations,'t_count':t}
    patches=n+profile['factories']*profile['factory_patches'];q=2*distance**2*patches;bound=Fraction(locations,10)*p**((distance+1)//2)
    return {'status':'MODEL_ESTIMATE_ONLY','distance':distance,'logical_cycles':cycles,'logical_locations_proxy':locations,'t_count':t,'physical_qubit_proxy':q,'physical_cycle_proxy':distance*cycles,'space_time_proxy':q*distance*cycles,'model_failure_bound_fraction':[bound.numerator,bound.denominator]}
