"""Simultaneous continuous uncertainty in rate, preparation and relative phase."""
from fractions import Fraction as Q
from itertools import product
from math import prod
from .validated_diamond import integrate,S

FIELDS=('target','signed_work','loss','bare')


def grid(domain,counts):
    if (len(domain)!=3 or len(counts)!=3 or any(type(n) is not int or n<1 for n in counts)
            or prod(counts)>1024):
        raise ValueError('invalid grid')
    axes=[]
    for bounds,n in zip(domain,counts):
        a,b=map(Q,bounds)
        if a>b or (a==b and n!=1):
            raise ValueError('invalid domain')
        edges=[a+(b-a)*i/n for i in range(n+1)]
        axes.append(tuple(zip(edges,edges[1:])))
    return tuple(product(*axes))


def enclose(job):
    T,overlap,cell=job
    rate,scale,phase=cell
    try:
        r=integrate(T=T,overlap=Q(overlap),rate=rate,seed_scale=scale,phase_chart=phase)
    except ArithmeticError:
        return None
    return {k:list(r[k]) for k in FIELDS}


def cover(domain,counts,*,T=8,overlap='1/2',budget=128,mapper=map):
    boxes=grid(domain,counts)
    if type(budget) is not int or budget<1:
        raise ValueError('invalid budget')
    work=[(T,overlap,cell) for cell in boxes[:budget]]
    cells=list(mapper(enclose,work))
    if len(cells)!=len(work):
        raise ArithmeticError('partial batch')
    pending=[i for i in range(len(boxes)) if i>=len(cells) or cells[i] is None]
    result=dict(domain=[list(map(str,b)) for b in domain],counts=list(counts),T=T,
                overlap=str(overlap),scale=S,cells=cells,pending=pending,
                status='unresolved' if pending else 'covered',physical_success=False)
    if not pending:
        result['hull']={k:[min(c[k][0] for c in cells),max(c[k][1] for c in cells)] for k in FIELDS}
    return result


def replay(receipt,*,mapper=map):
    if receipt['status']!='covered' or receipt.get('pending'):
        raise ValueError('incomplete enclosure')
    import json
    want=cover(receipt['domain'],receipt['counts'],T=receipt['T'],overlap=receipt['overlap'],
               budget=1024,mapper=mapper)
    if json.dumps(want,sort_keys=True)!=json.dumps(receipt,sort_keys=True):
        raise ArithmeticError('recomputed joint enclosure differs')
    return len(want['cells'])


def design(receipt,*,bias=(-3000,3000),quantum=1000,mapper=map):
    """Regenerate the interval cover before using it as a digital sensor model."""
    from axiom_gtc.continuous_design import digitize
    replay(receipt,mapper=mapper)
    boxes=grid(receipt['domain'],receipt['counts'])
    tick=10**6
    def ticks(a,b):return (a*tick)//1,-((-b*tick)//1)
    goals=[ticks(*b[0]) for b in boxes]
    lo=[];hi=[]
    # Shared normalized ADC offset in all four channels. Per-channel errors
    # are independent additional bounds in micro-units.
    for k,error in zip(FIELDS,(100,10,1000,1000)):
        rows=[ticks(Q(c[k][0],S),Q(c[k][1],S)) for c in receipt['cells']]
        lo.append([a-error for a,_ in rows])
        hi.append([b+error for _,b in rows])
    prices=[2,3,1,1]
    model=digitize(lo,hi,goals,bias=bias,quantum=quantum)
    result=model.plan(prices,depth=4,budget=100000)
    return dict(quantum=quantum,bias=bias,scale=tick,actions=FIELDS,prices=prices,
                worlds=len(model.targets),decision=result,physical_success=False)
