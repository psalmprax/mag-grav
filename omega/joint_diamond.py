"""Simultaneous continuous uncertainty in rate, preparation and relative phase."""
from fractions import Fraction as Q
import json
from itertools import product
from math import prod
from .validated_diamond import integrate,S

FIELDS=('target','signed_work','loss','bare')
UNIFORM = 'joint-uniform-v1'
ADAPTIVE = 'joint-adaptive-v1'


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
    result=dict(schema=UNIFORM,domain=[list(map(str,b)) for b in domain],counts=list(counts),T=T,
                overlap=str(overlap),scale=S,cells=cells,pending=pending,
                status='unresolved' if pending else 'covered',physical_success=False)
    if not pending:
        result['hull']={k:[min(c[k][0] for c in cells),max(c[k][1] for c in cells)] for k in FIELDS}
    return result


def _verified_cells(receipt, mapper):
    """Rebuild the partition from inputs and return only the regenerated data."""
    if (not isinstance(receipt, dict) or receipt.get('status') != 'covered'
            or receipt.get('pending') != [] or receipt.get('physical_success') is not False):
        raise ValueError('incomplete enclosure')
    schema = receipt.get('schema', UNIFORM)
    if schema not in (UNIFORM, ADAPTIVE):
        raise ValueError('unknown joint enclosure schema')
    try:
        settings = dict(T=receipt['T'], overlap=receipt['overlap'])
        if schema == ADAPTIVE:
            want = adaptive_cover(receipt['domain'], **settings, quadrant=receipt['quadrant'],
                                  max_width=receipt['max_width'], max_cells=receipt['max_cells'])
        else:
            want = cover(receipt['domain'], receipt['counts'], **settings, budget=1024, mapper=mapper)
            # Only legacy uniform records contain enough information to replay.
            if 'schema' not in receipt:
                del want['schema']
        same = json.dumps(want,sort_keys=True,allow_nan=False) == json.dumps(
            receipt,sort_keys=True,allow_nan=False)
    except (KeyError, TypeError, ZeroDivisionError, OverflowError) as error:
        raise ValueError('malformed joint enclosure') from error
    if not same or want['status'] != 'covered':
        raise ArithmeticError('recomputed joint enclosure differs')
    if schema == ADAPTIVE:
        boxes = [tuple((Q(a), Q(b)) for a,b in c['box']) for c in want['cells']]
        return boxes, [c['enclosure'] for c in want['cells']]
    return grid(want['domain'], want['counts']), want['cells']


def replay(receipt,*,mapper=map):
    return len(_verified_cells(receipt, mapper)[1])


def design(receipt,*,bias=(-3000,3000),quantum=1000,mapper=map):
    """Regenerate the interval cover before using it as a digital sensor model."""
    from axiom_gtc.continuous_design import digitize
    boxes,cells=_verified_cells(receipt,mapper)
    tick=10**6
    def ticks(a,b):return (a*tick)//1,-((-b*tick)//1)
    goals=[ticks(*b[0]) for b in boxes]
    lo=[];hi=[]
    # Shared normalized ADC offset in all four channels. Per-channel errors
    # are independent additional bounds in micro-units.
    for k,error in zip(FIELDS,(100,10,1000,1000)):
        rows=[ticks(Q(c[k][0],S),Q(c[k][1],S)) for c in cells]
        lo.append([a-error for a,_ in rows])
        hi.append([b+error for _,b in rows])
    prices=[2,3,1,1]
    model=digitize(lo,hi,goals,bias=bias,quantum=quantum)
    result=model.plan(prices,depth=4,budget=100000)
    return dict(quantum=quantum,bias=bias,scale=tick,actions=FIELDS,prices=prices,
                worlds=len(model.targets),decision=result,physical_success=False)


def adaptive_cover(domain,*,T=8,overlap='1/2',max_width=Q(1,50),max_cells=64,quadrant=0):
    """Adaptively bisect a 3D (rate, seed_scale, phase_chart) box until every cell clears max_width."""
    if (len(domain)!=3 or type(max_cells) is not int or not 1<=max_cells<=1024
            or isinstance(max_width,bool) or Q(max_width)<=0):
        raise ValueError('invalid adaptive cover settings')
    if type(quadrant) is not int or quadrant not in (0,1,2,3):
        raise ValueError('invalid phase chart quadrant')
    root=tuple((Q(a),Q(b)) for a,b in domain)
    if any(a>b for a,b in root):
        raise ValueError('invalid domain')
    spans=[b-a if b>a else Q(1) for a,b in root]
    pending=[root]
    approved=[]
    tried=0
    while pending and tried<max_cells:
        box=pending.pop()
        tried+=1
        rate,scale,phase=box
        pc=phase if quadrant==0 else (quadrant,phase[0],phase[1])
        try:
            r=integrate(T=T,overlap=Q(overlap),rate=rate,seed_scale=scale,phase_chart=pc)
        except ArithmeticError:
            r=None
        if r is not None and Q(r['target'][1]-r['target'][0],S)<=Q(max_width):
            approved.append(dict(box=[[str(a),str(b)] for a,b in box],
                                 enclosure={k:list(r[k]) for k in FIELDS}))
            continue
        # Bisect along the axis with largest normalized remaining span.
        axis=max(range(3),key=lambda i:(box[i][1]-box[i][0])/spans[i])
        if box[axis][0]==box[axis][1]:
            pending.append(box); break
        mid=(box[axis][0]+box[axis][1])/2
        left=list(box); left[axis]=(box[axis][0],mid)
        right=list(box); right[axis]=(mid,box[axis][1])
        pending.extend((tuple(right),tuple(left)))
    res=dict(schema=ADAPTIVE,max_width=str(Q(max_width)),max_cells=max_cells,
             domain=[[str(a),str(b)] for a,b in root],quadrant=quadrant,T=T,overlap=str(overlap),
             scale=S,attempts=tried,cells=approved,
             pending=[[[str(a),str(b)] for a,b in b] for b in pending],
             status='unresolved' if pending else 'covered',physical_success=False)
    if not pending:
        # Exact non-overlap + volume completeness check for axis-aligned sub-boxes.
        boxes=[tuple((Q(a),Q(b)) for a,b in c['box']) for c in approved]
        _check_partition(root, boxes)
        res['hull']={k:[min(c['enclosure'][k][0] for c in approved),
                        max(c['enclosure'][k][1] for c in approved)] for k in FIELDS}
    return res


def _check_partition(root, boxes):
    """Check relative interiors, including line, plane and point domains."""
    axes = [i for i,(a,b) in enumerate(root) if a < b]
    def volume(box):
        return prod(box[i][1] - box[i][0] for i in axes)
    for j, box in enumerate(boxes):
        if (len(box) != len(root) or volume(box) <= 0 or
                any(not a <= x <= y <= b for (a,b),(x,y) in zip(root,box))):
            raise ArithmeticError('adaptive box outside domain or degenerate')
        for other in boxes[:j]:
            if all(max(box[i][0],other[i][0]) < min(box[i][1],other[i][1]) for i in axes):
                raise ArithmeticError('overlapping adaptive boxes')
    if sum(map(volume, boxes)) != volume(root):
        raise ArithmeticError('incomplete adaptive cover')
