"""Exact, generic conservation-ledger reconciliation under declared hard bounds.

Each named quantity is nominal + a linear combination of shared nuisance
variables. The supplied balance equations are zero residuals. Every affine
residual is bounded exactly over the nuisance box; joint consistency is
certified via rational feasibility witnesses or Farkas contradictions.
Results are conditional on the supplied ledger, bounds and channel completeness.
This module is general-purpose data validation, not a physical-system model.
"""
from fractions import Fraction as Q
import hashlib
import json
import re
from pathlib import Path


MAX_ROWS = 12000


def number(x, limit=80):
    if type(x) not in (str, int) or len(str(x)) > limit:
        raise ValueError('use exact rational strings or bounded integers')
    if type(x) is str and not re.fullmatch(r'[+-]?(?:[0-9]+(?:/[0-9]+|\.[0-9]*)?|\.[0-9]+)',x):
        raise ValueError('use plain integer, decimal or rational notation')
    try:
        return Q(x)
    except (ValueError, ZeroDivisionError, OverflowError) as e:
        raise ValueError('invalid rational') from e


def names(rows, key, limit):
    if type(rows) is not list or not 1 <= len(rows) <= limit:
        raise ValueError('invalid list size')
    out = {}
    for r in rows:
        if type(r) is not dict:
            raise ValueError('expected object')
        n = r[key]
        if type(n) is not str or not n or len(n) > 80 or n in out:
            raise ValueError('empty, long or duplicate identifier')
        out[n] = r
    return out


def sparse(d, ids):
    if type(d) is not dict or not set(d) <= set(ids):
        raise ValueError('unknown measurement/nuisance identifier')
    return tuple(number(d.get(k, 0)) for k in ids)


def dot(a, b):
    return sum((x*y for x,y in zip(a,b,strict=True)), Q(0))


def parse(record):
    # No silent default of completeness or omitted uncertainty. The caller must
    # declare all measurement channels and the exact common unit explicitly.
    if type(record) is not dict or set(record) != {'unit','expected_quantities','nuisances','quantities','balances'}:
        raise ValueError('complete explicit ledger schema required')
    unit=record['unit']
    if type(unit) is not str or not unit or len(unit)>32:
        raise ValueError('invalid common unit')
    ns=names(record['nuisances'],'id',8)
    qs=names(record['quantities'],'id',64)
    bs=names(record['balances'],'id',32)
    declared=record['expected_quantities']
    if type(declared) is not list or any(type(x) is not str for x in declared) or len(set(declared))!=len(declared) or set(declared)!=set(qs):
        raise ValueError('missing, duplicate or unlisted quantity')
    bounds=[]
    for r in ns.values():
        if set(r)!={'id','lower','upper'}: raise ValueError('invalid nuisance fields')
        l,h=number(r['lower']),number(r['upper'])
        if l>h: raise ValueError('reversed nuisance bound')
        bounds.append((l,h))
    values=[]; coeff=[]
    for r in qs.values():
        if set(r)!={'id','unit','nominal','errors'} or r['unit']!=unit:
            raise ValueError('missing fields or inconsistent unit')
        values.append(number(r['nominal'])); coeff.append(sparse(r['errors'],ns))
    used=set(); eq=[]
    for k,r in bs.items():
        if set(r)!={'id','terms'}: raise ValueError('invalid balance fields')
        w=sparse(r['terms'],qs)
        if not any(w): raise ValueError('empty or zero balance')
        used.update(z for z,v in zip(qs,w) if v)
        eq.append((k,dot(w,values),tuple(dot(w,column) for column in zip(*coeff))))
    if used!=set(qs): raise ValueError('declared quantities must appear in ledger')
    return list(ns), bounds, eq


def interval(a, b, bounds):
    lo=hi=b
    for c,(l,h) in zip(a,bounds,strict=True):
        lo += min(c*l,c*h); hi += max(c*l,c*h)
    return [str(lo),str(hi)]


def inequalities(bounds, eq):
    n=len(bounds); out=[]
    for i,(l,h) in enumerate(bounds):
        v=tuple(Q(j==i) for j in range(n))
        out.extend(((v,h),(tuple(-x for x in v),-l)))
    for _,c,a in eq:
        out.extend(((a,-c),(tuple(-x for x in a),c)))
    return out


def replay(record, result):
    """Independent exact certificate checker, without search or elimination."""
    try:
        ids,bounds,eq=parse(record)
        if result['record_sha256'] != digest(record): return False
        expected={k:interval(a,c,bounds) for k,c,a in eq}
        aggregate=interval(tuple(sum(i,Q(0)) for i in zip(*(a for _,_,a in eq))),sum((c for _,c,_ in eq),Q(0)),bounds)
        if result['individual_intervals']!=expected or result['aggregate_interval']!=aggregate: return False
        status=result['status']; proof=result['certificate']
        if status=='jointly_consistent':
            if type(proof) is not dict or set(proof)!=set(ids): return False
            x=[number(proof[k],1024) for k in ids]
            return all(l<=v<=h for v,(l,h) in zip(x,bounds,strict=True)) and all(dot(a,x)+c==0 for _,c,a in eq)
        if status=='jointly_inconsistent':
            rows=inequalities(bounds,eq)
            if type(proof) is not list or len(proof)!=len(rows): return False
            weights=[number(w,1024) for w in proof]
            return all(w>=0 for w in weights) and all(dot(weights,column)==0 for column in zip(*(a for a,_ in rows))) and dot(weights,[b for _,b in rows])<0
        return False  # an abstention is never a certificate
    except (KeyError, TypeError, ValueError, ZeroDivisionError, IndexError, OverflowError):
        return False


def digest(r):
    return hashlib.sha256(json.dumps(r,sort_keys=True,separators=(',',':'),ensure_ascii=True).encode()).hexdigest()


def deduplicate(rows):
    # Normalize each inequality by a positive scale and retain tightest bound.
    out={}
    for a,b,w in rows:
        scale=next((abs(x) for x in a if x),Q(1))
        a=tuple(x/scale for x in a); b/=scale; w=tuple(x/scale for x in w)
        if a not in out or b<out[a][0]: out[a]=(b,w)
    return [(a,b,w) for a,(b,w) in out.items()]


def bounded_row(r):
    a,b,w=r
    return all(x.numerator.bit_length()<=3000 and x.denominator.bit_length()<=3000 for x in (*a,b,*w))


def eliminate(rows,n):
    """Proof-producing exact Fourier-Motzkin; bounded search, fail closed."""
    originals=len(rows)
    work=[(a,b,tuple(Q(i==j) for j in range(originals))) for i,(a,b) in enumerate(rows)]
    stages=[]
    for k in range(n):
        if not all(map(bounded_row,work)): return 'abstain_complexity',None
        work=deduplicate(work)
        if not all(map(bounded_row,work)): return 'abstain_complexity',None
        for a,b,w in work:
            if not any(a) and b<0: return 'jointly_inconsistent',list(map(str,w))
        stages.append(work)
        pos=[r for r in work if r[0][0]>0]; neg=[r for r in work if r[0][0]<0]
        zero=[(a[1:],b,w) for a,b,w in work if not a[0]]
        if len(pos)*len(neg)+len(zero)>MAX_ROWS: return 'abstain_complexity',None
        nxt=zero
        for a,b,w in pos:
            for c,d,v in neg:
                left=-c[0]; right=a[0]
                nxt.append((tuple(left*x+right*y for x,y in zip(a[1:],c[1:],strict=True)),left*b+right*d,tuple(left*x+right*y for x,y in zip(w,v,strict=True))))
        work=nxt
    if not all(map(bounded_row,work)): return 'abstain_complexity',None
    for a,b,w in work:
        if b<0: return 'jointly_inconsistent',list(map(str,w))
    x=[]
    for stage in reversed(stages):
        lo=[];hi=[]
        for a,b,_ in stage:
            if a[0]:
                bound=(b-dot(a[1:],x))/a[0]
                (hi if a[0]>0 else lo).append(bound)
        if not lo or not hi or max(lo)>min(hi): raise AssertionError('internal back-substitution failure')
        x.insert(0,(max(lo)+min(hi))/2)
    return 'jointly_consistent',x


def analyze(record):
    ids,bounds,eq=parse(record)
    out={'record_sha256':digest(record),'individual_intervals':{k:interval(a,c,bounds) for k,c,a in eq},
         'aggregate_interval':interval(tuple(sum(i,Q(0)) for i in zip(*(a for _,_,a in eq))),sum((c for _,c,_ in eq),Q(0)),bounds)}
    status,p=eliminate(inequalities(bounds,eq),len(ids))
    cert=dict(zip(ids,map(str,p),strict=True)) if status=='jointly_consistent' else p
    if cert is not None and any(len(x)>1024 for x in (cert.values() if type(cert) is dict else cert)):
        status,cert='abstain_complexity',None
    out.update(status=status,certificate=cert)
    if status!='abstain_complexity' and not replay(record,out):
        raise AssertionError('independent certificate replay failed')
    return out


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('record',type=Path)
    print(json.dumps(analyze(json.loads(p.parse_args().record.read_text())),indent=2))
