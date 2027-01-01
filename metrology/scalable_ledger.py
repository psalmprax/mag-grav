"""Scalable generic metrology ledger audit: sparse exact certificates, LP proposals.

Every result remains conditional on the supplied finite affine uncertainty
models and their hard bounds. No physical model, external completeness claim,
or probabilistic interpretation is implied. Numerical solvers only propose;
only exact rational replay justifies a positive or negative decision.
"""
from fractions import Fraction as Q
import json
from pathlib import Path
from metrology.ledger_reconciliation import number, names, digest

NMAX=256
QMAX=1024
BMAX=512
MMAX=16
NNZMAX=100000
BITMAX=2500
OPMAX=2000000


class Limit(Exception): pass


def add_scaled(target, src, scale):
    if not scale: return
    for k,v in src.items():
        n=target.get(k,Q(0))+scale*v
        if n: target[k]=n
        else: target.pop(k,None)


def dot(a,x): return sum((v*x[k] for k,v in a.items()),Q(0))


def parse_terms(d,ids):
    if type(d) is not dict or not set(d)<=set(ids): raise ValueError('unknown term identifier')
    return {ids[k]:v for k,x in d.items() if (v:=number(x))}


def roster(seq, expected):
    if type(seq) is not list or any(type(x) is not str for x in seq) or len(seq)!=len(set(seq)) or set(seq)!=set(expected):
        raise ValueError('missing, duplicate or unlisted declaration')


def parse(record):
    required={'unit','expected_quantities','measurements','balances','expected_models','models','coverage_note'}
    if type(record) is not dict or set(record)!=required: raise ValueError('explicit model coverage and ledger schema required')
    unit=record['unit']; note=record['coverage_note']
    if type(unit) is not str or not unit or len(unit)>32 or type(note) is not str or not note or len(note)>400:
        raise ValueError('explicit unit and bounded coverage note required')
    qs=names(record['measurements'],'id',QMAX); qi={k:i for i,k in enumerate(qs)}
    roster(record['expected_quantities'],qs)
    nominal=[]
    for r in qs.values():
        if set(r)!={'id','unit','nominal'} or r['unit']!=unit: raise ValueError('invalid common observation or unit')
        nominal.append(number(r['nominal']))
    bs=names(record['balances'],'id',BMAX); terms=[]; used=set()
    for k,r in bs.items():
        if set(r)!={'id','terms'}: raise ValueError('invalid balance fields')
        w=parse_terms(r['terms'],qi)
        if not w: raise ValueError('zero balance')
        used.update(w); terms.append((k,dot(w,nominal),w))
    if used!=set(range(len(qi))): raise ValueError('unaccounted declared measurement')
    ms=names(record['models'],'id',MMAX); roster(record['expected_models'],ms)
    total_nnz=0
    for mid,m in ms.items():
        if set(m)!={'id','rationale','expected_uncertainties','nuisances','errors'} or type(m['rationale']) is not str or not m['rationale'] or len(m['rationale'])>400:
            raise ValueError('model rationale and explicit uncertainty roster required')
        ns=names(m['nuisances'],'id',NMAX); ni={k:i for i,k in enumerate(ns)}
        roster(m['expected_uncertainties'],ns)
        errors=m['errors']
        if type(errors) is not dict or set(errors)!=set(qs): raise ValueError('every measurement needs explicit error mapping')
        a=[parse_terms(errors[k],ni) for k in qs]
        total_nnz+=sum(map(len,a))
        usage=[set() for _ in ns]
        for j,row in enumerate(a):
            for i in row: usage[i].add(j)
        bounds=[]
        for i,r in enumerate(ns.values()):
            if set(r)!={'id','lower','upper','kind','quantities'}: raise ValueError('incomplete uncertainty declaration')
            roster(r['quantities'],[k for k,j in qi.items() if j in usage[i]])
            if r['kind'] not in ('shared','independent') or (r['kind']=='shared' and len(usage[i])<2) or (r['kind']=='independent' and len(usage[i])!=1):
                raise ValueError('uncertainty sharing does not match declared use')
            l,h=number(r['lower']),number(r['upper']);
            if l>h: raise ValueError('reversed uncertainty bounds')
            bounds.append((l,h))
        eq=[]
        for k,c,w in terms:
            row={}
            for j,v in w.items(): add_scaled(row,a[j],v)
            eq.append((k,row,-c)); total_nnz+=len(row)
        if total_nnz>NNZMAX: raise Limit('assembled nonzero budget')
        yield mid,list(ns),bounds,eq


def interval(a,b,bounds):
    lo=hi=-b
    for k,v in a.items():
        l,h=bounds[k];lo+=min(v*l,v*h);hi+=max(v*l,v*h)
    return [str(lo),str(hi)]


def summary(bounds,eq):
    agg={}; rhs=Q(0)
    for _,a,b in eq: add_scaled(agg,a,Q(1)); rhs+=b
    return {'intervals':{k:interval(a,b,bounds) for k,a,b in eq},'aggregate_interval':interval(agg,rhs,bounds)}


def inequalities(bounds,eq):
    rows=[]
    for k,(l,h) in enumerate(bounds):rows.extend((({k:Q(1)},h),({k:Q(-1)},-l)))
    for _,a,b in eq: rows.extend(((a,b),({k:-v for k,v in a.items()},-b)))
    return rows


def valid_witness(bounds,eq,x):
    return len(x)==len(bounds) and all(l<=v<=h for v,(l,h) in zip(x,bounds,strict=True)) and all(dot(a,x)==b for _,a,b in eq)


def valid_farkas(rows,w):
    if not w or any(type(i) is not int or not 0<=i<len(rows) or v<0 for i,v in w.items()): return False
    terms={}; rhs=Q(0)
    for i,v in w.items():
        a,b=rows[i];add_scaled(terms,a,v);rhs+=v*b
    return not terms and rhs<0


def replay_model(ids,bounds,eq,out):
    if out.get('status')=='consistent':
        p=out['certificate'];
        if type(p) is not dict or set(p)!=set(ids): return False
        return valid_witness(bounds,eq,[number(p[k],1024) for k in ids])
    if out.get('status')=='inconsistent':
        p=out['certificate'];
        if type(p) is not dict or any(type(k) is not str or not k.isascii() or not k.isdigit() or str(int(k))!=k for k in p): return False
        return valid_farkas(inequalities(bounds,eq),{int(k):number(v,1024) for k,v in p.items()})
    return False


def headline(models):
    statuses=[m['status'] for m in models]
    if 'abstain' in statuses: return 'unresolved'
    if 'consistent' in statuses: return 'some_declared_model_consistent'
    if statuses and all(x=='inconsistent' for x in statuses): return 'all_declared_models_inconsistent'
    return 'unresolved'


def replay(record,out):
    """Independent sparse rational verifier: never imports or calls LP/search."""
    try:
        if out['record_sha256']!=digest(record): return False
        docs=list(parse(record));results=out['models']
        if type(results) is not list or len(results)!=len(docs): return False
        for (mid,ids,bounds,eq),m in zip(docs,results,strict=True):
            if m['id']!=mid or any(m[k]!=v for k,v in summary(bounds,eq).items()):return False
            if not replay_model(ids,bounds,eq,m): return False
        return out['status']==headline(results) and out['coverage']=='declared_finite_models_only'
    except (ValueError,TypeError,KeyError,IndexError,OverflowError,ZeroDivisionError,Limit): return False


def bounded(a,b):
    if any(v.numerator.bit_length()>BITMAX or v.denominator.bit_length()>BITMAX for v in [*a.values(),b]): raise Limit('rational growth budget')


def exact_echelon(rows,n):
    """Sparse forward reduction, using only exact fractions; no search tree."""
    pivots={};cost=0
    for a0,b in sorted(rows,key=lambda r:len(r[0])):
        a=dict(a0)
        while a:
            k=min(a)
            if k not in pivots:
                c=a[k];a={i:v/c for i,v in a.items()};b/=c;bounded(a,b);pivots[k]=(a,b);break
            pa,pb=pivots[k];c=a[k];cost+=len(pa)
            if cost>OPMAX: raise Limit('exact reduction operation budget')
            add_scaled(a,pa,-c);b-=c*pb;bounded(a,b)
        else:
            if b: return None
    if len(pivots)>n: raise AssertionError('rank exceeds variables')
    return pivots


def equality_contradiction(eq,n):
    """Produce signed exact equation provenance when equalities contradict.

    This is also robust to arbitrarily small contradictions within the stated
    rational limits, unlike floating point infeasibility tolerances.
    """
    pivots={};cost=0
    for index,(_,a0,b) in sorted(enumerate(eq),key=lambda ia:len(ia[1][1])):
        a=dict(a0);w={index:Q(1)}
        while a:
            k=min(a)
            if k not in pivots:
                c=a[k];a={i:v/c for i,v in a.items()};b/=c;w={i:v/c for i,v in w.items()}
                bounded(a,b);bounded(w,Q(0));pivots[k]=(a,b,w);break
            pa,pb,pw=pivots[k];c=a[k];cost+=len(pa)+len(pw)
            if cost>OPMAX:raise Limit('exact contradiction provenance budget')
            add_scaled(a,pa,-c);b-=c*pb;add_scaled(w,pw,-c);bounded(a,b);bounded(w,Q(0))
        else:
            if b:
                sign=-1 if b>0 else 1
                return {2*n+2*i+(sign*v<0):abs(v) for i,v in w.items() if v}
    return None


def reconstruct(pivots, x):
    x=list(x)
    for k,(a,b) in sorted(pivots.items(),reverse=True):
        x[k]=b-sum((v*x[i] for i,v in a.items() if i!=k),Q(0))
        bounded({k:x[k]},Q(0))
    return x


def matrix(rows,n):
    import numpy as np
    from scipy.sparse import csr_matrix
    rr=[];cc=[];dd=[];bb=[]
    for i,(a,b) in enumerate(rows):
        # Positive row normalization reduces but cannot eliminate FP scaling risk.
        scale=max([abs(v) for v in a.values()]+[abs(b),Q(1)])
        for j,v in a.items():rr.append(i);cc.append(j);dd.append(float(v/scale))
        bb.append(float(b/scale))
    return csr_matrix((dd,(rr,cc)),shape=(len(rows),n)),np.asarray(bb,dtype=float)


def lp_feasible(bounds,eq,pivots):
    import numpy as np
    from scipy.optimize import linprog
    rows=[(a,b) for _,a,b in eq];M,b=matrix(rows,len(bounds))
    try:
        r=linprog(np.zeros(len(bounds)),A_eq=M,b_eq=b,bounds=[tuple(map(float,p)) for p in bounds],method='highs',options={'time_limit':10})
    except (ValueError,OverflowError,RuntimeError): return None
    if not r.success or r.x is None or not np.isfinite(r.x).all():return None
    for denom in (1000,1000000,1000000000):
        x=[]
        for v,(l,h) in zip(r.x,bounds,strict=True):
            if abs(v-float(l))<1e-8: x.append(l)
            elif abs(v-float(h))<1e-8:x.append(h)
            else:x.append(min(h,max(l,Q(float(v)).limit_denominator(denom))))
        x=reconstruct(pivots,x)
        if valid_witness(bounds,eq,x):return x
    return None


def lp_farkas(rows,n):
    """Find nonnegative combination, then rationalize and independently check."""
    import numpy as np
    from scipy.optimize import linprog
    # Transpose original sparse inequalities; nonnegative multipliers satisfy
    # sum(w_i a_i)=0 and sum(w_i b_i)=-1. No infeasibility status is trusted.
    dual=[({},Q(0)) for _ in range(n)]+[({},Q(-1))]
    for i,(a,b) in enumerate(rows):
        for j,v in a.items():dual[j][0][i]=v
        if b:dual[n][0][i]=b
    M,b=matrix(dual,len(rows))
    try:r=linprog(np.zeros(len(rows)),A_eq=M,b_eq=b,bounds=(0,None),method='highs',options={'time_limit':10})
    except (ValueError,OverflowError,RuntimeError):return None
    if not r.success or r.x is None or not np.isfinite(r.x).all():return None
    # Reconstruct only the proposed support; keep zeros exactly zero.
    for threshold in (1e-8,1e-12,0):
        ids=[i for i,v in enumerate(r.x) if v>threshold]
        if not ids:continue
        idx={i:j for j,i in enumerate(ids)}
        small=[({idx[i]:v for i,v in a.items() if i in idx},b) for a,b in dual]
        pivots=exact_echelon(small,len(ids))
        if pivots is None:continue
        for denom in (1000,1000000,1000000000):
            x=reconstruct(pivots,[Q(float(r.x[i])).limit_denominator(denom) for i in ids])
            w={i:v for i,v in zip(ids,x,strict=True) if v}
            if valid_farkas(rows,w):return w
    return None



def single_row_bound_certificate(bounds, eq):
    """Produce an exact Farkas certificate for an individually impossible row.

    This is independent of floating tolerances: compare the row with its
    exact lower and upper box extrema. Combine the chosen orientation of the
    equality with the bounding inequalities that cancel each coefficient.
    A zero-width gap is not a contradiction. Joint conflicts not apparent
    in any individual row are left to the existing solver portfolio.
    """
    n = len(bounds)
    for index, (_, a, b) in enumerate(eq):
        lo = sum((min(v*bounds[k][0], v*bounds[k][1]) for k,v in a.items()), Q(0))
        hi = sum((max(v*bounds[k][0], v*bounds[k][1]) for k,v in a.items()), Q(0))
        if b < lo:
            sign = 1
        elif b > hi:
            sign = -1
        else:
            continue
        # 2*k is x_k <= upper; 2*k+1 is -x_k <= -lower.
        proof = {2*k + int(sign*v > 0): abs(v) for k,v in a.items()}
        proof[2*n + 2*index + int(sign < 0)] = Q(1)
        return proof
    return None


def solve(ids,bounds,eq):
    try:
        direct=single_row_bound_certificate(bounds,eq)
        if direct is not None and valid_farkas(inequalities(bounds,eq),direct):
            proof={str(i):str(v) for i,v in direct.items()}
            if all(len(v)<=1024 for v in proof.values()):return {'status':'inconsistent','certificate':proof}
        pivots=exact_echelon([(a,b) for _,a,b in eq],len(ids))
        if pivots is not None:
            x=reconstruct(pivots,[(l+h)/2 for l,h in bounds])
            if not valid_witness(bounds,eq,x):x=lp_feasible(bounds,eq,pivots)
            if x is not None and valid_witness(bounds,eq,x):
                proof=dict(zip(ids,map(str,x),strict=True))
                if all(len(v)<=1024 for v in proof.values()):return {'status':'consistent','certificate':proof}
        w=equality_contradiction(eq,len(ids)) if pivots is None else None
        if w is None:w=lp_farkas(inequalities(bounds,eq),len(ids))
        if w is not None and valid_farkas(inequalities(bounds,eq),w):
            proof={str(i):str(v) for i,v in w.items()}
            if all(len(v)<=1024 for v in proof.values()):return {'status':'inconsistent','certificate':proof}
    except (Limit,ImportError,RuntimeError,ValueError,OverflowError):pass
    return {'status':'abstain','certificate':None}


def analyze(record):
    results=[]
    try:docs=list(parse(record))
    except Limit:return {'record_sha256':digest(record),'coverage':'declared_finite_models_only','status':'unresolved','models':[]}
    for mid,ids,bounds,eq in docs:
        r={'id':mid,**summary(bounds,eq),**solve(ids,bounds,eq)}
        if r['status']!='abstain' and not replay_model(ids,bounds,eq,r):raise AssertionError('independent exact replay failed')
        results.append(r)
    return {'record_sha256':digest(record),'coverage':'declared_finite_models_only','status':headline(results),'models':results}


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('record',type=Path)
    print(json.dumps(analyze(json.loads(p.parse_args().record.read_text())),indent=2))
