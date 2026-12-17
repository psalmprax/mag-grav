"""Bounded autonomous rational-expression generation; no physical-law claim."""
from dataclasses import dataclass
from fractions import Fraction as Q
from hashlib import sha256
import json
import sympy as sp

R, S = sp.symbols('r s', positive=True)
LEAVES = ('1', 'r', 's')


def rational(x):
    if type(x) not in (int, Q):
        raise ValueError('exact rational required')
    x = Q(x)
    if max(x.numerator.bit_length(), x.denominator.bit_length()) > 128:
        raise ValueError('input too large')
    return x


def positive(t):
    if isinstance(t, str):
        return t in ('1', 'r')
    op, a, b = t
    return (positive(a) or positive(b)) if op == '+' else positive(a) and positive(b) if op == '*' else positive(a)


def validate(t, budget=7):
    if isinstance(t, str):
        if t not in LEAVES or budget < 1:
            raise ValueError('invalid leaf')
        return 1
    if budget < 3 or type(t) is not tuple or len(t) != 3 or t[0] not in ('+', '*', '/'):
        raise ValueError('invalid expression')
    op, a, b = t
    n = 1 + validate(a, budget-2) + validate(b, budget-2)
    if n > budget or (op == '/' and not positive(b)):
        raise ValueError('expression outside safe domain')
    return n


def grammar(nodes=7):
    """All positive-domain trees within the declared grammar, commutative symmetry pruned."""
    if type(nodes) is not int or not 1 <= nodes <= 7:
        raise ValueError('node budget 1..7')
    levels = {1: LEAVES}
    for n in range(3, nodes+1, 2):
        out = set()
        for i in range(1, n-1, 2):
            for a in levels[i]:
                for b in levels[n-1-i]:
                    if repr(a) <= repr(b):
                        out.update((('+', a, b), ('*', a, b)))
                    if positive(b):
                        out.add(('/', a, b))
        levels[n] = tuple(sorted(out, key=repr))
    return tuple(t for level in levels.values() for t in level)


def value(t, r, s):
    if isinstance(t, str):
        return {'1': Q(1), 'r': r, 's': s}[t]
    op, a, b = t
    x, y = value(a, r, s), value(b, r, s)
    return x+y if op == '+' else x*y if op == '*' else x/y


def symbolic(t):
    if isinstance(t, str):
        return {'1': sp.Integer(1), 'r': R, 's': S}[t]
    op, a, b = t
    x, y = symbolic(a), symbolic(b)
    return x+y if op == '+' else x*y if op == '*' else x/y


@dataclass(frozen=True)
class Observation:
    lab: str
    run: str
    r: Q
    s: Q
    low: Q
    high: Q

    def __post_init__(self):
        if not all(isinstance(x, str) and x.strip() for x in (self.lab, self.run)):
            raise ValueError('provenance required')
        for k in ('r', 's', 'low', 'high'):
            object.__setattr__(self, k, rational(getattr(self, k)))
        if self.r <= 0 or not 0 <= self.s <= 1 or self.low > self.high:
            raise ValueError('invalid observation')


def digest(rows):
    return sha256(json.dumps([[d.lab,d.run,*map(str,(d.r,d.s,d.low,d.high))] for d in rows], separators=(',', ':')).encode()).hexdigest()


def records(rows):
    a = tuple(rows)
    if not 1 <= len(a) <= 32 or not all(isinstance(x, Observation) for x in a) or len({(x.lab,x.run) for x in a}) != len(a):
        raise ValueError('bounded unique observations required')
    return a


def propose(train, nodes=7):
    """Training-only enumeration; freeze exact scale interval, deduplicate rational functions."""
    a = records(train)
    if len({(x.r,x.s) for x in a}) < 3:
        raise ValueError('three training conditions required')
    out = {}; tested = 0
    for t in grammar(nodes):
        tested += 1
        lo, hi = Q(-10), Q(10)
        for d in a:
            v = value(t,d.r,d.s)
            if v:
                lo, hi = max(lo,d.low/v), min(hi,d.high/v)
            elif not d.low <= 0 <= d.high:
                lo, hi = Q(1), Q(0)
            if lo > hi:
                break
        if lo > hi or lo == hi == 0:
            continue
        e = sp.cancel(symbolic(t))
        key = str(e)
        if key not in out:
            out[key] = (t,lo,hi)
    return {'train_digest':digest(a),'nodes':nodes,'tested':tested,'candidates':tuple(out.values())}


def replay(train, holdout, proposal, references=()):
    """Recompute training fit and exact held-out prediction with independent symbolic evaluation."""
    a,b = records(train),records(holdout)
    if {d.lab for d in a}&{d.lab for d in b} or {(d.r,d.s) for d in a}&{(d.r,d.s) for d in b}:
        raise ValueError('disjoint labs and conditions required')
    if proposal != propose(a, proposal['nodes']):
        raise ValueError('proposal does not replay')
    refs = tuple(sp.cancel(symbolic(t)) for t in references if validate(t))
    out = []
    for t,lo,hi in proposal['candidates']:
        validate(t); e = sp.cancel(symbolic(t)); preds = []
        for d in b:
            v = Q(e.subs({R:sp.Rational(d.r),S:sp.Rational(d.s)}))
            preds.append((min(lo*v,hi*v),max(lo*v,hi*v)))
        robust = all(d.low <= l <= h <= d.high for d,(l,h) in zip(b,preds))
        # Compare shape modulo nonzero constant scaling, not global literature novelty.
        known = any(ref != 0 and not sp.cancel(e/ref).free_symbols for ref in refs)
        out.append(dict(tree=t,expression=str(e),scale=(lo,hi),predictions=tuple(preds),robust=robust,reference_equivalent=known,physical_success=False))
    return tuple(out)


def reciprocal_potential(tree):
    """U=E0*f((z2-z1)/L0,s), E0 joules, L0 metres; s dimensionless."""
    validate(tree)
    e = symbolic(tree); z1,z2,L0,E0 = sp.symbols('z1 z2 L0 E0', real=True)
    U = E0*e.subs(R,(z2-z1)/L0)
    f1,f2 = -sp.diff(U,z1),-sp.diff(U,z2)
    return U,f1,f2,sp.simplify(f1+f2),-sp.diff(U,S)


def axiom_replay(matmul, matrix, vector):
    """Optional caller-supplied AXIOM-GTC matmul contract; independently check exact output."""
    a = [[rational(x) for x in row] for row in matrix]; b = [rational(x) for x in vector]
    if not a or not b or len(a)>32 or len(b)>32 or any(len(row)!=len(b) for row in a):
        raise ValueError('bounded matrix required')
    expected = [[sum(x*y for x,y in zip(row,b))] for row in a]
    actual = matmul(a,[[x] for x in b])
    if actual != expected or any(type(x) not in (int,Q) for row in actual for x in row):
        raise ArithmeticError('external exact replay mismatch')
    return expected
