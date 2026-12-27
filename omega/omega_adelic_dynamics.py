"""Exploratory exact finite dynamical analogue; not a new physical law.
Compare integer linear dynamics in rational-coordinate gauges with local
reduction; emit finite trajectories independently replayable by APEDP.
"""
from fractions import Fraction
def matvec(a,x):return [sum(c*v for c,v in zip(row,x)) for row in a]
def gauge_trajectory(a,b,x,steps):
    if not 1<=len(x)<=8 or type(steps) is not int or not 1<=steps<=128 or any(type(v) is not int or abs(v)>10**6 for v in x) or any(len(m)!=len(x) or any(len(r)!=len(x) or any(type(v) is not int or abs(v)>10**6 for v in r) for r in m) for m in (a,b)):raise ValueError('trajectory bounds')
    # b is a unimodular integer coordinate map with inverse obtained by exact elimination.
    n=len(x);m=[[Fraction(v) for v in row]+[Fraction(i==j) for j in range(n)] for i,row in enumerate(b)]
    for j in range(n):
        k=next((k for k in range(j,n) if m[k][j]),None)
        if k is None:raise ValueError('singular gauge')
        m[j],m[k]=m[k],m[j];p=m[j][j];m[j]=[v/p for v in m[j]]
        for k in range(n):
            if k!=j:
                p=m[k][j];m[k]=[u-p*v for u,v in zip(m[k],m[j])]
    bi=[r[n:] for r in m]
    if any(v.denominator!=1 for r in bi for v in r):raise ValueError('non-unimodular gauge')
    bi=[[int(v) for v in r] for r in bi]
    z=matvec(b,x);cols=[matvec(b,matvec(a,[r[j] for r in bi])) for j in range(n)]
    c=[list(r) for r in zip(*cols)];path=[list(x)];alt=[z]
    for _ in range(steps):path.append(matvec(a,path[-1]));alt.append(matvec(c,alt[-1]))
    return {'matrix':a,'gauge':b,'inverse':bi,'transformed':c,'original_path':path,'transformed_path':alt}
