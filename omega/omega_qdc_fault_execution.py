"""Experimental native-NumPy Clifford fault propagation, actual CPU execution.
The model is Pauli faults inserted after declared Clifford gates; reset and
measurement are ideal except explicitly injected X/Z Pauli errors. This is
not an actual quantum processor or a complete fault-tolerant extraction design.
"""
import numpy as np

def extraction(n,checks,rounds=2):
    if not 1<=n<=16 or not 1<=rounds<=4:raise ValueError('extraction dimensions')
    g=[]
    for _ in range(rounds):
        for r in checks:
            g.append(('RESET',n));g.append(('H',n))
            for q in range(n):
                x=(r>>q)&1;z=(r>>(n+q))&1
                if x and z:g.extend((('SDG',q),('CX',n,q),('S',q)))
                elif x:g.append(('CX',n,q))
                elif z:g.append(('CZ',n,q))
            g.extend((('H',n),('MEASURE',n)))
    return g

def simulate_batch(n,g,loc,wire,axis):
    """One explicit fault per shot. Bitmask propagation vectorized on real CPU."""
    loc=np.asarray(loc,dtype=np.int64);wire=np.asarray(wire,dtype=np.int64);axis=np.asarray(axis,dtype=np.int64)
    if loc.shape!=wire.shape or loc.shape!=axis.shape or loc.ndim!=1 or np.any(loc<0) or np.any(loc>=len(g)) or np.any(wire<0) or np.any(wire>n) or np.any(axis<1) or np.any(axis>3):raise ValueError('fault shape')
    x=np.zeros(len(loc),np.uint64);z=x.copy();syndrome=x.copy();s=0
    one=np.uint64(1);m=np.left_shift(one,wire.astype(np.uint64))
    for j,(op,*q) in enumerate(g):
        a=np.uint64(1<<q[0])
        if op=='RESET':x&=~a;z&=~a
        elif op=='H':
            d=(x^z)&a;x^=d;z^=d
        elif op in ('S','SDG'):z^=x&a
        elif op=='CX':
            b=np.uint64(1<<q[1]);x^=np.where(x&a,b,np.uint64(0));z^=np.where(z&b,a,np.uint64(0))
        elif op=='CZ':
            b=np.uint64(1<<q[1]);z^=np.where(x&a,b,np.uint64(0))^np.where(x&b,a,np.uint64(0))
        elif op=='MEASURE':
            syndrome|=np.where(x&a,np.uint64(1<<s),np.uint64(0));s+=1
        else:raise ValueError('gate')
        mask=loc==j
        x^=np.where(mask&(axis&1!=0),m,np.uint64(0));z^=np.where(mask&(axis&2!=0),m,np.uint64(0))
    data=np.uint64((1<<n)-1);return x&data,z&data,syndrome
