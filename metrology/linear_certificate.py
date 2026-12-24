"""Independent exact proof for scalar observations u^T A^n v over GF(1000003)."""
from hashlib import sha256
import json

FIELD = 1_000_003


def _canonical(obj):
    return json.dumps(obj,sort_keys=True,separators=(",",":"),allow_nan=False).encode()


def _vec(x,n):
    if (type(x) is not list or len(x)!=n or
            any(type(v) is not int or not 0<=v<FIELD for v in x)):
        raise ValueError("noncanonical field vector")


def check(system, candidate, *, backend="numpy"):
    """Prove all indices by a finite Krylov witness plus Cayley-Hamilton.

    If r = (A^k+c1 A^(k-1)+...+ck I)v, then the recurrence
    residual at index k+j is u^T A^j r. CH implies the first d
    vanishing residuals force all later ones to vanish. Check the
    initial observations too. No inference-engine dependency.
    """
    if set(system)!={"matrix","left","right","modulus"} or system["modulus"]!=FIELD:
        raise ValueError("wrong system")
    A,u,v=system["matrix"],system["left"],system["right"]
    if type(A) is not list or not 1<=len(A)<=128:
        raise ValueError("invalid dimension")
    d=len(A)
    for row in A:
        _vec(row,d)
    _vec(u,d); _vec(v,d)
    if (set(candidate)!={"modulus","initial","lag","observed"} or
            candidate["modulus"]!=FIELD or type(candidate["lag"]) is not list):
        raise ValueError("wrong recurrence")
    lag,initial=candidate["lag"],candidate["initial"]
    k=len(lag)
    if not 0<=k<=d or type(candidate["observed"]) is not int or not max(8,2*k+4)<=candidate["observed"]<=512:
        raise ValueError("unsupported degree or observation record")
    _vec(lag,k); _vec(initial,k)
    if backend == "numpy":
        import numpy as np
        matrix = np.asarray(A, dtype=np.int64)
        left = np.asarray(u, dtype=np.int64)
        right = np.asarray(v, dtype=np.int64)
        # Each unscaled dot product is bounded by 128*(FIELD-1)**2,
        # and Horner's scaled vector addition by FIELD**2.
        residual_state = right.copy()
        state = right.copy()
        for index, coefficient in enumerate(lag):
            if int(left @ state % FIELD) != initial[index]:
                raise ValueError("incorrect initial value")
            state = (matrix @ state) % FIELD
            residual_state = (matrix @ residual_state + coefficient * right) % FIELD
        residual = [0] * d
        for index in range(d):
            if not np.any(residual_state):
                break
            if int(left @ residual_state % FIELD):
                raise ValueError(f"nonzero Krylov residual at {index}")
            residual_state = (matrix @ residual_state) % FIELD
    elif backend == "python":
        def dot(x,y):
            return sum(a*b for a,b in zip(x,y))%FIELD
        def advance(x):
            return [dot(row,x) for row in A]
        # Horner evaluation of the monic annihilator on v. Independent of
        # the discovery algorithm or execution polynomial representation.
        r=v[:]
        x=v[:]
        for j,c in enumerate(lag):
            if dot(u,x)!=initial[j]:
                raise ValueError("incorrect initial value")
            x=advance(x)
            r=[(a+c*b)%FIELD for a,b in zip(advance(r),v)]
        residual=[]
        for j in range(d):
            y=dot(u,r)
            residual.append(y)
            if y:
                raise ValueError(f"nonzero Krylov residual at {j}")
            r=advance(r)
    else:
        raise ValueError("unknown verification backend")
    return dict(status="proved",scope="all nonnegative indices over declared finite field",
                dimension=d,order=k,checks=d,system_sha256=sha256(_canonical(system)).hexdigest(),
                recurrence_sha256=sha256(_canonical(candidate)).hexdigest(),
                witness_sha256=sha256(_canonical(residual)).hexdigest())


def replay(system,candidate,receipt):
    if check(system,candidate)!=receipt:
        raise ValueError("certificate changed")
    return True


def cache_assessment(record):
    """Independently replay byte counts and break-even at each tested index.

    This checks the arithmetic of the receipt, not the authenticity of
    the underlying latency or allocator measurements. Count retained int64
    array payload, excluding Python objects and transient source arrays.
    """
    from statistics import median
    d=record["proof"]["dimension"]
    k=record["proof"]["order"]
    if not (type(d) is int and type(k) is int and 0<=k<=d<=128 and d>=1):
        raise ValueError("invalid certified dimensions")
    rows=record["rows"]
    if (type(rows) is not list or not rows or any(type(r["index"]) is not int or
            not 0<=r["index"]<2**63 or r["dimension"]!=d or r["order"]!=k for r in rows)):
        raise ValueError("invalid query receipts")
    bits=max(1,max(r["index"].bit_length() for r in rows))
    expected=dict(cached=8*(bits*d*d+2*d),compact=8*(bits*k*k+3*k))
    if record["cache_bytes"]!=expected:
        raise ValueError("retained cache bytes mismatch")
    setup={}
    for key in ("prepare_ns","cache_ns","compact_ns","discovery_ns","proof_ns"):
        n=record[key]
        if type(n) is not int or n<=0:
            raise ValueError("invalid setup")
        setup[key]=n
    dense=setup["prepare_ns"]+setup["cache_ns"]
    compact=setup["prepare_ns"]+setup["discovery_ns"]+setup["proof_ns"]+setup["compact_ns"]
    queries=[]
    for row in rows:
        times={}
        for arm in ("cached","compact"):
            samples=row["ns"][arm]
            if type(samples) is not list or len(samples)!=3 or any(type(n) is not int or n<=0 for n in samples):
                raise ValueError("invalid query times")
            times[arm]=median(samples)
        saving=times["cached"]-times["compact"]
        extra=max(0,compact-dense)
        # Repeated identical query profile; not a forecast of another device.
        break_even=(extra+saving-1)//saving if saving>0 else None
        queries.append(dict(index=row["index"],cached_ns=times["cached"],compact_ns=times["compact"],
                            break_even_queries=break_even))
    return dict(bytes=expected,setup_ns=dict(cached=dense,compact=compact),queries=queries,
                qualification="retained array payload and repeated identical query profile")
