"""Independent finite-degree proof: multiply the Euler product using integers."""


def prove(branches, degree):
    if type(degree) is not int or not 1<=degree<=8192 or not 1<=len(branches)<=4:
        raise ValueError("invalid proof bound")
    proposed=[1]+[0]*degree
    for b in branches:
        a,s,d,signs=b["start"],b["step"],b["bend"],b["signs"]
        if (any(type(v) is not int for v in (a,s,d)) or min(a,s)<1 or d<0
                or not 1<=len(signs)<=4 or any(type(c) is not int or abs(c)!=1 for c in signs)):
            raise ValueError("invalid recurrence")
        for i in range(degree):
            j=a+i*s+d*i*(i-1)//2
            if j>degree:
                break
            if proposed[j]:
                raise ValueError("support collision")
            proposed[j]=signs[i%len(signs)]
    # Independent finite polynomial product in Z[q]/(q**(degree+1)).
    actual=[1]+[0]*degree
    for k in range(1,degree+1):
        for i in range(degree,k-1,-1):
            actual[i]-=actual[i-k]
    if actual!=proposed:
        raise ValueError("coefficient proof failed")
    return {"degree":degree,"nonzero":sum(x!=0 for x in actual)}
