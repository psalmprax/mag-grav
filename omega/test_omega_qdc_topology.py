from .omega_qdc_topology import edges_for,route
def test_swaps_reversible_and_connected():
    e=edges_for('line',5);g=route(5,[('CCX',0,2,4)],e,tuple(range(5)))
    i=next(i for i,v in enumerate(g) if v[0]=='CCX')
    assert g[:i]==g[i+1:][::-1]
    assert sorted(g[i][1:])==list(range(min(g[i][1:]),min(g[i][1:])+3))

def test_retained_layout_reduces_repeated_nonlocal_gate_overhead():
    e=edges_for('line',6);g=[('CX',0,5)]*5
    a=route(6,g,e,tuple(range(6)))
    b=route(6,g,e,tuple(range(6)),retain=True)
    assert sum(x[0]=='SWAP' for x in b)<sum(x[0]=='SWAP' for x in a)
    # Independent permutation replay of the concrete SWAP instructions.
    q=list(range(6))
    for op,*w in b:
        if op=='SWAP':q[w[0]],q[w[1]]=q[w[1]],q[w[0]]
        else:assert [q[i] for i in w]==[0,5]
    assert q==list(range(6))
