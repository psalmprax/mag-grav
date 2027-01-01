if __package__:
    from .nexus_hardware_physics import simulate,Pulse,leakage_markov,heat_proxy
else:
    from nexus_hardware_physics import simulate,Pulse,leakage_markov,heat_proxy
def test_physics():
    p=Pulse(24,0.,1.,0.)
    a=simulate(p,steps=96);b=simulate(p,steps=384)
    assert a["unitary_error"]<1e-10 and b["unitary_error"]<1e-10
    assert abs(a["infidelity"]-b["infidelity"])<1e-4
    assert leakage_markov(.001,.9,100)<leakage_markov(.001,.01,100)
    assert heat_proxy(20,100,20,100000)["mk_total_uw"]>0
