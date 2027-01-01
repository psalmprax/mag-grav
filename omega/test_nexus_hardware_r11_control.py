import math
import pytest
if __package__:
    from .nexus_hardware_r11_control import Exchange,simulate,plan,probability,derivative
else:
    from nexus_hardware_r11_control import Exchange,simulate,plan,probability,derivative
import numpy as np

def test_exchange_and_design():
    r=simulate(Exchange(24,"sin2",1.,0.),steps=96)
    assert r["unitary_error"]<1e-10 and r["leakage"]<1e-5
    with pytest.raises(ValueError):simulate(Exchange(-1,"flat",1.,0.))
    v=np.array([math.log(260),.02,.40,.50])
    a=plan(v,16);assert len(a)==16 and all(0<=probability(v,t,p)<=1 for t,p in a)
    t,p=a[0];g=derivative(v,t,p)
    eps=1e-6
    numerical=np.array([(probability(v+eps*np.eye(4)[i],t,p)-probability(v-eps*np.eye(4)[i],t,p))/(2*eps)for i in range(4)])
    assert np.allclose(g,numerical,rtol=1e-4,atol=1e-5)
