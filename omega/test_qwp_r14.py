import numpy as np
import pytest
if __package__:
    from .qwp_adaptive_control import RegimeFilter, MultiProbeFilter
else:
    from qwp_adaptive_control import RegimeFilter, MultiProbeFilter

def test_pilot_causality_and_guard():
    a=np.array([[.9,.1],[.1,.9]])
    f=RegimeFilter(a)
    w=f.update(np.zeros(50,dtype=int));assert w[0]>.999
    old=f.weights.copy()
    with pytest.raises(ValueError):f.update(np.array([2]))
    assert np.array_equal(f.weights,old)
    assert not f.advisory(1,dwell=0)["request_recalibration"]
    assert f.advisory(1,dwell=2)["request_recalibration"]
    m=MultiProbeFilter([a,a])
    assert m.update([np.ones(10,dtype=int)]*2)[1]>.99
    assert m.choose([[.1,.8],[.8,.1]],0)[0]==1
    with pytest.raises(ValueError):m.update([np.ones(5,dtype=int)])
