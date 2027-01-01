import numpy as np
import pytest
if __package__:
    from .nexus_hardware_r13_control import local_channel,cnot_sequence,cnot_channel,draw,Wave
else:
    from nexus_hardware_r13_control import local_channel,cnot_sequence,cnot_channel,draw,Wave

def test_channel_and_decomposition():
    s=local_channel(1.,50000.,80000.,5.,.021)
    assert np.max(abs(np.einsum("xxij->ij",s)-np.eye(3)))<1e-10
    assert np.min(np.linalg.eigvalsh(s.transpose(2,0,3,1).reshape(9,9)))>-1e-10
    assert sum(r is None for r in cnot_sequence()[0])==2
    with pytest.raises(ValueError):local_channel(1.,-1.,80000.,5.,.021)

def test_exchange_subchannel():
    s=draw(np.random.default_rng(7),1,np.array([[100.,150.]]))
    d=cnot_channel(Wave(24,.995,0.,(-.24,-.24,-.24),0.),s,32)
    assert d["survival"]>0 and abs(sum(d["probabilities"].values())+d["leakage"]-1)<1e-9
    assert all(v>=0 for v in d["probabilities"].values())
