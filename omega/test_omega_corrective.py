import numpy as np
import pytest
from omega.omega_calibration_benchmark import calibrate
from omega.omega_partial_dynamics import fit,design

def test_no_residual_degrees_of_freedom():
    with pytest.raises(ValueError):calibrate([1,2,3,4],[1,-1,1,-1],[0,1,2,3],[1,1,1,2])

def test_nonfinite_and_misaligned():
    with pytest.raises(ValueError):calibrate([1,2,3,4,5],[1,-1,1,-1,1],[0,1,2,3,4],[1,1,1,2,np.nan])
    with pytest.raises(ValueError):calibrate([1,2,3,4,5],[1,-1],[0,1,2,3,4],[1,1,1,2,3])

def test_constrained_ordinary_fit():
    x=np.random.default_rng(42).normal(size=(60,2));y=-design(x)@np.array([1.,-.7,.2])
    assert fit(x,y,False,constrained=False)[1]<0
    assert np.all(fit(x,y,False,constrained=True)>=0)
