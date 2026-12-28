from omega.omega_adelic_dynamics import gauge_trajectory
import pytest
def test_gauge():
    r=gauge_trajectory([[1,1],[0,1]],[[1,0],[2,1]],[1,3],12)
    assert r['original_path'][-1]==[37,3]
    assert r['transformed_path'][-1]==[37,77]
    with pytest.raises(ValueError):gauge_trajectory([[1,1],[0,1]],[[2,0],[0,1]],[1,3],12)
