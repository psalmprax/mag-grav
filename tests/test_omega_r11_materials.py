import pytest
from omega.omega_r11_materials import kepler_invariant,equilibrium_reference
def test_known_law_diagnostic_and_invalid():
    assert kepler_invariant([1,4],[1,8])['relative_std']==0
    with pytest.raises(ValueError):kepler_invariant([1,0],[1,8])
    with pytest.raises(ValueError):equilibrium_reference('unknown')
def test_equilibrium_reference_is_stable():
    pytest.importorskip('ase')
    pytest.importorskip('scipy')
    r=equilibrium_reference('Cu')
    assert r['converged'] and r['local_minimum_stencil'] and r['relative_error']<.1
