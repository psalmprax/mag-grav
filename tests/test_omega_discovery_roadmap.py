from fractions import Fraction
import numpy as np
import pytest
from omega.omega_discovery_roadmap import audit_passivity,passive_trajectory,fit_inverse_power,probe_panel,falsify

def test_passive_energy_audit_detects_changed_path():
    path=passive_trajectory(1,2,.2,1.)
    r=audit_passivity(path)
    assert r['total_energy_balance_error']<1e-10 and r['load_mechanical_energy']<r['initial_energy']
    path['path'][12][0]+=1
    assert audit_passivity(path)['max_equation_residual']>.1
    with pytest.raises(ValueError):passive_trajectory(1,2,.2,-1)
    with pytest.raises(ValueError):passive_trajectory(float('nan'),2,1,1)

def test_laws_and_probe_falsification():
    r=[2,3,4];y=[Fraction(12,x*x) for x in r]
    assert fit_inverse_power(r,y)[0]==(0,2,12)
    p=np.array([[1.,1.,1.],[1.,2.,4.],[1.,3.,5.]])
    out=probe_panel(p,1);assert out['probes']==(1,) or out['probes']==(2,)
    assert falsify(p,p[1],out['probes'],0)==(1,)
    with pytest.raises(ValueError):probe_panel([[0.,float('inf')],[0.,1.]],1)
    with pytest.raises(ValueError):falsify(p,p[1],[0,0],.1)
