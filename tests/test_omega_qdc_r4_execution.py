import numpy as np
from omega.omega_qdc_fault_execution import simulate_batch,extraction

def test_fault_batch():
    g=[('RESET',2),('H',2),('CX',2,0),('H',2),('MEASURE',2)]
    x,z,s=simulate_batch(2,g,[1,2],[2,0],[1,2])
    assert x.tolist()==[1,0] and z.tolist()==[0,1] and s.tolist()==[0,0]
    assert extraction(2,[3],1)
