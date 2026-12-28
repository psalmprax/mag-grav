from omega.omega_qdc_fault_tolerant import schedule,estimate

def test_magic_factory_and_idle_model():
    p={'edges':[(0,1)],'durations':{'T':3,'CX':2},'factories':1,'factory_period':4,'factory_location_cost':20,'factory_patches':10,'physical_error_ppm':1000,'threshold_ppm':10000,'risk_ppb':100000,'max_distance':31}
    g=[('T',0),('T',1),('CX',0,1)];r=schedule(2,g,p)
    assert [x['start'] for x in r]==[4,8,11]
    assert estimate(2,g,p,r)['status']=='MODEL_ESTIMATE_ONLY'
