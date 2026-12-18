"""Reproduce R3.7 benchmark JSON. Run from repository directory."""
import json, math
from pathlib import Path
import r37_breadth as m


def main():
    n=m.spin_proxy()
    slab=[{'gap_m':d,'point_limit_approx_m_s2':m.slab_acceleration(d,.001,1e-12,m.HISTORICAL_RANGE,n,m.HISTORICAL_G),
           'mean_acceleration_m_s2':m.slab_acceleration(d,.001,.01,m.HISTORICAL_RANGE,n,m.HISTORICAL_G)} for d in [20e-6,100e-6,.001,.01]]
    cylinder=[]
    for d,r,t in [(1,2,3),(.2,.8,.5),(2,.4,1),(3,10,5)]:
        args=(d*20e-6,r*20e-6,t*20e-6,20e-6,n,m.HISTORICAL_G)
        v=m.cylinder_point_acceleration(*args);ref=m.cylinder_point_independent(*args)
        cylinder.append({'geometry_m':list(args[:3]),'analytic_m_s2':v,'quadrature_m_s2':ref,'relative_error':abs(v-ref)/abs(ref)})
    band=[]
    for t1,t2 in [(1,2),(2,1)]:
        for theta in [0,math.pi/2,math.pi]:
            b=m.ssh_band(t1,t2,4e-10,theta/4e-10)
            band.append({'t1_eV':t1,'t2_eV':t2,'ka':theta,'winding':m.ssh_winding(t1,t2),**b,'effective_mass_over_electron_mass':1/(b['inverse_mass_kg_inv']*m.m_e)})
    stress={axis:m.casimir_static_stress(1,1e-7,1e-5,.6,axis) for axis in ['x','y','z']}
    result={'scope':'synthetic conditional models, no detected force or physical device',
            'spin':{'magnetization_A_m':480e3,'spin_only_fraction_assumed':1,'spin_density_proxy_m3':n,'historical_coupling_limit':m.HISTORICAL_G,'range_m':m.HISTORICAL_RANGE,'source_thickness_m':.001,'target_thickness_m':.01,'slab':slab,'cylinder_validation':cylinder},
            'casimir':{'area_m2':1,'gaps':[{'gap_m':d,**m.casimir(1,d)} for d in [1e-6,1e-7,1e-8]],'cycle':m.casimir_cycle(1,2e-7,1e-7),'static_stress':stress},
            'ssh':{'lattice_period_m':4e-10,'branch':'upper','band':band,'rest_mass_change_1eV_kg':m.com_mass_change(m.electron_volt)}}
    Path('results_r37.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print('max cylinder relative discrepancy',max(x['relative_error'] for x in cylinder))
    print('maximum boost energy residual J',max(abs(x['energy_J']-x['expected_energy_J']) for x in stress.values()))
    print('maximum boost momentum*c residual J',max(abs(x['momentum_times_c_J']-x['expected_momentum_times_c_J']) for x in stress.values()))

if __name__=='__main__': main()
