"""Reproducible R3.6 synthetic investigation and measured phase-marker registry."""
import json, math
from pathlib import Path
from r36_finite import Model, exterior_budget, exterior_ratio, critical, C, G

def main():
    grids=[dict(n=n,**Model(n=n).static()) for n in (64,128,256,512)]
    independent=Model().independent()
    target=.9*9.80665; R=.1; mr=1.
    cases=[]
    for beta in (1.,.1,.01,.001):
        b=exterior_budget(target,R,mr,beta)
        scale=b['surface_chi']/grids[-1]['surface']
        unit=C**4/(8*math.pi*G)*R*scale**2
        cases.append(dict(beta=beta,**b,canonical_scale_per_model_field=scale,dimensionless_energy_unit_J=unit,independent_exterior_energy_J=unit*grids[-1]['exterior_energy']))
    data=dict(scope='Synthetic static sphere, canonical positive quadratic exterior, weak conformal test body. No source-to-gravity calibration or net propulsion.',threshold_q0=(critical(1.)**2+1)/8,activation=[dict(q0=q,**Model(q0=q).static()) for q in (0.,.5,.65,.7,.8,.9)],grids=grids,independent=independent,surface_relative_error=abs(grids[-1]['surface']/independent['surface']-1),convergence_ratio=abs((grids[0]['surface']-grids[1]['surface'])/(grids[1]['surface']-grids[2]['surface'])),budget=dict(target_m_s2=target,radius_m=R,muR=mr,cases=cases,force_ratio_at_two_radii=exterior_ratio(2,mr),force_ratio_at_five_radii=exterior_ratio(5,mr)))
    assert all(abs(c['independent_exterior_energy_J']/c['exterior_energy_J']-1)<1e-12 for c in cases)
    Path('results_r36.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    evidence=dict(source='https://doi.org/10.1073/pnas.2316438121',published='2024-06-25',source_location='Results, Fig. 2 and caption',sample_verwey_transition_K=117,reported_initial_temperature_K=80,probe_surface_sensitivity_approx_nm=5,records=[dict(wavelength_nm=800,incident_fluence_mJ_cm2=2.9,incident_fluence_J_m2=29,maximum_reported_longitudinal_strain=-.0006,formation_time_approx_ps=50,recovery_not_complete_at_ps=1300,fit_time_constants_ps=[[16.,5.],[10.7,1.5],[20.1,4.2]]),dict(wavelength_nm=400,incident_fluence_mJ_cm2=1.2,incident_fluence_J_m2=12,reported_longitudinal_strain=.004,formation_time_approx_ps=50,no_recovery_observed_through_ps=300,fit_time_constants_ps=[[13.3,2.]])],notes=['Strain values approximate, not scalar-field amplitudes. Time constant pairs are reported fit value and uncertainty.','The discussion separately uses a 90 K reference monoclinic angle; do not infer identical conditions from that comparison.','Incident fluence is not absorbed energy, switching work, or an activation energy per unit volume. Surface sensitivity is not optical penetration depth.','No mapping to q0, g, K, D, lambda, beta or canonical scale. No gravity observable measured.'])
    Path('material_markers_r36.json').write_text(json.dumps(evidence,indent=2,allow_nan=False)+'\n')
if __name__=='__main__': main()
