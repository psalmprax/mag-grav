"""Reproduce R3.3 synthetic threshold and symmetry benchmarks."""
import json, math
from pathlib import Path
from r33_threshold import critical, solve, activation_threshold, independent_bvp
from r33_spin import registry, design
from r32_predictions import HC

def benchmark():
    p=activation_threshold(1,1,9)
    center,surface=independent_bvp(3,1)
    return {'status':'synthetic_uncalibrated_models_only',
        'thresholds':[{'exterior_mass_radius':m,'critical_interior_mass_radius':critical(m)} for m in (0,.1,1,5,20)],
        'phase_threshold':p,'illustrative_radius_m':.1,
        'illustrative_critical_tachyonic_energy_eV':critical(1)*HC/.1,
        'phase_scan':[{'phase_fraction':v,**solve(math.sqrt(1+8*v),1,256)} for v in (0,.25,.4,.5,.75,1)],
        'refinement':[{'cells':n,**solve(3,1,n)} for n in (64,128,256,512)],
        'independent_collocation':{'center':center,'surface':surface},
        'spin_registry':registry(),'independent_reversal_design':design(),'locked_reversal_design':design(False),
        'physical_discovery_count':0,'calibrated_material_mappings':0}
if __name__=='__main__':
    Path(__file__).with_name('results_r33.json').write_text(json.dumps(benchmark(),indent=2,allow_nan=False)+'\n')
