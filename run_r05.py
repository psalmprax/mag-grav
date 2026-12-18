"""Reproducible, synthetic benchmarks. No lab data."""
import csv,json
import numpy as np
from scipy.constants import h,k
from r05_nv import ensemble,GAMMA
from r05_screen import candidates
from r05_manybody import model,equilibrium,sparse_ground
from r05_measurement import FIELDS,synthetic,estimate,load_csv
from r05_resonance import amplitude,square_fundamental

def main():
    G=np.diag([-25.,-25.,50.]); B=[0,0,.03]; n=[1e12]*4
    f0=ensemble(B,G,n); f1=ensemble(B,G,n,mode='dephased_m0')
    H,M=model([.5]*12,[(i,i+1,k) for i in range(11)],[k]*12,.1)
    a=synthetic(); path='synthetic_measurements.csv'
    with open(path,'w',newline='') as f:
        w=csv.writer(f); w.writerow(FIELDS); w.writerows(a)
    bad=a.copy(); bad[:,6]=1e-8
    c=list(candidates())
    out={'nv_example':{'B_T':B,'gradient_T_m':G.tolist(),'counts':n,'thermal_force_N':f0.tolist(),'idealized_prepared_force_N':f1.tolist(),'difference_N':(f1-f0).tolist(),'min_fully_polarized_spins_for_5nN_at_50Tm':5e-9/(50*h*GAMMA),'max_moment_per_spin_Am2':h*GAMMA},'candidate_screen':{'total':len(c),'shape_certified':sum(r['shape_certified'] for _,_,r in c),'strict_isolation_thrust':sum(r['strict_isolation_thrust'] for _,_,r in c)},'mixed_spin_thermal':equilibrium(*model([2,2.5],[(0,1,10*k)],[2*k,2*k],.1),120),'sparse_ground':sparse_ground(H),'synthetic_measurement':estimate(load_csv(path),3e-10),'artifact_limited_measurement':estimate(bad,3e-10),'oscillator':{'sinusoidal_force_amplitude_N':5e-9,'displacement_amplitude_m':amplitude(.000128,17.6,55,17.6,5e-9),'square_5nN_step_48pct_amplitude_m':amplitude(.000128,17.6,55,17.6,square_fundamental(5e-9,.48))}}
    print(json.dumps(out,indent=2,allow_nan=False))
if __name__=='__main__': main()
