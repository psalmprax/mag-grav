"""Reproduce the two cavity benchmarks (normalized c=rho0=1)."""
import json
from pathlib import Path
from r29_cavity import Cavity

def benchmark(**kwargs):
    m=Cavity(**kwargs); a=m.initial
    samples=[m.advance(i*19/380) for i in range(381)]
    errs={k:max(abs(s[k]-a[k]) for s in samples) for k in ('energy','momentum','invariant_mass','left_material','right_material')}
    errs['center']=max(abs(s['center']-(a['center']+s['time']*a['momentum']/a['energy'])) for s in samples)
    return dict(initial=a,final=samples[-1],max_sampled_errors=errs,sample_count=len(samples),
                leading_edge_interactions=sum(e['incident']>0 for e in m.events),event_count=len(m.events),
                reflected_edges_by_side=[sum(e['side']==j for e in m.events) for j in (0,1)],
                maximum_gap=max(s['right']-s['left'] for s in samples),
                radiation_retained_fraction=samples[-1]['radiation_energy']/a['radiation_energy'],
                samples=[samples[i] for i in (0,20,40,100,200,300,380)],events=m.events)

if __name__=='__main__':
    result=dict(model='1+1 hard-phase elastic rods, pre-outer-reflection domain',
                one_pulse=benchmark(),balanced_pulses=benchmark(lo=.3,hi=.7,counter_intensity=.15))
    Path(__file__).with_name('results_r29.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    for key in ('one_pulse','balanced_pulses'):
        d=result[key]; print(key, '\n', d['initial'],'\n',d['final'],'\n',d['max_sampled_errors'],'\n',d['event_count'],d['leading_edge_interactions'],d['radiation_retained_fraction'])
