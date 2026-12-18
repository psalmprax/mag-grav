"""Reproduce long-duration returning-characteristic cavity benchmarks."""
import json
from pathlib import Path
from r30_return import ReturningCavity


def benchmark(end,**kw):
    m=ReturningCavity(**kw); a=m.initial
    samples=[m.advance(end*i/400) for i in range(401)]
    errs={k:max(abs(s[k]-a[k]) for s in samples) for k in ('energy','momentum','invariant_mass','left_material','right_material')}
    errs['center']=max(abs(s['center']-(a['center']+s['time']*a['momentum']/a['energy'])) for s in samples)
    return dict(initial=a, final=samples[-1], max_sampled_errors=errs, sample_count=len(samples),
                inner_events=len(m.events),outer_events=len(m.outer_events),returning_inner_events=sum(e['returning'] for e in m.events),
                outer_events_by_side=[sum(e[1]==j for e in m.outer_events) for j in (0,1)],
                radiation_retained_fraction=samples[-1]['radiation_energy']/a['radiation_energy'],
                maximum_gap=max(s['right']-s['left'] for s in samples),samples=[samples[i] for i in (0,40,80,160,240,320,400)])

if __name__=='__main__':
    result=dict(model='1+1 hard-phase elastic rods, both free outer ends, returning characteristics',one_pulse=benchmark(100),balanced=benchmark(80,lo=.3,hi=.7,counter_intensity=.15),short_asymmetric=benchmark(22,length=2,intensity=.1,counter_intensity=.05))
    Path(__file__).with_name('results_r30.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    for k,d in result.items():
        if isinstance(d,dict): print(k, json.dumps({j:v for j,v in d.items() if j!='samples'},indent=2))
