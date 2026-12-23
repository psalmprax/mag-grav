"""Plan measurements on a verified continuous diamond cover (model units)."""
from fractions import Fraction as Q
import json
from pathlib import Path
from .validated_diamond import S,replay_cover

def design(cover,*,errors=('0.0001','0.00001','0.001','0.001'),costs=(2,3,1,1),tolerance=None):
    """Residual errors are independent conditional on a validated rate cell."""
    from axiom_gtc.optimal_resolution import optimize
    if cover['status']!='covered' or cover['scale']!=S or cover.get('pending'):
        raise ValueError('require full cover')
    keys=('target','signed_work','loss','bare')
    scale=10**6
    if len(errors)!=len(keys) or any(Q(v)<0 for v in errors):raise ValueError('invalid errors')
    rows=sorted(cover['cells'],key=lambda x:Q(x['rate'][0]))
    bounds=[tuple(map(Q,r['rate'])) for r in rows]
    if not bounds or any(a>b for a,b in bounds) or any(b!=c for (_,b),(c,_) in zip(bounds,bounds[1:])):
        raise ValueError('invalid cover topology')
    def ticks(a,b):return (a*scale)//1,-((-b*scale)//1)
    target=[ticks(a,b) for a,b in bounds]
    lo=[];hi=[]
    for k,error in zip(keys,errors):
        intervals=[]
        for row in rows:
            a,b=row['enclosure'][k]
            intervals.append(ticks(Q(a,S)-Q(error),Q(b,S)+Q(error)))
        lo.append([a for a,_ in intervals]);hi.append([b for _,b in intervals])
    r=optimize(lo,hi,list(costs),target,depth=4,tolerance=tolerance)
    return dict(observables=keys,errors=errors,costs=costs,scale=scale,
                lower=lo,upper=hi,targets=target,design=r,physical_success=False)

if __name__=='__main__':
    data=json.loads(Path(__file__).with_name('validated_diamond_results.json').read_text())
    cover=data['rate_cover']
    checked=replay_cover(cover)
    print(json.dumps(dict(**design(cover),validated_cells=checked),indent=2))
