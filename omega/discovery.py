"""Bounded observations, held-out candidate screening and live legacy controls."""
from dataclasses import dataclass
from math import isfinite, exp, pi
from fractions import Fraction
from omega.core import positive, nonnegative, G


@dataclass(frozen=True)
class Observation:
    lab: str
    run: str
    position: float
    estimate: float
    uncertainty: float
    artifact_bound: float

    def __post_init__(self):
        if not self.lab.strip() or not self.run.strip(): raise ValueError('provenance required')
        positive(self.position)
        nonnegative(self.uncertainty,self.artifact_bound)
        if not isfinite(self.estimate): raise ValueError('nonfinite observation')

    @property
    def interval(self):
        w=self.uncertainty+self.artifact_bound
        return self.estimate-w,self.estimate+w


def replication(observations):
    """Necessary interval consistency screen, not proof of independent labs or calibrated bounds."""
    obs=tuple(observations)
    if len(obs)<2 or len({o.lab for o in obs})<2 or len({(o.lab,o.run) for o in obs})!=len(obs):
        raise ValueError('distinct runs from at least two declared labs required')
    if len({o.position for o in obs})!=1: raise ValueError('matched condition required')
    lo=max(o.interval[0] for o in obs); hi=min(o.interval[1] for o in obs)
    return {'interval_N':(lo,hi),'consistent':lo<=hi,'positive_residual':lo<=hi and all(o.interval[0]>0 for o in obs),
            'physical_success':False}


def fit_power_laws(train, held_out, exponents=range(1,17), scale=1.):
    """Search F=A*(scale/r)^n, exact interval intersection in floating arithmetic.
    No training/validation run or lab overlap; no force-law discovery claim.
    """
    train,held_out,exponents=tuple(train),tuple(held_out),tuple(exponents)
    positive(scale)
    if not train or not held_out or not exponents or len(exponents)>16:
        raise ValueError('nonempty bounded search required')
    if any(type(n) is not int or not 1<=n<=16 for n in exponents): raise ValueError('unsupported exponent')
    if {o.lab for o in train}&{o.lab for o in held_out}: raise ValueError('hold out entire declared labs')
    combined=train+held_out
    if len({(o.lab,o.run) for o in combined})!=len(combined): raise ValueError('duplicate run')
    if len({o.position for o in train})<2 or not ({o.position for o in held_out}-{o.position for o in train}):
        raise ValueError('training and new held-out distances required')
    out=[]
    for n in exponents:
        def intersection(obs):
            a=[]
            for o in obs:
                x=(scale/o.position)**n
                if not isfinite(x) or x<=0: raise ValueError('unsupported distance ratio')
                lo,hi=o.interval; a.append((lo/x,hi/x))
            return max(x[0] for x in a),min(x[1] for x in a)
        lo,hi=intersection(train); l2,h2=intersection(held_out)
        out.append({'n':n,'training_interval_N':(lo,hi),'training_consistent':lo<=hi,
                    'held_out_consistent':max(lo,l2)<=min(hi,h2)})
    return out


def yukawa_strength(target_accel, mass, separation, range_m):
    """Hypothetical point-source repulsive Yukawa force relative to Newtonian gravity.
    Not applicable to Earth treated as a point at short interaction ranges.
    """
    positive(target_accel,mass,separation,range_m)
    x=separation/range_m
    if x>600: raise ValueError('outside numerical range')
    return target_accel*separation**2/(G*mass)*exp(x)/(1+x)


def legacy_controls():
    """Execute EDFI R0.1/R0.2 and Q-CERT R4.7, not stored results."""
    from edfi.induction import halfspace
    from edfi.arrays import example
    from self_lift.hermitian_response import bounds,replay
    ground,ideal,_=halfspace(1,.5,1000,1.)
    ordinary=example().optimum(1)[2]; tuned=example(tuned=True).optimum(1)[2]
    h=((1,(0,-1)),((0,1),1)); q=((0,(0,1)),((0,-1),0)); budget=Fraction(1,4)
    cert=bounds(h,q,budget)
    if not replay(h,q,budget,cert): raise ArithmeticError('Q-CERT replay failed')
    return {'ground_force_N':ground,'ideal_force_N':ideal,'RL_N_per_W':ordinary,'RLC_N_per_W':tuned,
            'abstract_charge_lower':str(cert.lower.lower),'abstract_charge_upper':str(-cert.negative_upper.lower)}


def live_dynamic_controls():
    """Execute R0.6/R0.7 on the full repository; no physical validation implied."""
    from edfi.external_force import benchmark
    from edfi.dmce import example
    r=benchmark()['Bi+graphite']; h=example().harmonic(1000,[1,0,0])
    return {'loaded_force_per_W':r.force_per_watt,'dynamic_power_W':h.input_power,
            'dynamic_residual_W':h.residual}
