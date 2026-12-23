"""Conservative continuous rate inversion retaining common preparation and bias.

The exponential envelopes and feasibility inequalities are rational. Each
returned interval covers a set of possible rates; it may contain extraneous
rates because timing and rate dependence were relaxed inside a cell.
"""
from fractions import Fraction as Q
import json
from .continuous_energy import bounds, decay, rational, ticks, GAMMA, RATE_SCALE, SCALE


def _constrain(lower, upper, a, b):
    """Intersect E in [lower, upper] with a*E <= b."""
    if a > 0:
        upper = min(upper, b/a)
    elif a < 0:
        lower = max(lower, b/a)
    elif b < 0:
        return None
    return (lower, upper) if lower <= upper else None


def _energy_interval(initial, offsets, bands):
    """Existentially eliminate a single common additive sensor offset."""
    floor, ceil = [(-offsets, Q(0))], [(offsets, Q(0))]
    for reading, lo, hi, error in bands:
        floor.append((reading-error, -hi))
        ceil.append((reading+error, -lo))
    low, high = initial
    for intercept, slope in floor:
        for cap, gradient in ceil:
            r = _constrain(low, high, slope-gradient, cap-intercept)
            if r is None:
                return None
            low, high = r
    return low, high


def enclose(times, readings, *, rate=('0.8','1.2'), amplitude='0.02', initial='0.001',
            noise='0.1000261', bias='0.001', drift='0.0005', jitter=5,
            power='0', resolution=1000, budget=4095):
    """Discard a rate cell only when rational feasibility is impossible.

    Measurements are decimal strings, fractions, or integers. If values are
    rounded from a device, callers must include the rounding error in the
    declared uncertainty. Resolution is measured in rate ticks (1e-6).
    """
    r0, r1 = bounds(rate, positive=True)
    a, e0, e, off, d, j, p = map(rational, (amplitude,initial,noise,bias,drift,jitter,power))
    times = list(map(rational, times))
    readings = list(map(rational, readings))
    if (len(times) != len(readings) or not 1 <= len(times) <= 16
            or len(set(times)) != len(times) or any(t < 0 or (t and t<=j) for t in times)
            or not 0 <= a < 1 or min(e0,e,off,d,j,p) < 0
            or type(resolution) is not int or resolution < 1
            or type(budget) is not int or not 1 <= budget <= 65535):
        raise ValueError('invalid trace or bound')
    energy = (4*(1-a)**2, 4*(1+a)**2)
    queue = [(r0,r1)]
    kept, visits, excluded = [], 0, 0
    while queue and visits < budget:
        left, right = queue.pop()
        visits += 1
        bands = []
        for t, y in zip(times,readings):
            if t:
                lo = decay(GAMMA[0]*right*(t+j))[0]
                hi = decay(GAMMA[0]*left*(t-j))[1]
                err = e+d+p*(t+j)
            else:
                lo = hi = Q(1)
                err = e0
            bands.append((y,lo,hi,err))
        if _energy_interval(energy, off, bands) is None:
            excluded += 1
        elif (right-left)*RATE_SCALE <= resolution:
            kept.append((left,right))
        else:
            mid = (left+right)/2
            queue.extend(((mid,right),(left,mid)))
    # An unvisited cell is never silently discarded.
    pending = len(queue)
    kept.extend(queue)
    merged = []
    for a,b in sorted(ticks(x,y,RATE_SCALE) for x,y in kept):
        if merged and a<=merged[-1][1]:
            merged[-1][1] = max(b,merged[-1][1])
        else:
            merged.append([a,b])
    return dict(status='inconsistent' if not merged else 'outer_bound',
                intervals=merged, hull_width=merged[-1][1]-merged[0][0] if merged else None,
                rate_scale=RATE_SCALE, visits=visits, excluded=excluded, pending=pending)


def study():
    from random import Random
    from math import exp
    rng = Random(633028)
    records = []
    times = (0,160,285,450)
    for noise in ('0.1000261','0.01'):
        samples = []
        for i in range(12):
            rate = .8+.4*rng.random()
            a = .98+.04*rng.random()
            E = 4*a*a
            offset = rng.uniform(-.001,.001)
            y = [E+offset+rng.uniform(-.000999,.000999)]
            for t in times[1:]:
                # Values are rounded to 9 decimal places. Reserve headroom.
                y.append(E*exp(-.004*rate*(t+rng.uniform(-5,5)))+offset+
                         rng.uniform(-.999,.999)*(float(noise)+.0005))
            reads = [f'{v:.9f}' for v in y]
            result = enclose(times,reads,noise=noise,resolution=2000)
            if not any(x<=rate*RATE_SCALE<=z for x,z in result['intervals']):
                raise ArithmeticError('failed continuous containment')
            samples.append(dict(readings=reads, simulated_rate=rate, result=result))
        widths = [v['result']['hull_width']/RATE_SCALE for v in samples]
        records.append(dict(noise=noise,samples=samples,mean_width=sum(widths)/len(widths),
                            maximum_width=max(widths)))
    return dict(times=times,records=records,physical_success=False)


if __name__ == '__main__':
    print(json.dumps(study(), indent=2))
