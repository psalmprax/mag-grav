"""Outer bounds on the R32 energy ledger and continuous drive-off inference.

Inputs are integers or rational numbers in normalized simulation units.
All published endpoints are rounded outwards with integer arithmetic.
"""
from fractions import Fraction as Q
from functools import lru_cache
import json

SCALE = 10**7
RATE_SCALE = 1000000
TIMES = (0, 100, 160, 205, 235, 260, 285, 310, 345, 390, 450)
GAMMA = (Q(4,1000), Q(12,1000), Q(20,1000), Q(8,1000), Q(8,1000))


def rational(value):
    if type(value) not in (int, Q, str):
        raise ValueError('use integer, fraction or decimal text')
    return Q(value)


def bounds(pair, *, positive=False):
    a, b = map(rational, pair)
    if a > b or a < 0 or (positive and a == 0):
        raise ValueError('invalid range')
    return a, b


@lru_cache(maxsize=16384)
def decay(exponent):
    """Enclose exp(-x) by consecutive Taylor sums at x/2**k, then square."""
    x = rational(exponent)
    if not 0 <= x <= 1000:
        raise ValueError('unsupported exponent')
    k = 0
    while x > Q(1,2):
        x /= 2
        k += 1
    total = term = Q(1)
    for i in range(1, 21):
        term *= -x/i
        total += term
    low, high = total-term, total
    # Round out after each square to bound the cost of rational arithmetic.
    scale = 10**32
    for _ in range(k):
        low = Q((low*low*scale)//1, scale)
        high = Q(-((-high*high*scale)//1), scale)
    return low, high


def ticks(left, right, scale=SCALE):
    if left > right:
        raise ArithmeticError('unordered enclosure')
    return (left*scale)//1, -((-right*scale)//1)


def ledger(duration, rate, seed, *, delay=(0,0)):
    """Continuous total-energy bound for the five-mode driven system.

    The resonant cubic terms cancel in dE/dt for E=4|a|²+2|b|²+
    2|c|²+|u|²+|v|². Only dissipative terms remain. The envelope is
    independent of pulse shape and phase. External forcing invalidates it.
    """
    t = rational(duration)
    a, b = bounds(rate, positive=True)
    s0, s1 = bounds(seed)
    d0, d1 = bounds(delay)
    if t < 0:
        raise ValueError('negative duration')
    e0, e1 = 4+Q(3,40)*s0*s0, 4+Q(3,40)*s1*s1
    def fraction(t0, t1):
        return decay(max(GAMMA)*b*t1)[0], decay(min(GAMMA)*a*t0)[1]
    lo, hi = fraction(t,t)
    late_lo, late_hi = fraction(t+d0, t+d1)
    return dict(energy=ticks(e0*lo,e1*hi), loss=ticks(e0*(1-hi),e1*(1-lo)),
                delayed=ticks(e0*late_lo,e1*late_hi), lower_modes=ticks(Q(0),e1*hi),
                scale=SCALE)


def boxes(*, rates=80, preparations=4, amplitude='0.02', initial='0.001',
          noise='0.1000261', bias='0.001', drift='0.0005', jitter=5,
          power='0', times=TIMES):
    """Continuous rectangular cover for a separate, single-mode ringdown.

    A bounded unknown power input p(t) adds at most max|p|*(t+jitter)
    to the reading error. Shared bias is relaxed to independent errors,
    enlarging the cover. Tick rounding encloses the analog reading.
    """
    a, initial, noise, bias, drift, jitter, power = map(
        rational, (amplitude, initial, noise, bias, drift, jitter, power))
    if (type(rates) is not int or type(preparations) is not int or min(rates, preparations)<1
            or rates*preparations>1024 or not 0<=a<1
            or min(initial, noise, bias, drift, jitter, power)<0 or not times
            or len(set(times))!=len(times)
            or any(type(t) is not int or (t and t<=jitter) for t in times)):
        raise ValueError('invalid ringdown cover')
    lower, upper = [[] for _ in times], [[] for _ in times]
    targets = []
    for i in range(rates):
        low = Q(4,5)+Q(2*i,5*rates)
        high = low+Q(2,5*rates)
        for j in range(preparations):
            x = 1-a+2*a*j/preparations
            y = x+2*a/preparations
            targets.append(ticks(low, high, RATE_SCALE))
            for k, t in enumerate(times):
                left, right = 4*x*x, 4*y*y
                error = initial+bias
                if t:
                    left *= decay(GAMMA[0]*high*(t+jitter))[0]
                    right *= decay(GAMMA[0]*low*(t-jitter))[1]
                    error = noise+bias+drift+power*(t+jitter)
                l, h = ticks(left-error,right+error)
                lower[k].append(l)
                upper[k].append(h)
    return lower, upper, [1]*len(times), targets


def study():
    from axiom_gtc.resolution import plan
    results = []
    for noise, power in (('0.1000261','0'),('0.01','0'),('0.01','0.00001')):
        panel = boxes(noise=noise, power=power)
        # Compare one decision with two at a common target diameter per setting.
        rows = []
        for tol in (250000, 120000, 80000):
            for depth in (1, 2):
                result = plan(*panel, depth=depth, tolerance=tol, budget=15000)
                node = result.pop('policy')
                result.update(first_time=TIMES[node['action']] if node else None, depth=depth)
                rows.append(result)
        results.append(dict(late_error=noise, power=power, cases=rows))
    return dict(ledger=ledger(30, ('0.8','1.2'), ('0.98','1.02'), delay=(95,105)),
                rate_scale=RATE_SCALE, measurement_scale=SCALE, results=results, physical_success=False)


if __name__ == '__main__':
    print(json.dumps(study(), indent=2))
