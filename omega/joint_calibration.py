"""Correlated drive-off readings. All energies and delays are normalized.

One preparation and one additive sensor offset per trace. Independent residual
errors and timing jitter per delayed read, with a bounded additional drift.
"""
from itertools import combinations
import json
from math import isfinite, exp
import numpy as np
from scipy.optimize import linprog
from omega.drive_off_calibration import RATES, TIMES, NOISE, energy_limits, factors

TOL = 1e-8


def _model(times, amplitude, jitter, initial, bias, drift, noise):
    if (not 1 <= len(times) <= 16 or len(set(times)) != len(times)
            or not all(isfinite(v) and v >= 0 for v in (amplitude, jitter, initial, bias, drift, noise))
            or any(not isfinite(t) or t <= jitter for t in times)):
        raise ValueError('invalid calibration')
    return energy_limits(amplitude), [factors(t, jitter) for t in times]


def _minimize(objective, rows, caps, bounds):
    r = linprog(objective, A_ub=rows, b_ub=caps, bounds=bounds, method='highs',
                options={'primal_feasibility_tolerance': 1e-10, 'dual_feasibility_tolerance': 1e-10})
    if not r.success or not np.isfinite(r.fun) or np.max(np.array(rows) @ r.x-caps) > TOL:
        raise ArithmeticError('calibration LP did not verify')
    return r


def separate(times, *, amplitude=.02, jitter=5., initial=.001, bias=0., drift=0., noise=NOISE):
    """Minimum common slack of delayed intervals with compatible initial readings.

    Variables are the two initial energies, offset difference, and slack.
    The two directions are required even if late intervals exchange order.
    """
    bounds, intervals = _model(times, amplitude, jitter, initial, bias, drift, noise)
    results = []
    for i, j in combinations(range(len(RATES)), 2):
        rows = [[1, -1, 1, 0], [-1, 1, -1, 0]]
        caps = [2*initial]*2
        for f in intervals:
            rows.extend([[f[i][0], -f[j][1], 1, -1], [-f[i][1], f[j][0], -1, -1]])
            caps.extend([2*(noise+drift)]*2)
        r = _minimize([0, 0, 0, 1], rows, caps, [bounds, bounds, (-2*bias, 2*bias), (None, None)])
        results.append(dict(rates=[RATES[i], RATES[j]], margin=float(r.fun), minimizing=r.x[:3].tolist()))
    worst = min(results, key=lambda x: x['margin'])
    return dict(times=list(times), cost=len(times)+1, margin=worst['margin'],
                separated=worst['margin'] > TOL, worst=worst)


def decode(times, readings, *, amplitude=.02, jitter=5., initial=.001, bias=0., drift=0., noise=NOISE):
    """Fit a single common energy and offset to the observed trace per hypothesis."""
    bounds, intervals = _model(times, amplitude, jitter, initial, bias, drift, noise)
    if len(readings) != len(times)+1 or not all(map(isfinite, readings)):
        raise ValueError('expected one initial and all delayed observations')
    matches = []
    for i, rate in enumerate(RATES):
        rows = [[1, 1, -1], [-1, -1, -1]]
        caps = [readings[0]+initial, -readings[0]+initial]
        for y, f in zip(readings[1:], intervals):
            rows.extend([[f[i][0], 1, -1], [-f[i][1], -1, -1]])
            caps.extend([y+noise+drift, -y+noise+drift])
        r = _minimize([0, 0, 1], rows, caps, [bounds, (-bias, bias), (None, None)])
        if r.fun <= TOL:
            matches.append(rate)
    return matches


def counterexample(plan, **options):
    """Produce and replay one common observation if two rate classes overlap."""
    if plan['separated'] or plan['margin'] > 0:
        return None
    rates = plan['worst']['rates']
    x, y, d = plan['worst']['minimizing']
    observations = [(x+y)/2]
    for t in plan['times']:
        f = factors(t, options.get('jitter', 5.))
        a, b = [f[RATES.index(u)] for u in rates]
        left = max(x*a[0]+d/2, y*b[0]-d/2)
        right = min(x*a[1]+d/2, y*b[1]-d/2)
        observations.append((left+right)/2)
    accepted = decode(plan['times'], observations, **options)
    if not set(rates) <= set(accepted):
        raise ArithmeticError('could not reproduce overlap')
    return dict(observations=observations, rates=accepted)


def design(grid=TIMES, *, limit=2, **options):
    """Stop at the cheapest separated design. An unsuccessful grid proves no global limit."""
    if type(limit) is not int or not 1 <= limit <= 2 or not limit <= len(grid) <= 96:
        raise ValueError('invalid design limits')
    if len(set(grid)) != len(grid):
        raise ValueError('duplicate delay')
    evaluated, best = 0, None
    for size in range(1, limit+1):
        for times in combinations(sorted(grid), size):
            r = separate(times, **options)
            evaluated += 1
            if best is None or r['margin'] > best['margin']:
                best = r
        if best['separated']:
            break
    return dict(**best, evaluated=evaluated)


def challenge(plan, *, seed=962251, count=120, **opts):
    """Independent sampling from the actual exponential. Never fit these draws."""
    rng = np.random.default_rng(seed)
    losses = misses = 0
    for k in range(count):
        rate = RATES[k % 3]
        e = 4*(1+rng.uniform(-1, 1)*opts['amplitude'])**2
        offset = rng.uniform(-1, 1)*opts['bias']
        data = [e+offset+rng.uniform(-1, 1)*opts['initial']]
        for t in plan['times']:
            dt, n, d = rng.uniform(-1, 1, 3)*[opts['jitter'], opts['noise'], opts['drift']]
            data.append(e*exp(-.004*rate*(t+dt))+offset+n+d)
        matches = decode(plan['times'], data, **opts)
        misses += int(rate not in matches)
        losses += int(len(matches) != 1)
    if misses or (plan['separated'] and losses):
        raise ArithmeticError('decoder failed')
    return dict(seed=seed, draws=count, excluded_true_rate=misses, nonunique=losses)


def coupled_plan(lower, upper, prices, times, *, depth=3, budget=2000000, **options):
    """Offer a composite damping measurement only after joint separation.

    Input envelopes for the coupled experiment are supplied independently.
    Depth counts decisions. Cost includes the initial and all delayed reads.
    """
    from axiom_gtc.interval_policy import bounds, solve, replay
    from omega.phase_design import STATES
    lo, hi = bounds(lower, upper)
    costs = list(prices)
    if lo.shape[1] != len(STATES) or len(costs) != len(lo):
        raise ValueError('expected R32 states in phase_design order')
    result = separate(times, **options)
    if result['separated']:
        loss = np.array([RATES.index(rate) for _, rate in STATES], dtype=np.int32)
        lo, hi = np.vstack((lo, loss)), np.vstack((hi, loss))
        costs.append(result['cost'])
    policy = solve(lo, hi, costs, depth=depth, budget=budget, indexed=True)
    if policy['status'] == 'solved':
        replayed = replay(lo, hi, costs, policy['policy'], depth=depth)
        if replayed['cost'] != policy['cost']:
            raise ArithmeticError('replay disagrees')
        policy['checked'] = replayed
    return dict(calibration=result, design=policy, physical_success=False)


def study():
    results = []
    for bias, drift in ((0., 0.), (.001, 0.), (.002, .0005), (.005, .001)):
        opts = dict(amplitude=.02, initial=.001, jitter=5., bias=bias, drift=drift, noise=NOISE)
        grid = tuple(range(125, 476, 20))
        plan = design(grid, **opts)
        results.append(dict(assumptions=opts, plan=plan, replay=challenge(plan, **opts),
                            ambiguous_trace=counterexample(plan, **opts)))
    return dict(simulation_only=True, physical_success=False, scenarios=results)


if __name__ == '__main__':
    print(json.dumps(study(), indent=2, allow_nan=False))
