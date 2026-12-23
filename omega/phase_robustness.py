"""Experimental design under preparation, phase, timing and sensor uncertainty."""
from itertools import product
import json
import numpy as np
from omega.phase_design import CONTROLS, STATES, SCALE, simulate
from omega.phase_policy import RADII


def ensemble(samples, step):
    """Samples are (phase error in radians, relative seed error, delay error)."""
    err, scale, dt = np.asarray(samples, dtype=float).T
    phases, losses = np.asarray(STATES).T
    rows, residuals = [], []
    for T, overlap in dict.fromkeys((a, b) for a, b, _ in CONTROLS):
        grid = [p for a, b, p in CONTROLS if (a, b) == (T, overlap)]
        x = phases[None, None, :]+np.asarray(grid)[:, None, None]+err[None, :, None]
        def tile(a):
            return np.broadcast_to(a, x.shape).ravel()
        *channels, r = simulate(T, overlap, step, x.ravel(), tile(losses),
                                seed_scale=tile(1+scale[:, None]), read_delay=tile(100+dt[:, None]))
        rows.append(np.stack([v.reshape(x.shape) for v in channels], axis=1)
                    .reshape(-1, len(err), len(STATES)))
        residuals.append(r)
    return np.concatenate(rows), max(residuals)


def ringdown(t, dt):
    """Additional drive-off control. Read mode 0 energy only, pump amplitude 1."""
    loss = np.array([s[1] for s in STATES])
    return 4*np.exp(-.004*(t+np.asarray(dt)[:, None])*loss)


def calibrate(delay_error, drift_ticks):
    """Choose one time on a prespecified grid, maximizing worst adjacent gap."""
    def gap(t):
        values = ringdown(t, [-delay_error, delay_error])[:, :3]
        return int(np.floor(SCALE*np.min(values[1, :-1]-values[0, 1:])))-2*(RADII[0]+drift_ticks)-2
    margin, t = max((gap(t), t) for t in range(25, 501, 5))
    return dict(delay=t, separation_ticks=margin)


def radius_for(actions):
    if actions not in (len(RADII), len(RADII)+1):
        raise ValueError("unexpected action count")
    return RADII+[RADII[0]]*(actions-len(RADII))


def boxes(data, drift_ticks, *, guard=False):
    if type(drift_ticks) is not int or drift_ticks < 0:
        raise ValueError("invalid drift")
    radius = np.array(radius_for(len(data)))[:, None]+drift_ticks
    if guard:
        # Keep the drive-off row exact (analytic monotone exponential).
        # This is an empirical guard for curved responses, not interval integration.
        radius = radius+np.ceil(.10*SCALE*np.ptp(data, axis=1)).astype(np.int64)
        radius[len(RADII):] = RADII[0]+drift_ticks
    return (np.floor(data.min(axis=1)*SCALE).astype(np.int64)-radius,
            np.ceil(data.max(axis=1)*SCALE).astype(np.int64)+radius)


def follow(policy, lo, hi, fine, drift_ticks):
    """Act using only observations. The state is revealed solely to the simulator."""
    from axiom_gtc.interval_policy import choose
    radius = radius_for(len(lo))
    failures = trials = outside = 0
    for i in range(len(STATES)):
        for y in fine[:, :, i].T:
            def observe(node, live):
                nonlocal failures, trials, outside
                a = node['action']
                for s in (-1, 0, 1):
                    v = round(float(y[a])*SCALE)+s*(radius[a]-11+drift_ticks)
                    keep = {j for j in live if lo[a, j] <= v <= hi[a, j]}
                    if i not in keep or len(keep) == 1:
                        trials += 1
                        failures += keep != {i}
                        outside += not keep
                    else:
                        observe(choose(node, sum(1 << j for j in keep)), keep)
            observe(policy, set(range(len(STATES))))
    return dict(terminal_paths=trials, failed_paths=failures, outside=outside)


def study():
    from axiom_gtc.interval_policy import solve, replay
    # Cover all signed combinations, including null deviations. Fine replay
    # uses distinct draws and half the step, never supplied to the optimizer.
    grid = np.array(list(product((-1, 0, 1), repeat=3)))
    rng = np.random.default_rng(81527)
    held = rng.uniform(-1, 1, size=(24, 3))
    unit = [1]*len(RADII)
    # Illustrative relative channel prices, not calibrated wall times.
    priced = [1, 2, 1, 5]*len(CONTROLS)
    report = []
    for width, drift in [((0, 0, 0), 0), ((.005, .001, 1.), 50),
                         ((.02, .005, 2.), 100), ((.06, .02, 5.), 250)]:
        samples = np.unique(grid*width, axis=0)
        data, ledger = ensemble(samples, .04)
        fine, other = ensemble(np.unique(held*width, axis=0), .02)
        lo, hi = boxes(data, drift)
        bad = [(i, j) for i in range(len(STATES)) for j in range(i)
               if np.all((lo[:, i] <= hi[:, j]) & (lo[:, j] <= hi[:, i]))]
        extra = calibrate(width[-1], drift)
        alternatives = []
        if bad:
            # One new row, indexed 128. Never silently change the original panel.
            extended = np.concatenate((data, ringdown(extra['delay'], samples[:, 2])[None]))
            xlo, xhi = boxes(extended, drift)
            test = np.unique(held*width, axis=0)
            xfine = np.concatenate((fine, ringdown(extra['delay'], test[:, 2])[None]))
            for depth in (2, 4):
                cost = unit+[1]
                q = solve(xlo, xhi, cost, depth=depth, budget=2000000)
                if q['policy']:
                    q.update(replay=replay(xlo, xhi, cost, q['policy'], depth=depth),
                             held=follow(q['policy'], xlo, xhi, xfine, drift))
                    if q['cost'] != q['replay']['cost']:
                        raise ArithmeticError('extended cost disagrees')
                alternatives.append(dict(depth=depth, **q))
        guarded = None
        if bad:
            glo, ghi = boxes(extended, drift, guard=True)
            guarded = solve(glo, ghi, cost, depth=4, budget=2000000)
            if guarded['policy']:
                check = replay(glo, ghi, cost, guarded['policy'], depth=4)
                if check['cost'] != guarded['cost']:
                    raise ArithmeticError('guarded cost disagrees')
                draws = np.random.default_rng(814903).uniform(-1, 1, (32, 3))*width
                fresh, ledger_fresh = ensemble(draws, .02)
                fresh = np.concatenate((fresh, ringdown(extra['delay'], draws[:, 2])[None]))
                guarded.update(replay=check, fresh_rows=len(draws), fresh_residual=ledger_fresh,
                               original=follow(guarded['policy'], glo, ghi, xfine, drift),
                               fresh=follow(guarded['policy'], glo, ghi, fresh, drift))
        tests = {}
        for label, costs, d in [('two', unit, 2), ('four', unit, 4), ('priced', priced, 4)]:
            if bad:
                tests[label] = dict(status='inseparable')
                continue
            plan = solve(lo, hi, costs, depth=d, budget=2000000)
            policy = plan.pop('policy')
            if policy:
                check = replay(lo, hi, costs, policy, depth=d)
                if check['cost'] != plan['cost']:
                    raise ArithmeticError("independent cost disagrees")
                plan.update(first=policy['action'], replay=check,
                            held=follow(policy, lo, hi, fine, drift), policy=policy)
            tests[label] = plan
        if not any(width):
            nominal = tests['two']['policy'], lo, hi
        baseline = follow(*nominal, fine, drift)
        report.append(dict(half_width=width, drift_ticks=drift, grid_rows=len(samples),
                           held_rows=fine.shape[1], max_residual=max(ledger, other),
                           inseparable_pairs=bad, nominal_replay=baseline, tests=tests,
                           drive_off=extra, extended=alternatives, guarded=guarded))
    return dict(studies=report, physical_success=False)


if __name__ == '__main__':
    print(json.dumps(study(), indent=2, allow_nan=False))
