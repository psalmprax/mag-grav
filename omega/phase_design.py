"""Blind phase and damping identification in the synthetic R32 diamond.

Batched complex integration with an independent check against the archived
real-valued R32 equations. All observables are in normalized model units.
"""
from __future__ import annotations

import json
from itertools import combinations
from math import ceil, pi, sin, sqrt
from pathlib import Path
import numpy as np

HERE = Path(__file__).parent
SCALE = 10**7
# Operating points are controlled. Offset and loss multiplier are unknown.
STATES = [(k*pi/4, loss) for k in range(8) for loss in (0.8, 1., 1.2)]
CONTROLS = [(T, overlap, j*pi/16) for T, overlap in ((24, .75), (17, .375))
            for j in range(16)]


def simulate(T, overlap, step, phases, losses, *, seed_scale=1., read_delay=100.):
    """Vector RK4. Integrate signed modulation work and lost bare energy."""
    seed_scale, read_delay = (np.broadcast_to(np.asarray(x, dtype=float), (len(phases),))
                              for x in (seed_scale, read_delay))
    if (not np.isfinite([seed_scale, read_delay]).all() or
            (seed_scale < 0).any() or (read_delay < 0).any()):
        raise ValueError("invalid initial amplitude or read delay")
    delay = T*(1-overlap)
    steps = ceil((T+delay)/step)
    h = (T+delay)/steps
    f = np.array([4., 2., 2., 1., 1.])[:, None]
    gamma = np.array([.004, .012, .02, .008, .008])[:, None]*losses
    e = np.exp(1j*phases)
    y = np.zeros((7, len(phases)), dtype=np.complex128)
    y[0], y[2], y[4] = 1., sqrt(.025)*seed_scale, sqrt(.025)*seed_scale

    def pulse(t):
        if not 0 < t < T:
            return 0., 0.
        return .28*sin(pi*t/T)**2, .28*pi/T*sin(2*pi*t/T)

    def rhs(t, state):
        a, b, c, u, v = state[:5]
        p, dp = pulse(t)
        q, dq = pulse(t-delay)
        q, dq = q/sqrt(2), dq/sqrt(2)
        z = b + e.conj()*c
        dy = np.empty_like(state)
        dy[:5] = -0.5*gamma*state[:5]
        dy[0] -= 1j*p*b*c
        dy[1] -= 1j*(p*a*c.conj()+q*u*v)
        dy[2] -= 1j*(p*a*b.conj()+q*e*u*v)
        dy[3] -= 1j*q*z*v.conj()
        dy[4] -= 1j*q*z*u.conj()
        dy[5] = 2*(dp*a.conj()*b*c + dq*z.conj()*u*v).real
        dy[6] = (f*gamma*np.abs(state[:5])**2).sum(axis=0)
        return dy

    for i in range(steps):
        t = i*h
        a = rhs(t, y)
        b = rhs(t+h/2, y+h/2*a)
        c = rhs(t+h/2, y+h/2*b)
        d = rhs(t+h, y+h*c)
        y += (h/6)*(a+2*b+2*c+d)
    residual = float(np.max(np.abs((f*np.abs(y[:5])**2).sum(axis=0)+y[6].real-(4.+.075*seed_scale**2))))
    if not np.isfinite(y).all() or residual > 2e-6:
        raise ArithmeticError("bare energy and damping ledger disagree")
    # After the pulse both couplings vanish. Closed-form free decay
    # supplies a separate observable after the requested delay (default 100).
    delayed = (f*np.abs(y[:5])**2*np.exp(-read_delay*gamma)).sum(axis=0)
    return np.abs(y[3])**2+np.abs(y[4])**2, y[5].real, y[6].real, delayed, residual


def predictions(step):
    phases, losses = np.asarray(STATES).T
    rows, residuals = [], []
    for T, overlap in dict.fromkeys((a, b) for a, b, _ in CONTROLS):
        grid = [p for a, b, p in CONTROLS if (a, b) == (T, overlap)]
        x = phases[None, :] + np.asarray(grid)[:, None]
        energy, work, lost, delayed, residual = simulate(T, overlap, step, x.ravel(), np.tile(losses, len(grid)))
        residuals.append(residual)
        for en, w, loss, tail in zip(energy.reshape(x.shape), work.reshape(x.shape),
                                     lost.reshape(x.shape), delayed.reshape(x.shape)):
            rows.extend([en, w, loss, tail])
    return np.array(rows), max(residuals)


def reference(row, diameter):
    # Every largest compatible group has a leftmost predicted value.
    largest = max(sum(x <= y <= x+diameter for y in row) for x in row)
    close = sum(abs(x-y) <= diameter for j, x in enumerate(row) for y in row[:j])
    return largest, close


def plan(table, radii, backend=None):
    """Compute an initial probe and a second one for each maximal overlap."""
    if (len(radii) != len(table) or not table or not table[0] or
            any(type(r) is not int or r < 0 for r in radii) or
            any(len(row) != len(table[0]) or any(type(v) is not int for v in row) for row in table)):
        raise ValueError("invalid bounded predictions")
    diameters = [2*r for r in radii]
    expected = tuple(reference(row, d) for row, d in zip(table, diameters))
    if backend is not None and backend(tuple(map(tuple, table)), tuple(diameters)) != expected:
        raise ArithmeticError("accelerator scores differ from interval enumeration")
    best = min(range(len(table)), key=expected.__getitem__)
    # For equal-radius closed intervals, survivor sets at lower endpoints
    # cover every maximal simultaneous overlap, including exact touches.
    possible = {tuple(i for i, v in enumerate(table[best]) if x <= v <= x+diameters[best])
                for x in table[best]}
    branches = []
    for ids in sorted(possible):
        if len(ids) == 1 or any(set(ids) < set(other) for other in possible):
            continue
        options = [(reference([row[i] for i in ids], diameters[j]), j)
                   for j, row in enumerate(table) if j != best]
        score, second = min(options, default=((len(ids), 0), None))
        branches.append(dict(candidates=ids, second=second, worst=score[0]))
    return dict(first=best, worst=expected[best][0], pairs=expected[best][1],
                worst_two=max((b["worst"] for b in branches), default=1), branches=branches)


def certificate(table, radii, ids):
    """Minimum fixed panel up to size three under independent error bounds."""
    pairs = list(combinations(range(len(table[0])), 2))
    masks = {k: sum(1 << z for z, (i, j) in enumerate(pairs)
                    if abs(table[k][i]-table[k][j]) <= 2*radii[k]) for k in ids}
    inseparable = [p for z, p in enumerate(pairs) if all((v >> z) & 1 for v in masks.values())]
    if inseparable:
        return dict(inseparable=inseparable, panel=None)
    minima = []
    for size in (1, 2, 3):
        best = len(pairs)
        for panel in combinations(ids, size):
            mask = masks[panel[0]]
            for k in panel[1:]:
                mask &= masks[k]
            best = min(best, mask.bit_count())
            if not mask:
                return dict(inseparable=[], panel=panel, smaller_panel_min_pairs=minima)
        minima.append(best)
    return dict(inseparable=[], panel=None, smaller_panel_min_pairs=minima)


def check_panel(panel, table, fine, radii):
    # Independent check on all 276 pairs and all extreme error corners.
    from itertools import product
    margin = min(max(abs(table[k][i]-table[k][j])-2*radii[k] for k in panel)
                 for i in range(len(table[0])) for j in range(i))
    if margin <= 0:
        raise ArithmeticError("overlapping boxes")
    trials = 0
    for i in range(len(table[0])):
        for signs in product((-1, 0, 1), repeat=len(panel)):
            readings = [round(fine[k, i]*SCALE)+s*(radii[k]-11) for k, s in zip(panel, signs)]
            matching = [j for j in range(len(table[0]))
                        if all(abs(table[k][j]-v) <= radii[k] for k, v in zip(panel, readings))]
            if matching != [i]:
                raise ArithmeticError("fine replay failed")
            trials += 1
    return dict(replays=trials, min_separation_ticks=margin)


def run(backend=None):
    archived = json.loads((HERE/"r32_adaptive_network_results.json").read_text())["coherent"]["phaseScan"]
    coarse, r1 = predictions(.04)
    fine, r2 = predictions(.01)
    oracle = np.array([[x["target"], x["positiveWork"]-x["negativeWork"]] for x in archived])
    delta = float(np.max(np.abs(coarse[:2, 1::3].T-oracle)))
    error = float(np.max(np.abs(fine-coarse)))
    if not delta < 1e-10 or not error < 1e-6:
        raise ArithmeticError("independent R32 replay or step refinement failed")
    table = np.rint(coarse*SCALE).astype(np.int64).tolist()
    scenarios = []
    for a, b in ((.01, .0001), (.05, .0002), (.1, .0005)):
        # Include 1e-6 observed numerical allowance and rounding of both
        # measurement and prediction. A model-error guarantee is external.
        radii = [ceil(a*SCALE)+11, ceil(b*SCALE)+11, ceil(a*SCALE)+11, ceil(a*SCALE)+11]*len(CONTROLS)
        policies = {}
        for label, ids in (("fixed_energy", [0]), ("fixed_work", [1]),
                           ("energy", list(range(0, len(table), 4))),
                           ("work", list(range(1, len(table), 4))),
                           ("original", [j for j in range(len(table)) if j%4 < 2]),
                           ("plus_loss", [j for j in range(len(table)) if j%4 < 3]),
                           ("plus_decay", list(range(len(table))))):
            policy = plan([table[i] for i in ids], [radii[i] for i in ids], backend)
            j = ids[policy["first"]]
            policy["first"] = j
            for branch in policy["branches"]:
                if branch["second"] is not None:
                    branch["second"] = ids[branch["second"]]
            # Check every true state and both extreme bounded readings on
            # the finer grid, without using it to choose the action.
            for k, y in enumerate(fine[j]):
                for sign in (-1, 0, 1):
                    observed = round(y*SCALE)+sign*(radii[j]-11)
                    survivors = [i for i, v in enumerate(table[j]) if abs(v-observed) <= radii[j]]
                    if k not in survivors or len(survivors) > policy["worst"]:
                        raise ArithmeticError("incorrect first probe bound")
            cert = certificate(table, radii, ids)
            if cert["panel"]:
                cert.update(check_panel(cert["panel"], table, fine, radii))
            policy["fixed_design"] = cert
            policies[label] = policy
        scenarios.append(dict(energy_error=a, work_error=b, policies=policies))
    return dict(channels=["target", "signed_work", "damping_loss", "remaining_after_100"],
                states=STATES, controls=CONTROLS, scale=SCALE, predictions=table,
                max_ledger_residual=max(r1, r2), max_archive_delta=delta,
                max_step_delta=error, scenarios=scenarios, physical_success=False)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
