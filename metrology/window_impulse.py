"""Vertical force contrast on contiguous, equal-duration supported windows.

All momentum is in the lab frame. Include every moving part and stored
field momentum. Positive is up. See omega/R33_IMPULSE.md for the model.
"""
from fractions import Fraction as Q
import json
from metrology.force_contrast import LABELS, analyze, exact


def bound(value):
    x = exact(value)
    if x < 0:
        raise ValueError("negative uncertainty")
    return x


def contrast(*, duration_s, endpoints, windows, independent_artifact_bound_uN):
    """Return exact interaction bounds, retaining shared endpoint errors."""
    dt = exact(duration_s)
    if dt <= 0 or len(endpoints) != 25 or len(windows) != 24:
        raise ValueError("need 24 positive equal windows and 25 boundaries")
    momentum = [exact(e["momentum_Ns"]) for e in endpoints]
    errors = [bound(e["error_Ns"]) for e in endpoints]
    rows = []
    for i, win in enumerate(windows):
        if exact(win["start_s"]) != i * dt:
            raise ValueError("expected contiguous windows starting at zero")
        # dP/dt = support + background + residual. Background includes weight.
        raw = -exact(win["support_N"]) - exact(win["background_N"])
        rows.append(dict(slot=win["slot"], sample=win["sample"], phase=win["phase"],
                         t=str(i * dt), force_uN=str(raw * 10**6), error_bound_uN="0"))
    base = analyze(dict(readings=rows,
                        independent_artifact_bound_uN=independent_artifact_bound_uN))
    w = list(map(Q, base["weights"]))
    # Collect coefficients before taking absolute values. Adjacent windows
    # share the same boundary measurement, including its error.
    padded = [Q(0), *w, Q(0)]
    c = [(a - b) * 10**6 / dt for a, b in zip(padded[:-1], padded[1:])]
    correction = sum(a * p for a, p in zip(c, momentum, strict=True))
    edge = sum(abs(a) * e for a, e in zip(c, errors, strict=True))
    force = sum(abs(a) * bound(win["force_error_N"]) * 10**6
                for a, win in zip(w, windows, strict=True))
    half = edge + force + bound(independent_artifact_bound_uN)
    center = Q(base["interaction_uN"]) + correction
    return dict(uncorrected_uN=base["interaction_uN"], correction_uN=str(correction),
                interaction_uN=str(center), interval_uN=[str(center-half), str(center+half)],
                endpoint_error_uN=str(edge), force_error_uN=str(force),
                artifact_uN=base["assumed_artifact_bound_uN"],
                excludes_zero_under_model=abs(center) > half)


def synthetic(signal_uN=0):
    """One kg on a support with a periodically reversing internal mover."""
    windows, endpoints = [], []
    p = Q(0)
    for i in range(24):
        s, phase = LABELS[i]
        endpoints.append(dict(momentum_Ns=str(p), error_Ns="0.00000001"))
        acceleration_force = -s * phase * Q(1, 100000)
        p += acceleration_force
        drift = Q(i*i + 3*i, 10**6)
        support = Q("9.81") + acceleration_force - s*phase*Q(signal_uN, 10**6) + drift
        windows.append(dict(slot=i, sample=s, phase=phase, start_s=i,
                            support_N=str(support), background_N="-9.81",
                            force_error_N="0.0000001"))
    endpoints.append(dict(momentum_Ns=str(p), error_Ns="0.00000001"))
    return dict(duration_s=1, endpoints=endpoints, windows=windows,
                independent_artifact_bound_uN="0.2")


if __name__ == "__main__":
    print(json.dumps({f"synthetic_{s}_uN": contrast(**synthetic(s))
                      for s in (0, 1)}, indent=2))


def absolute_force(*, duration_s, endpoints, windows, independent_artifact_bound_uN,
                   channels, clock_error_s, momentum_rate_bound_N):
    """Mean vertical residual. Require separate, absolute bounds including drift.

    Clock error applies to endpoint momentum sampling relative to exact support
    windows. The rate bound must cover the whole timing uncertainty interval.
    """
    dt = exact(duration_s)
    if dt <= 0 or len(endpoints) != 25 or len(windows) != 24:
        raise ValueError("invalid record length or duration")
    needed = {"air", "cable", "magnetic", "electrostatic", "thermal", "radiation", "drift"}
    if set(channels) != needed:
        raise ValueError("all seven absolute force error channels required")
    timing = bound(clock_error_s)*bound(momentum_rate_bound_N)
    augmented = [dict(p, error_Ns=str(bound(p["error_Ns"])+timing)) for p in endpoints]
    interaction = contrast(duration_s=duration_s, endpoints=augmented, windows=windows,
                           independent_artifact_bound_uN=independent_artifact_bound_uN)
    impulse = exact(endpoints[-1]["momentum_Ns"])-exact(endpoints[0]["momentum_Ns"])
    mean = (impulse/dt-sum(exact(w["support_N"])+exact(w["background_N"])
                          for w in windows))*10**6/24
    errors = {k: bound(v) for k, v in channels.items()}
    errors["readout"] = sum(bound(w["force_error_N"]) for w in windows)*10**6/24
    errors["momentum"] = (bound(augmented[0]["error_Ns"])+bound(augmented[-1]["error_Ns"]))*10**6/(24*dt)
    half = sum(errors.values())
    return dict(mean_uN=str(mean), interval_uN=[str(mean-half), str(mean+half)],
                largest_error=max(errors, key=errors.get), interaction=interaction,
                positive_under_bounds=mean > half)
