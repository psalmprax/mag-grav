"""Conservative paired support-force screen, with explicit SI weight scale."""
from fractions import Fraction as Q
import json
from pathlib import Path
import sys
from metrology.window_impulse import absolute_force, bound, exact, synthetic


def screen(*, mass_kg, gravity_m_s2, weight_error_uN, active, blank):
    """Match load and schedule. Compare corrected residuals to nominal weight.

    This test requires a supported calibration and an equal-mass blank run.
    It cannot identify a force source, verify isolation or certify free flight.
    """
    mass, g = exact(mass_kg), exact(gravity_m_s2)
    weight = mass*g*10**6
    err = bound(weight_error_uN)
    if mass <= 0 or g <= 0 or weight <= err:
        raise ValueError("require a strictly positive lower weight limit")
    if exact(active['duration_s']) != exact(blank['duration_s']):
        raise ValueError("different window durations")
    reports = [absolute_force(**r) for r in (active, blank)]
    for a, b in zip(active['windows'], blank['windows'], strict=True):
        if (any(a[k] != b[k] for k in ('slot', 'sample', 'phase'))
                or any(exact(w['background_N']) != -mass*g for w in (a, b))):
            raise ValueError("need matching schedules and gravity-only nominal background")
        if exact(b['support_N']) <= 0:
            raise ValueError("require a supported blank")
    # Include additional specimen-specific artifact bounds even if the
    # interaction contrast has already used them, as a conservative allowance.
    def limits(report, record):
        low, high = map(Q, report['interval_uN'])
        artifact = bound(record['independent_artifact_bound_uN'])
        return low-artifact, high+artifact
    a, b = [limits(result, r) for result, r in zip(reports, (active, blank))]
    low, high = a[0]-b[1], a[1]-b[0]
    control_ok = b[0] <= 0 <= b[1]
    if not control_ok:
        status = 'blank_inconsistent'
    elif high < weight-err:
        status = 'below_weight_under_bounds'
    elif low > weight+err:
        status = 'above_weight_requires_investigation'
    else:
        status = 'overlaps_weight'
    return dict(status=status, blank_consistent=control_ok,
                weight_interval_uN=[str(weight-err), str(weight+err)],
                differential_uN=[str(low), str(high)], upper_weight_fraction=str(high/(weight-err)),
                active_uN=list(map(str, a)), blank_uN=list(map(str, b)),
                physical_success=False)


def fixture(signal_uN=0):
    """Synthetic paired record with shared motion and no unknown drift."""
    def record(signal):
        data = synthetic()
        for i, w in enumerate(data['windows']):
            w['support_N'] = str(Q(w['support_N'])-Q(i*i+3*i+signal, 10**6))
        data.update(channels={k: '0.1' for k in ('air', 'cable', 'magnetic', 'electrostatic',
                                                  'thermal', 'radiation', 'drift')},
                    clock_error_s='0.000001', momentum_rate_bound_N='0.00002')
        return data
    return dict(mass_kg=1, gravity_m_s2="9.81", weight_error_uN='0.5',
                active=record(signal_uN), blank=record(0))


if __name__ == '__main__':
    if len(sys.argv) != 2:
        raise SystemExit("use a paired JSON record path or --synthetic")
    if sys.argv[1] == '--synthetic':
        output = {'synthetic': True, 'trials': {str(s): screen(**fixture(s))
                                               for s in [0, 100, 9810000]}}
    else:
        output = screen(**json.loads(Path(sys.argv[1]).read_text()))
    print(json.dumps(output, indent=2))
