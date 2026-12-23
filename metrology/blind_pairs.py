"""Freeze paired support-force records before revealing the challenged conditions."""
from fractions import Fraction
import hashlib
import json
from metrology.weight_screen import screen


def digest(obj):
    raw = json.dumps(obj, sort_keys=True, separators=(',', ':'), allow_nan=False)
    return hashlib.sha256(raw.encode()).hexdigest()


def evaluate(records, expected_records, reveal, expected_reveal):
    """A trusted earlier record digest and a prior blinded assignment commitment are required."""
    if digest(records) != expected_records or digest(reveal) != expected_reveal:
        raise ValueError('record or assignment changed')
    if (type(records) is not dict or type(reveal) is not dict or set(records) != set(reveal)
            or not 4 <= len(records) <= 64 or set(reveal.values()) != {'active', 'sham'}
            or min(list(reveal.values()).count(k) for k in ('active', 'sham')) < 2):
        raise ValueError('need two independently recorded pairs in each arm')
    scales = {(Fraction(r['mass_kg']), Fraction(r['gravity_m_s2']), Fraction(r['active']['duration_s']))
              for r in records.values()}
    if len(scales) != 1:
        raise ValueError('incompatible weight scale or acquisition duration')
    results, seen = {}, set()
    for name in sorted(records):
        item = records[name]
        for key in ('active', 'blank'):
            receipt = digest(item[key])
            if receipt in seen:
                raise ValueError('reused measurement record')
            seen.add(receipt)
        results[name] = screen(**item)
    groups = {k: [r for i, r in results.items() if reveal[i] == k] for k in ('active', 'sham')}
    def bounds(r):
        return tuple(map(Fraction, r['differential_uN']))
    control = all(r['blank_consistent'] for r in results.values()) and all(
        bounds(r)[0] <= 0 <= bounds(r)[1] for r in groups['sham'])
    # An active lower bound must beat the largest allowed sham residual.
    ceiling = max(max(map(abs, bounds(r))) for r in groups['sham'])
    floor = min(bounds(r)[0] for r in groups['active'])
    status = ('control_failed' if not control else
              'investigate_residual' if floor > ceiling else 'unresolved')
    return dict(status=status, minimum_active_uN=str(floor), sham_envelope_uN=str(ceiling),
                results=results, physical_success=False)
