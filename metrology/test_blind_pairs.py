from fractions import Fraction
import unittest
from metrology.blind_pairs import digest, evaluate
from metrology.weight_screen import fixture


def trial(signal, sham):
    data = {}
    reveal = {}
    for i in range(4):
        name = f'pair{i}'
        reveal[name] = 'active' if i < 2 else 'sham'
        d = fixture(signal if i < 2 else sham)
        for j, k in enumerate(('active', 'blank')):
            for w in d[k]['windows']:
                w['support_N'] = str(Fraction(w['support_N'])+Fraction(i*2+j, 10**10))
        data[name] = d
    return data, reveal


class Blind(unittest.TestCase):
    def test_control(self):
        for signal, sham, status in ((100, 0, 'investigate_residual'), (0, 0, 'unresolved'),
                                     (100, 100, 'control_failed')):
            data, reveal = trial(signal, sham)
            r = evaluate(data, digest(data), reveal, digest(reveal))
            self.assertEqual(r['status'], status)
            self.assertFalse(r['physical_success'])

    def test_tampering(self):
        data, reveal = trial(100, 0)
        pin = digest(data)
        data['pair1'] = data['pair0']
        for original in (pin, digest(data)):
            with self.assertRaises(ValueError):
                evaluate(data, original, reveal, digest(reveal))
