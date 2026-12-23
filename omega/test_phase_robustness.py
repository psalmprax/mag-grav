import json
from pathlib import Path
import unittest
import numpy as np
from omega.phase_design import simulate, predictions
from omega.phase_robustness import calibrate, ringdown, ensemble, boxes


class RobustTests(unittest.TestCase):
    def test_defaults(self):
        a, _ = predictions(.04)
        b, _ = ensemble([[0, 0, 0]], .04)
        np.testing.assert_array_equal(a, b[:, 0])
        with self.assertRaises(ValueError):
            simulate(24, .75, .04, np.array([0]), np.array([1.]), read_delay=-1)

    def test_analytic_tail(self):
        result = calibrate(5, 250)
        t = result['delay']
        x = ringdown(t, [-5, 5])
        self.assertTrue(np.all(x[0] > x[1]))
        self.assertGreater(result['separation_ticks'], 0)
        np.testing.assert_allclose(x[:, :3], x[:, 3:6])
        self.assertTrue(np.all(x[1, :2]-x[0, 1:3] > .2))

    def test_guard_and_ledger(self):
        d, r = ensemble([[-.06, -.02, -5], [.06, .02, 5]], .04)
        self.assertLess(r, 2e-6)
        a, b = boxes(d, 250)
        c, e = boxes(d, 250, guard=True)
        self.assertTrue((c <= a).all() and (e >= b).all())

    def test_saved_records(self):
        data = json.loads(Path(__file__).with_name('phase_robustness_results.json').read_text())
        self.assertFalse(data['physical_success'])
        for trial in data['studies'][1:]:
            self.assertTrue(trial['inseparable_pairs'])
            self.assertEqual(trial['guarded']['replay']['readings'], 3)
            self.assertEqual(trial['guarded']['fresh']['failed_paths'], 0)
        self.assertGreater(data['studies'][-1]['extended'][-1]['held']['failed_paths'], 0)
