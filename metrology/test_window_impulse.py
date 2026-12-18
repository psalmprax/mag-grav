import unittest
from fractions import Fraction as Q
from metrology.window_impulse import contrast, synthetic


class WindowImpulseTest(unittest.TestCase):
    def test_return_to_rest_still_fools_static_contrast(self):
        data = synthetic()
        self.assertEqual(data["endpoints"][0], data["endpoints"][-1])
        out = contrast(**data)
        self.assertEqual(out["uncorrected_uN"], "10")
        self.assertEqual(out["interaction_uN"], "0")
        self.assertEqual(out["interval_uN"], ["-19/60", "19/60"])
        self.assertFalse(out["excludes_zero_under_model"])

    def test_both_polarities_and_artifact_budget(self):
        for s in (-1, 1):
            data = synthetic(s)
            out = contrast(**data)
            self.assertEqual(out["interaction_uN"], str(s))
            self.assertTrue(out["excludes_zero_under_model"])
            data["independent_artifact_bound_uN"] = "53/60"
            self.assertFalse(contrast(**data)["excludes_zero_under_model"])

    def test_independent_direct_sum_and_sharp_endpoint_bound(self):
        data = synthetic()
        data["duration_s"] = "1/4"
        for i, win in enumerate(data["windows"]):
            win["start_s"] = str(Q(i, 4))
        edges = data["endpoints"]
        def direct():
            value = 0
            for i, row in enumerate(data["windows"]):
                dp = Q(edges[i+1]["momentum_Ns"]) - Q(edges[i]["momentum_Ns"])
                f = 4*dp - Q(row["support_N"]) - Q(row["background_N"])
                value += row["sample"] * row["phase"] * f
            return value * 10**6 / 24
        out = contrast(**data)
        nominal = direct()
        self.assertEqual(Q(out["interaction_uN"]), nominal)
        # Find maximizing corner by perturbing each input independently.
        for point in edges:
            before = direct()
            p, e = Q(point["momentum_Ns"]), Q(point["error_Ns"])
            point["momentum_Ns"] = str(p + e)
            if direct() < before:
                point["momentum_Ns"] = str(p - e)
        self.assertEqual(direct()-nominal, Q(out["endpoint_error_uN"]))

    def test_reject_incomplete_or_inconsistent_inputs(self):
        for field, key, value in (("windows", "phase", 0), ("windows", "start_s", 1),
                                  ("windows", "force_error_N", -1),
                                  ("endpoints", "error_Ns", -1),
                                  ("endpoints", "momentum_Ns", 0.1)):
            data = synthetic()
            data[field][0][key] = value
            with self.assertRaises(ValueError):
                contrast(**data)
        data = synthetic()
        data["endpoints"].pop()
        with self.assertRaises(ValueError):
            contrast(**data)


class AbsoluteTest(unittest.TestCase):
    def record(self):
        data = synthetic()
        for i, win in enumerate(data['windows']):
            # Cancel the synthetic quadratic drift and inject a constant 1 uN.
            win['support_N'] = str(Q(win['support_N'])-Q(i*i+3*i+1, 10**6))
        return dict(**data, clock_error_s=0, momentum_rate_bound_N=1,
                    channels=dict(air=0, cable=0, magnetic=0, electrostatic=0,
                                  thermal=0, radiation=0, drift=0))

    def test_constant_signal_and_distinct_artifact_budgets(self):
        from metrology.window_impulse import absolute_force
        data = self.record()
        r = absolute_force(**data)
        self.assertEqual(r['interaction']['interaction_uN'], '0')
        self.assertEqual(r['mean_uN'], '1')
        self.assertTrue(r['positive_under_bounds'])
        data['channels']['drift'] = 1
        self.assertFalse(absolute_force(**data)['positive_under_bounds'])
        del data['channels']['drift']
        with self.assertRaises(ValueError):
            absolute_force(**data)

    def test_clock_error_can_erase_sign(self):
        from metrology.window_impulse import absolute_force
        data = self.record()
        data['clock_error_s'] = '0.000012'
        self.assertFalse(absolute_force(**data)['positive_under_bounds'])
