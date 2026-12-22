"""All-cell comparator negative controls; no solver trajectory is a golden field."""
import unittest

import numpy as np

import compare_fields as c
from build_dt_observer import instrument


class FieldCheckerTests(unittest.TestCase):
    def test_accepted_times_reject_invalid_trajectory(self):
        times = np.array([[0, 0.01], [0.01, 0.02]])
        np.testing.assert_array_equal(c.accepted_times(times, 0.03), [0.01, 0.02])
        for bad in (times[:1], times+np.nan, [[0, 0]], [[0, -1]], [[0, 0.01], [0.02, 0.01]]):
            with self.assertRaises(AssertionError):
                c.accepted_times(bad, 0.03)

    def test_observation_hook_is_unique_and_does_not_replace_advance(self):
        marker = "      CALL simulation%advance_timestep()"
        observed = instrument(marker)
        self.assertEqual(observed.count(marker), 1)
        self.assertIn("WRITE(accepted_time_unit)", observed)
        for bad in ("", marker+marker, marker+"\n"+marker):
            with self.assertRaises(AssertionError):
                instrument(bad)

    def test_full_precision_observer_hook_follows_advance(self):
        source = ("    CALL simulation%advance_timestep(pre_spatial_primitives_ready= &\n"
                  "        cfl/=-1.0_wp .AND. .NOT.lateral_source_flag)\n"
                  "    CALL output_solution()\n")
        instrumented = instrument(source, include_states=True)
        self.assertEqual(instrumented.count("CALL simulation%advance_timestep"), 1)
        self.assertIn("WRITE(state_unit) simulation%state%q(1:3,1,:,:)", instrumented)
        self.assertLess(instrumented.index("CALL simulation%advance_timestep"),
                        instrumented.index("WRITE(state_unit)"))
        self.assertLess(instrumented.index("WRITE(state_unit)"),
                        instrumented.index("CALL output_solution"))
        with self.assertRaises(AssertionError):
            instrument("    CALL simulation%advance_timestep()\n", include_states=True)

    def test_single_cell_corruption(self):
        h = np.ones((8, 10)); bed = np.zeros_like(h)
        self.assertEqual(c.compare(h, h, bed, h, 10)["cells_compared"], 80)
        bad = h.copy(); bad[3, 5] += 1e-5
        with self.assertRaises(AssertionError):
            c.compare(bad, h, bed, h, 10)

    def test_equal_aggregates_do_not_hide_displaced_mass(self):
        h = np.ones((8, 10)); bad = h.copy()
        bad[3, 4] += 0.01; bad[3, 5] -= 0.01
        self.assertEqual(float(bad.sum()), float(h.sum()))
        with self.assertRaises(AssertionError):
            c.compare(bad, h, np.zeros_like(h), h, 10)

    def test_nonfinite_and_shape(self):
        h = np.ones((8, 10)); bad = h.copy(); bad[2, 2] = np.nan
        with self.assertRaises(AssertionError):
            c.compare(bad, h, h, h, 10)
        with self.assertRaises(AssertionError):
            c.compare(h[:, :-1], h, h, h, 10)

    def test_diagnostic_drift_does_not_relax_strict_comparator(self):
        h = np.ones((4, 5))
        changed = h.copy()
        changed[1, 2] += 1e-6
        with self.assertRaises(AssertionError):
            c.compare(changed, h, h, h, 10)
        evidence = c.compare(changed, h, h, h, 10, enforce=False)
        self.assertFalse(evidence["within_original_roundoff_limit"])
        self.assertIs(type(evidence["within_original_roundoff_limit"]), bool)
        self.assertGreater(evidence["h_Linf_m"], evidence["limit_m"])
        # Both failure and success evidence must be JSON serializable.
        import json
        json.dumps(evidence, allow_nan=False)
        passing = c.compare(h, h, h, h, 10, enforce=False)
        self.assertIs(type(passing["within_original_roundoff_limit"]), bool)
        json.dumps(passing, allow_nan=False)

    def test_same_input_step_rejects_corrupted_conservative_cell(self):
        from diagnose_trajectory import check_same_input_step
        q = np.zeros((4, 5, 4))
        q[..., 0] = 1000.0
        bed = np.zeros((5, 6))
        params = c.kt.Parameters()
        accepted, _ = c.kt.advance(q, bed, 0.2, 0.2, [0.0001], params)
        scales = np.array([1000.0, 1000.0, 1000.0])
        epsilon = c.CONTRACT["current_IMEX"]["roundoff_epsilon_multiplier"]*np.finfo(float).eps
        result, passed = check_same_input_step(q, accepted[..., :3], bed, 0.2,
                                               0.0001, params, scales, epsilon)
        self.assertTrue(passed)
        np.testing.assert_array_equal(result["max_scaled_error"], np.zeros(3))
        corrupted = accepted[..., :3].copy()
        corrupted[1, 3, 1] += 0.01
        result, passed = check_same_input_step(q, corrupted, bed, 0.2,
                                               0.0001, params, scales, epsilon)
        self.assertFalse(passed)
        self.assertEqual(result["worst_cell_ij"], [3, 1])
        self.assertEqual(result["worst_component"], 1)

    def test_moving_column_uses_face_projection(self):
        from diagnose_trajectory import check_same_input_step
        y, x = np.mgrid[:10, :12]
        bed = 1.0 + 0.02*x*y + 0.01*x*x
        q = np.zeros((9, 11, 4))
        q[..., :3] = [1000., 500., 400.]
        p = c.kt.Parameters(slope_correction=True, curvature_term=True)
        dt = 1.e-4
        projected = q + dt*c.gate_rhs(q, bed, 0.5, 0.5, p)
        hessian, _ = c.kt.advance(q, bed, 0.5, 0.5, [dt], p)
        scales = np.array([1000., 3200., 3200.])
        epsilon = c.CONTRACT["current_IMEX"]["roundoff_epsilon_multiplier"]*np.finfo(float).eps
        for state, expected in [(projected, True), (hessian, False)]:
            _, passed = check_same_input_step(q, state[..., :3], bed, 0.5, dt, p, scales, epsilon)
            self.assertEqual(passed, expected)

    def test_historical_limits_are_separate(self):
        h = np.ones((8, 10)); bed = 5*np.ones_like(h)
        c.historical_comparison(h+1e-4, h, bed)
        for bad in (h+3e-4, np.full_like(h, np.nan)):
            with self.assertRaises(AssertionError):
                c.historical_comparison(bad, h, bed)
        bad = h.copy(); bad[1, 1] += 0.004
        with self.assertRaises(AssertionError):
            c.historical_comparison(bad, h, bed)


if __name__ == "__main__":
    unittest.main()
