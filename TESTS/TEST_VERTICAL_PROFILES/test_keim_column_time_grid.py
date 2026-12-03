#!/usr/bin/env python3
"""Regression for common binary-exact column time grids."""
import math
import unittest

from run_keim_column_study import RESOLUTIONS, exact_time_grid


class ExactTimeGridTest(unittest.TestCase):
    def test_roundoff_failure_and_other_horizons(self):
        for target in (0.6/(0.01*20), 0.3/(0.01*40), 25., 100.,
                       0.123456789, 0.000123456789, 1.23456789e3):
            with self.subTest(target=target):
                duration = exact_time_grid(target)
                self.assertLessEqual(duration, target)
                self.assertLessEqual(target-duration, 2e-12*target)
                for steps in RESOLUTIONS:
                    dt = float(str(duration/steps))
                    time = 0.
                    for index in range(1, steps+1):
                        time += dt
                        self.assertEqual(time, index*dt)
                    self.assertEqual(time, float(str(duration)))

    def test_invalid_horizons(self):
        for target in (0., -1., math.inf, math.nan):
            with self.subTest(target=target):
                with self.assertRaises(ValueError):
                    exact_time_grid(target)


if __name__=="__main__":
    unittest.main()
