"""Checks of the exploratory sensor comparison (U-2026-018)."""
import unittest
from explore_sensor_gamma import SENSORS, ca_transient, fusion_probability, rhs


class SensorGammaTest(unittest.TestCase):
    def test_rhs_conserves_occupancy(self):
        for p in SENSORS.values():
            d = rhs([0.3, 0.2, 0.1, 0.1, 0.2, 0.1, 0.0], 2e-5, p['kon'], p['koff'], p['b'], p['fuse'])
            self.assertAlmostEqual(sum(d), 0.0, places=6)

    def test_transient_has_the_measured_peak_and_half_width(self):
        self.assertAlmostEqual(ca_transient(1e-3), 35.15e-6, delta=1e-12)
        half = (35.1e-6 / 2) + 0.05e-6
        self.assertAlmostEqual(ca_transient(1e-3 + 160e-6), half, delta=1e-10)

    def test_no_calcium_no_fusion_without_allosteric_leak(self):
        p = SENSORS['kochubey_2009']
        self.assertEqual(fusion_probability(0.0, p['koff'], p['b'], p['fuse'], dt=1e-6, t_end=1e-4), 0.0)

    def test_coarse_step_ordering(self):
        # Coarse step for speed; the recorded values use 4e-8 s with a half-step check.
        v = {k: fusion_probability(**p, dt=2e-7) for k, p in SENSORS.items()}
        self.assertGreater(v['kochubey_2009'], v['lou_2005'])
        self.assertGreater(v['lou_2005'], v['nakamura_table_s2'])
        self.assertAlmostEqual(v['kochubey_2009'], 0.1586, delta=2e-3)


if __name__ == '__main__':
    unittest.main()
