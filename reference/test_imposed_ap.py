"""Fast checks of the v0.28 imposed-AP validator on signals with known answers."""
import math
import statistics
import unittest

import validate_imposed_ap as v

SENSOR = dict(kon=1.15e5, koff=7900.0, b=0.26, f=1.0, l_plus=0.0, fusion_full=6960.0)


def grid(dt, end):
    return [i * dt for i in range(int(round(end / dt)) + 1)]


class Template(unittest.TestCase):
    def measure(self, shape, dt=1e-8):
        ts = [0.95e-3 + i * dt for i in range(int(0.5e-3 / dt))]
        vs = [v.template_v(shape, t) for t in ts]
        half = v.REST_V + v.AMP_V / 2
        above = [t for t, x in zip(ts, vs) if x >= half]
        slope = max((b - a) / dt for a, b in zip(vs, vs[1:]))
        return v.template_v(shape, v.ap_peak_time(shape)), above[-1] - above[0], slope

    def test_cosine(self):
        peak, hw, slope = self.measure('cos')
        self.assertAlmostEqual(peak, 0.046, places=12)
        self.assertAlmostEqual(hw, 191e-6, delta=2e-8)
        self.assertAlmostEqual(slope, 1108.0, delta=0.01)
        # Registered formula pi*126/(2*1108) = 0.178628 ms; the registry prints it rounded as 0.17865 ms.
        self.assertAlmostEqual(v.template_phases('cos')[0], math.pi * 0.126 / (2 * 1108), places=15)
        self.assertAlmostEqual(v.template_phases('cos')[0], 0.17865e-3, delta=3e-8)

    def test_linear(self):
        peak, hw, slope = self.measure('lin')
        self.assertAlmostEqual(peak, 0.046, places=9)
        self.assertAlmostEqual(hw, 191e-6, delta=2e-8)
        self.assertAlmostEqual(slope, 1108.0, delta=0.01)
        self.assertAlmostEqual(v.template_phases('lin')[1], 0.26828e-3, delta=1e-8)

    def test_rest_outside(self):
        for s in ('cos', 'lin'):
            self.assertEqual(v.template_v(s, 0.0), v.REST_V)
            self.assertEqual(v.template_v(s, 5e-3), v.REST_V)


class Sensor(unittest.TestCase):
    def test_conservation(self):
        dt = 1e-6
        ts = grid(dt, 2e-3)
        steps = v.gaussian_ca_steps(ts, dt, 0.04, 1e-4, 1e-3)
        rel, occ = v.sensor_run(SENSOR, steps, dt, v.binding_equilibrium(SENSOR, 1e-5))
        self.assertAlmostEqual(sum(occ) + rel[-1], 1.0, places=12)
        self.assertTrue(all(b >= a - 1e-18 for a, b in zip(rel, rel[1:])))
        self.assertGreater(rel[-1], 0.01)

    def test_no_fusion_without_calcium(self):
        dt = 1e-6
        rel, occ = v.sensor_run(SENSOR, [(0.0, 0.0, 0.0)] * 1000, dt, [1, 0, 0, 0, 0, 0])
        self.assertEqual(rel[-1], 0.0)
        self.assertEqual(occ[0], 1.0)

    def test_equilibrium_is_stationary_without_fusion(self):
        sp = dict(SENSOR, fusion_full=0.0)
        occ0 = v.binding_equilibrium(sp, 1e-5)
        _, occ = v.sensor_run(sp, [(1e-5,) * 3] * 500, 1e-6, occ0)
        self.assertTrue(all(abs(a - b) < 1e-14 for a, b in zip(occ, occ0)))

    def test_fusion_rates(self):
        self.assertEqual(v.fusion_rates(SENSOR), [0, 0, 0, 0, 0, 6960.0])
        lou = dict(kon=1e5, koff=4000, b=0.5, f=31.3, l_plus=2e-4, fusion_full=0.0)
        self.assertAlmostEqual(v.fusion_rates(lou)[5], 2e-4 * 31.3 ** 5)


class Fit(unittest.TestCase):
    def test_recovers_known_gaussian(self):
        dt = 4e-6
        ts = grid(dt, 2.4e-3)
        a, fwhm, t0 = 0.030, 250e-6, 1.0e-3
        r = v.model_rate(SENSOR, ts, a, fwhm / v.FWHM_PER_SIGMA, t0)
        peak_t = ts[1 + max(range(len(r)), key=lambda i: r[i])]
        fit = v.fit_equivalent_ca(SENSOR, ts, r, 20.0, 300.0, peak_t)
        self.assertAlmostEqual(fit['A_uM'], 30.0, delta=0.03)
        self.assertAlmostEqual(fit['FWHM_us'], 250.0, delta=0.25)
        self.assertAlmostEqual(fit['t0_s'], t0, delta=2e-7)
        self.assertGreater(fit['r2'], 0.99999)

    def test_nelder_mead_quadratic(self):
        x, f, _, _ = v.nelder_mead(lambda p: (p[0] - 1) ** 2 + 3 * (p[1] + 2) ** 2, [0, 0], [0.5, 0.5])
        self.assertAlmostEqual(x[0], 1, places=4)
        self.assertAlmostEqual(x[1], -2, places=4)


class Rules(unittest.TestCase):
    def test_l1(self):
        cases = {0.19: 'supported', 0.07: 'supported', 0.31: 'supported', 0.069: 'same_order',
                 0.0634: 'same_order', 0.5: 'same_order', 0.57: 'same_order', 0.063: 'not_supported',
                 0.025: 'not_supported', 0.58: 'not_supported'}
        for pv, want in cases.items():
            self.assertEqual(v.l1_status(pv), want, pv)

    def test_l2(self):
        self.assertEqual(v.l2_status(35.1, 320), 'supported')
        self.assertEqual(v.l2_status(24.3, 207), 'supported')
        self.assertEqual(v.l2_status(45.9, 433), 'supported')
        self.assertEqual(v.l2_status(24.2, 320), 'not_supported')
        self.assertEqual(v.l2_status(35.1, 434), 'not_supported')
        self.assertEqual(v.l2_status(20.0, 300), 'not_supported')

    def test_unverified_overrides(self):
        self.assertEqual(v.final_status('supported', False), 'unverified')
        self.assertEqual(v.final_status('not_supported', True), 'not_supported')


class Summary(unittest.TestCase):
    def make(self):
        vals = [(i * 7919 % 2000) / 20000 for i in range(v.SEEDS)]
        s = sorted(vals)
        mean = sum(vals) / len(vals)
        row = dict(seeds=v.SEEDS, pv_mean=mean, pv_median=statistics.median(vals), pv_q05=s[99],
                   pv_q95=s[1899], pv_max=s[-1])
        mf = dict(seeds=1, pv_mean=0.02, pv_median=0.02, pv_q05=0.02, pv_q95=0.02, pv_max=0.02)
        summary = {('cos_kochubey', 'stochastic'): row, ('cos_kochubey', 'mean_field'): mf}
        final = {('cos_kochubey', 'stochastic'): mean, ('cos_kochubey', 'mean_field'): 0.02}
        return summary, {'cos_kochubey': vals}, final

    def test_clean_summary_passes(self):
        self.assertEqual(v.check_summary(*self.make()), [])

    def test_corrupt_mean_detected(self):
        summary, per_seed, final = self.make()
        summary[('cos_kochubey', 'stochastic')]['pv_mean'] *= 1.001
        self.assertTrue(v.check_summary(summary, per_seed, final))

    def test_corrupt_max_and_quantile_detected(self):
        summary, per_seed, final = self.make()
        summary[('cos_kochubey', 'stochastic')]['pv_max'] = 0.5
        summary[('cos_kochubey', 'stochastic')]['pv_q95'] = 0.0
        bad = v.check_summary(summary, per_seed, final)
        self.assertTrue(any('pv_max' in b for b in bad) and any('pv_q95' in b for b in bad))

    def test_missing_seed_detected(self):
        summary, per_seed, final = self.make()
        per_seed['cos_kochubey'] = per_seed['cos_kochubey'][:-1]
        self.assertTrue(v.check_summary(summary, per_seed, final))

    def test_mean_field_vs_release_file(self):
        summary, per_seed, final = self.make()
        final[('cos_kochubey', 'mean_field')] = 0.021
        self.assertTrue(v.check_summary(summary, per_seed, final))


if __name__ == '__main__':
    unittest.main()
