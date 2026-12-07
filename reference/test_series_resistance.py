"""Unit tests for the study N (series resistance) validator pieces."""
import csv
import contextlib
import io
import json
import math
import os
import shutil
import tempfile
import unittest

import validate_series_resistance as s
import validate_two_compartment as vt

GEO = vt.geometry(20.0, 100.0)
# Study K central values (closed-form kappas, linear P_Kv3; P_Kv1 from the K validator results)
K3 = vt.calibrate_kappa3()
K1 = vt.calibrate_kappa1()
P3 = vt.calibrate_p_kv3(K3)[0]
P1 = 1.2192375606535682e-15


class Traynelis(unittest.TestCase):
    def test_identity_without_rs(self):
        self.assertEqual(s.traynelis(13.6e-9, 47e-3, 0.0), 13.6e-9)

    def test_recovers_ohmic_current_at_command(self):
        # ohmic current G (V_C - V_rev) recorded with V_C = V_cmd - I Rs
        g, rs, vcmd, vrev = 100e-9, 2.1e6, 47e-3, -66e-3
        i = g * (vcmd - vrev) / (1.0 + g * rs)
        self.assertAlmostEqual(s.traynelis(i, vcmd, rs) / (g * (vcmd - vrev)), 1.0, delta=1e-12)

    def test_enlarges_outward_current(self):
        self.assertGreater(s.traynelis(14.1e-9, 40e-3, 3e6), 14.1e-9)


class Rise(unittest.TestCase):
    def test_exponential(self):
        dt, tau = 1e-7, 0.4e-3
        tr = [1.0 - math.exp(-i * dt / tau) for i in range(100001)]
        self.assertAlmostEqual(s.rise_10_90(tr, dt) / (tau * math.log(9.0)), 1.0, delta=1e-6)

    def test_first_crossings_interpolated(self):
        # levels 1 and 9 of the last sample (10); crossings at t = 0.5 and t = 3.0 (first ones)
        tr = [0.0, 2.0, 0.0, 8.0, 10.0, 5.0, 10.0]
        self.assertAlmostEqual(s.rise_10_90(tr, 1.0), 3.5 - 0.5, delta=1e-12)


class Filter(unittest.TestCase):
    def test_filter_ode_and_steady_value(self):
        rs, dt = 2.1e6, 1e-7
        raw = s.k_record(GEO, P3, K3, P1, K1, rs, 40e-3, dt=dt, t_end=2e-3)
        fil = s.k_record(GEO, P3, K3, P1, K1, rs, 40e-3, dt=dt, t_end=2e-3, filt=True)
        # pre-step record = steady holding current (inward Kv1 at -80 mV, a few pA)
        y = s.steady_k(GEO, P3, P1, rs, -80e-3)
        self.assertAlmostEqual(fil[0], (-80e-3 - y[2]) / rs, delta=1e-20)
        self.assertLess(abs(fil[0]), 1e-11)
        # tau_f dI_f/dt = I - I_f, checked by central differences after the fast transient
        for i in range(500, len(raw) - 1, 997):
            lhs = s.TAU_FILTER * (fil[i + 1] - fil[i - 1]) / (2 * dt)
            self.assertAlmostEqual(lhs, raw[i] - fil[i], delta=2e-3 * max(abs(raw[i]), 1e-9))
        self.assertLess(abs(fil[-1] - raw[-1]) / abs(raw[-1]), 1e-3)

    def test_filter_constant_at_hold(self):
        fil = s.k_record(GEO, P3, K3, P1, K1, 2.1e6, -80e-3, t_end=0.2e-3, filt=True)
        self.assertLess(max(abs(x - fil[0]) for x in fil), 1e-18)


class SeriesResistanceLimit(unittest.TestCase):
    def test_rs_to_zero_tends_to_ideal_clamp(self):
        t_end = 2e-3
        ideal = s.k_record(GEO, P3, K3, P1, K1, 0.0, 47e-3, t_end=t_end)[-1]
        errs = []
        for rs in (1e5, 5e4):
            r = s.k_record(GEO, P3, K3, P1, K1, rs, 47e-3, t_end=t_end)[-1]
            errs.append(abs(r - ideal) / abs(ideal))
            corr = s.traynelis(r, 47e-3, rs)
            self.assertLess(abs(corr - ideal) / abs(ideal), abs(r - ideal) / abs(ideal))
        self.assertLess(errs[1], 0.02)
        self.assertAlmostEqual(errs[0] / errs[1], 2.0, delta=0.05)    # first order in Rs

    def test_ideal_kv3_component_is_k_linear_calibration(self):
        a = s.k_record(GEO, P3, K3, P1, K1, 0.0, 47e-3)[-1]
        b = s.k_record(GEO, 0.0, K3, P1, K1, 0.0, 47e-3)[-1]
        self.assertAlmostEqual((a - b) / 13.6e-9, 1.0, delta=1e-9)

    def test_ideal_na_matches_k_validator(self):
        p = 1.3881089476854085e-15
        mine = s.na_peak(GEO, p, 0.0, False)[0]
        k = vt.na_clamp_current(p, GEO, vt.G_P)[0]
        self.assertAlmostEqual(mine / k, 1.0, delta=1e-6)

    def test_steady_state_with_rs(self):
        y = s.steady_k(GEO, P3, P1, 2.1e6, -80e-3)
        i_c = P3 * vt.n_inf(y[2] * 1e3) ** 3 * s._ghk_k_cal(y[2])
        lhs = (-80e-3 - y[2]) / 2.1e6
        self.assertAlmostEqual(lhs, i_c - (y[0] - y[2]) / GEO['r_ax_ohm'], delta=1e-18)


class Solver(unittest.TestCase):
    def test_matches_geometric_bisection(self):
        f = lambda x: x ** 0.7 + 0.1 * math.log(x)   # noqa: E731
        target = 2.0
        r = s.solve_log(f, target, 1.0, 1e-2, 1e2)
        lo, hi = 1e-2, 1e2
        while math.log(hi / lo) > 1e-8:
            mid = math.sqrt(lo * hi)
            if f(mid) < target:
                lo = mid
            else:
                hi = mid
        self.assertLess(abs(r / math.sqrt(lo * hi) - 1.0), 1e-8)
        self.assertLess(abs(f(r) - target), 1e-10)

    def test_unreachable(self):
        self.assertIsNone(s.solve_log(lambda x: x, 1e3, 1.0, 1e-2, 1e2))
        self.assertIsNone(s.solve_log(lambda x: x, 1e-3, 1.0, 1e-2, 1e2))

    def test_far_start(self):
        r = s.solve_log(lambda x: x * x, 900.0, 0.02, 1e-2, 1e2)
        self.assertAlmostEqual(r, 30.0, delta=1e-9)


class Decisions(unittest.TestCase):
    def arms(self, hw, ratio_na, ratio_k3, dh, da):
        return {'central': {'half_width_s': hw, 'p_na_m3_s': ratio_na, 'kappa3': ratio_k3,
                            'tea_half_width_change': dh, 'tea_amplitude_change': da},
                'ideal': {'p_na_m3_s': 1.0, 'kappa3': 1.0}}

    def test_windows(self):
        d = s.decide(self.arms(300e-6, 2.0, 1.0, 0.68, 0.10))
        self.assertEqual(d['N1_half_width']['status_by_window'], 'supported')
        self.assertEqual(d['N2_p_na_ratio']['status_by_window'], 'supported')
        self.assertEqual(d['N3_kappa3_ratio']['status_by_window'], 'supported')
        self.assertEqual(d['N4_tea']['status_by_window'], 'supported')
        d = s.decide(self.arms(450e-6, 1.3, 0.99, 0.30, 0.10))
        self.assertEqual(d['N1_half_width']['status_by_window'], 'same_order')
        self.assertEqual(d['N2_p_na_ratio']['status_by_window'], 'same_order')
        self.assertEqual(d['N3_kappa3_ratio']['status_by_window'], 'not_supported')
        self.assertEqual(d['N4_tea']['status_by_window'], 'not_supported')
        d = s.decide(self.arms(200e-6, 1.0, 1.0, 0.5, 0.10))
        self.assertEqual(d['N4_tea']['status_by_window'], 'same_order')
        self.assertTrue(d['N1_half_width']['interpretable'])
        d = s.decide(self.arms(200e-6, 1.0, 1.0, 0.2, 0.0))
        self.assertFalse(d['N1_half_width']['interpretable'])

    def test_unreachable_central(self):
        d = s.decide(self.arms(float('nan'), float('nan'), float('nan'), float('nan'), float('nan')))
        self.assertTrue(all(v['status_by_window'] == 'not_supported' for v in d.values()))


class SummaryReader(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.d)

    def _write(self, drop=None, nan_arm=None):
        p = os.path.join(self.d, 'summary.csv')
        with open(p, 'w', newline='') as fh:
            w = csv.writer(fh)
            w.writerow(['arm', 'key', 'value'])
            for a in s.ALL_ARMS:
                for k in s.SUMMARY_KEYS:
                    if (a, k) != drop:
                        w.writerow([a, k, 'NaN' if a == nan_arm else '1e-3'])
        return p

    def test_reads_nan_arm(self):
        r = s.read_summary(self._write(nan_arm='rs_high'))
        self.assertTrue(math.isnan(r['rs_high']['kappa3']))
        self.assertEqual(r['central']['kappa3'], 1e-3)

    def test_missing_key_is_error(self):
        with self.assertRaises(s.InputError):
            s.read_summary(self._write(drop=('central', 'kappa3')))

    def test_compare_cycles_and_changes(self):
        self.assertTrue(s.compare_value('cycles', 7.0, 8)[1])
        self.assertFalse(s.compare_value('cycles', 7.0, 9)[1])
        self.assertTrue(s.compare_value('tea_amplitude_change', 1e-7, 5e-7)[1])
        self.assertFalse(s.compare_value('kappa3', 1.0, 1.002)[1])
        self.assertTrue(s.compare_value('kappa3', float('nan'), float('nan'))[1])


class MatchedKv1Control(unittest.TestCase):
    def test_preserves_both_registered_limits(self):
        key = 'matched_kv1_half_width_s'
        k = s.K_REF_HALF_WIDTH

        def status(rust_width, python_width):
            rust = {'ideal': {key: rust_width}}
            python = {'arms': {'ideal': {key: python_width}}}
            return s.matched_kv1_control(rust, python)['status']

        self.assertEqual(status(k * 1.005, k * 1.005), 'verified')
        self.assertEqual(status(k * 1.0164, k * 1.0164), 'unverified')
        self.assertEqual(status(k, k * 1.002), 'unverified')
        self.assertEqual(status(float('nan'), k), 'not_evaluable')


class RequiredControlCli(unittest.TestCase):
    def cached_python(self, directory):
        with open(os.path.join(directory, 'python_results.json'), 'w') as fh:
            json.dump({'arms': {}, 'k_reference': {}}, fh)

    def test_missing_rust_cannot_pass_a_required_control(self):
        with tempfile.TemporaryDirectory() as directory:
            self.cached_python(directory)
            with open(os.path.join(directory, 'analysis.json'), 'w') as fh:
                json.dump({'matched_kv1_control': {'status': 'verified'}, 'exit_code': 0}, fh)
            with contextlib.redirect_stdout(io.StringIO()):
                code = s.main(['validator', directory, '--reuse-python', '--require-matched-kv1'])
            self.assertEqual(code, 1)
            with open(os.path.join(directory, 'analysis.json')) as fh:
                report = json.load(fh)
            self.assertEqual(report['matched_kv1_control']['status'], 'not_evaluable')
            self.assertEqual(report['exit_code'], 1)
            self.assertIn('summary.csv', report['error'])

    def test_python_only_mode_remains_available_without_required_control(self):
        with tempfile.TemporaryDirectory() as directory:
            self.cached_python(directory)
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(s.main(['validator', directory, '--reuse-python']), 0)


if __name__ == '__main__':
    unittest.main()
