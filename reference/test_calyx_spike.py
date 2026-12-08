"""Known-signal and corruption tests for the study J (calyx spike) validator."""
import csv
import math
import os
import shutil
import tempfile
import unittest

import validate_calyx_spike as v

_CAL = None


def cal():
    global _CAL
    if _CAL is None:
        _CAL = v.calibrate()
    return _CAL


class Ghk(unittest.TestCase):
    def test_limit_at_zero_is_continuous(self):
        at0 = v.ghk_factor(0.0, 150.0, 2.5, v.T_MODEL)
        self.assertAlmostEqual(at0, v.F * (150.0 - 2.5), delta=1e-9 * abs(at0))
        for dv in (1e-12, 1e-9, 1e-7, -1e-7, 1e-5):
            self.assertAlmostEqual(v.ghk_factor(dv, 150.0, 2.5, v.T_MODEL) / at0, 1.0, delta=2e-3)
        # Taylor branch and exact branch agree at the switch point
        u = 1e-6 * v.R * v.T_MODEL / v.F
        a = v.ghk_factor(u * 0.999, 4.0, 153.25, v.T_MODEL)
        b = v.ghk_factor(u * 1.001, 4.0, 153.25, v.T_MODEL)
        self.assertAlmostEqual(a / b, 1.0, delta=1e-6)

    def test_sign(self):
        self.assertGreater(v.ghk_factor(0.0, 150.0, 2.5, v.T_MODEL), 0)          # K out
        self.assertLess(v.ghk_factor(-30e-3, 4.0, 153.25, v.T_MODEL), 0)        # Na in
        self.assertGreater(v.ghk_factor(+100e-3, 4.0, 153.25, v.T_MODEL), 0)    # beyond E_Na

    def test_reversal_at_nernst(self):
        for cin, cout in ((150.0, 2.5), (4.0, 153.25), (10.0, 153.25)):
            e = v.nernst(cin, cout, v.T_MODEL)
            scale = abs(v.ghk_factor(e + 20e-3, cin, cout, v.T_MODEL))
            self.assertLess(abs(v.ghk_factor(e, cin, cout, v.T_MODEL)), 1e-9 * scale)


class SteadyState(unittest.TestCase):
    def test_chains_are_fixed_points(self):
        for vm in (-100, -88, -80, -30, 0, 47):
            V = vm * 1e-3
            y = v.na_ss(V)
            self.assertAlmostEqual(sum(y), 1.0, places=12)
            r = v.na_rates(V)
            scale = max(r)
            for d in v.na_deriv(y, r):
                self.assertLess(abs(d), 1e-10 * scale)
            for p in (v.KV3, v.KV1):
                y = v.kv_ss(V, p)
                self.assertAlmostEqual(sum(y), 1.0, places=12)
                r = v.kv_rates(V, p)
                for d in v.kv_deriv(y, r):
                    self.assertLess(abs(d), 1e-10 * max(r))

    def test_initial_state_is_at_rest(self):
        par = v.arm_parameters('base', cal())
        rhs = v.make_rhs(par)
        d = rhs(v.initial_state(par['rest_v']), 0.0)
        self.assertLess(abs(d[0]), 1e-6)           # V/s: net current ~0 at rest
        for k in range(1, len(d)):
            self.assertLess(abs(d[k]), 1e-3)

    def test_rates_orientation(self):
        # O->I grows with depolarization, I->O shrinks (Yang 2014 / code orientation)
        r1, r2 = v.na_rates(-60e-3), v.na_rates(0.0)
        self.assertGreater(r2[4], r1[4])
        self.assertLess(r2[5], r1[5])
        a, b = v.ca_rates(-10e-3)
        self.assertAlmostEqual(a, 1159.0, delta=2.0)
        self.assertAlmostEqual(b, 272.7, delta=1.0)


class Calibration(unittest.TestCase):
    def test_registered_currents_are_reproduced(self):
        c = cal()
        self.assertAlmostEqual(c['na']['p'] * c['na']['o_peak'] * c['na']['ghk'], -12.2e-9, delta=1e-15)
        self.assertGreater(c['na']['t_peak_s'], 0)
        self.assertLess(c['na']['t_peak_s'], 10e-3)
        self.assertAlmostEqual(c['kv3']['p'] * c['kv3']['o_10ms'] * c['kv3']['ghk'], 13.6e-9, delta=1e-15)
        self.assertAlmostEqual(c['kv1']['p'] * c['kv1']['o_10ms'] * c['kv1']['ghk'], 6.2e-9, delta=1e-15)

    def test_leak_closes_rest_balance(self):
        for arm in ('base', 'rest88', 'ktotal'):
            p = v.arm_parameters(arm, cal())
            self.assertAlmostEqual(p['g_leak_s'] + p['g_channels_rest_s'], 1 / 191e6, delta=1e-18)
            net = p['i_channels_rest_a'] + p['g_leak_s'] * (p['rest_v'] - p['e_leak_v'])
            self.assertLess(abs(net), 1e-18)
        kt = v.arm_parameters('ktotal', cal())
        self.assertAlmostEqual(kt['p_kv3_m3_s'] / cal()['kv3']['p'], 22.5 / 19.8, places=12)


class Measures(unittest.TestCase):
    def test_half_width_and_slope_of_gaussian(self):
        dt, sigma, t0 = 1e-7, 0.1e-3, 2e-3
        vv = [-0.08 + 0.1 * math.exp(-((i * dt - t0) ** 2) / (2 * sigma ** 2)) for i in range(40001)]
        m = v.ap_measures(vv, dt, 0)
        self.assertAlmostEqual(m['amplitude_v'], 0.1, places=9)
        self.assertAlmostEqual(m['half_width_s'], 2 * sigma * math.sqrt(2 * math.log(2)), delta=1e-9)
        smax = 0.1 / sigma * math.exp(-0.5)
        self.assertAlmostEqual(m['dvdt_max_v_s'] / smax, 1.0, delta=1e-4)
        self.assertAlmostEqual(m['t_peak_s'], t0, delta=dt)

    def test_ica_measures_triangle(self):
        dt = 1e-7
        tri = [-1e-9 * max(0.0, 1 - abs(i * dt - 1e-3) / 0.2e-3) for i in range(20001)]
        q = v.ica_measures(tri, dt)
        self.assertAlmostEqual(q['ica_peak_a'], -1e-9, places=15)
        self.assertAlmostEqual(q['ica_fwhm_s'], 0.2e-3, delta=1e-9)
        self.assertAlmostEqual(q['ica_charge_c'], 1e-9 * 0.2e-3, delta=1e-17)


class Templates(unittest.TestCase):
    def test_durations(self):
        tr, td = v.template_durations('cosine')
        self.assertAlmostEqual(tr, 0.2786e-3, delta=1e-7)
        self.assertAlmostEqual(td, 0.7014e-3, delta=1e-7)
        tr, td = v.template_durations('linear')
        self.assertAlmostEqual(tr, 0.116 / 654, places=12)
        self.assertAlmostEqual(tr + td, 0.98e-3, places=12)

    def test_shapes_have_registered_half_width_and_slope(self):
        dt = 1e-8
        for shape in ('cosine', 'linear'):
            f = v.template(shape)
            vv = [f(i * dt) for i in range(int(round(v.TPL_TEND / dt)) + 1)]
            m = v.ap_measures(vv, dt, int(round(v.TPL_T0 / dt)))
            self.assertAlmostEqual(m['vmax_v'], 0.036, delta=1e-6)
            self.assertAlmostEqual(m['v0_v'], -0.080, places=12)
            self.assertAlmostEqual(m['half_width_s'], 0.49e-3, delta=2 * dt)
            self.assertAlmostEqual(m['dvdt_max_v_s'] / 654.0, 1.0, delta=1e-3)

    def test_imposed_ica_coarse_is_inward(self):
        q = v.ica_measures(v.imposed_ica('cosine', 1e-6), 1e-6)
        self.assertLess(q['ica_peak_a'], 0)
        self.assertGreater(q['ica_charge_c'], 0)


class Decisions(unittest.TestCase):
    def test_windows(self):
        self.assertEqual(v.classify(191e-6, v.J1_HW), 'supported')
        self.assertEqual(v.classify(159e-6, v.J1_HW), 'supported')
        self.assertEqual(v.classify(158e-6, v.J1_HW), 'same_order')
        self.assertEqual(v.classify(382e-6, v.J1_HW), 'same_order')
        self.assertEqual(v.classify(383e-6, v.J1_HW), 'not_supported')
        self.assertEqual(v.classify(90e-6, v.J1_HW), 'not_supported')
        self.assertEqual(v.classify(0.126, v.J2_AMP), 'supported')
        self.assertEqual(v.classify(0.110, v.J2_AMP), 'not_supported')
        self.assertEqual(v.classify(700.0, v.J2_DVDT), 'same_order')
        self.assertEqual(v.classify(1100.0, v.J2_DVDT), 'supported')
        self.assertEqual(v.classify(500.0, v.J2_DVDT), 'not_supported')
        self.assertEqual(v.classify(float('nan'), v.J1_HW), 'not_supported')
        good = {'ica_peak_a': -2.5e-9, 'ica_fwhm_s': 0.36e-3, 'ica_charge_c': 0.92e-12}
        self.assertEqual(v.classify_j3(good)[0], 'supported')
        self.assertEqual(v.classify_j3(dict(good, ica_peak_a=-1.5e-9))[0], 'not_supported')
        self.assertEqual(v.classify_j3(dict(good, ica_fwhm_s=0.5e-3))[0], 'not_supported')

    def test_step_halving_makes_unverified(self):
        arms = {'base': {'half_width_s': 3e-4, 'amplitude_v': 0.1, 'dvdt_max_v_s': 600.0},
                'base_half': {'half_width_s': 3e-4, 'amplitude_v': 0.1, 'dvdt_max_v_s': 600.0}}
        row = {'ica_peak_a': -2.5e-9, 'ica_fwhm_s': 0.36e-3, 'ica_charge_c': 0.92e-12}
        imp = {('cosine', v.DT): row, ('cosine', v.DT_HALF): dict(row)}
        j, val = v.decide(arms, imp, True)
        self.assertEqual(j['J1_half_width']['status'], 'same_order')
        self.assertEqual(j['J3_imposed_cosine']['status'], 'supported')
        self.assertFalse(val['unverified'])
        arms['base_half'] = dict(arms['base'], dvdt_max_v_s=610.0)
        j, val = v.decide(arms, imp, True)
        self.assertTrue(val['unverified'])
        self.assertEqual(j['J1_half_width']['status'], 'unverified')
        self.assertEqual(j['J1_half_width']['status_by_window'], 'same_order')
        arms['base_half'] = dict(arms['base'])
        j, val = v.decide(arms, imp, False)
        self.assertEqual(j['J3_imposed_cosine']['status'], 'unverified')


class Corruption(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.mkdtemp()
        self.write_files()

    def tearDown(self):
        shutil.rmtree(self.dir, ignore_errors=True)

    def write_files(self, corrupt=None, drop_col=None):
        rows = []
        for arm, dt in v.ARMS_ROWS.items():
            p = v.arm_parameters(arm, cal())
            r = {c: 0.0 for c in v.ARMS_COLS}
            r.update({k: p[k] for k in ('capacitance_f', 'rest_v', 'p_na_m3_s', 'p_kv3_m3_s', 'p_kv1_m3_s',
                                        'g_channels_rest_s', 'g_leak_s', 'e_leak_v', 'i_hold_a')})
            r.update(arm=arm, dt_s=dt, threshold_a=2e-9, stim_a=3e-9, v0_v=-0.08, vmax_v=0.02,
                     amplitude_v=0.1, half_width_s=3e-4, dvdt_max_v_s=600.0, ahp_min_v=-0.07,
                     ica_peak_a=-1.5e-9, ica_fwhm_s=7e-4, ica_charge_c=1.1e-12, ica_delay_s=4e-4)
            if corrupt and corrupt[0] == arm:
                r[corrupt[1]] *= corrupt[2]
            rows.append(r)
        cols = [c for c in v.ARMS_COLS if c != drop_col]
        with open(os.path.join(self.dir, 'arms.csv'), 'w', newline='') as fh:
            w = csv.writer(fh)
            w.writerow(cols)
            for r in rows:
                w.writerow([r[c] if c == 'arm' else repr(float(r[c])) for c in cols])
        with open(os.path.join(self.dir, 'imposed.csv'), 'w', newline='') as fh:
            w = csv.writer(fh)
            w.writerow(v.IMPOSED_COLS)
            for shape, dt in v.IMPOSED_ROWS:
                w.writerow([shape, dt, -2.5e-9, 0.3e-3, 0.8e-12])

    def test_clean_parameters_pass(self):
        code, a = v.validate(self.dir, run_dynamics=False, cal=cal())
        self.assertEqual(code, 0, a.get('discrepancies'))

    def test_corrupted_parameter_is_detected(self):
        for field in ('p_na_m3_s', 'g_leak_s', 'e_leak_v', 'p_kv1_m3_s'):
            self.write_files(corrupt=('cap20' if field != 'p_kv1_m3_s' else 'ktotal', field, 1.02))
            code, a = v.validate(self.dir, run_dynamics=False, cal=cal())
            self.assertEqual(code, 1, field)
            self.assertTrue(any(field in d['field'] for d in a['discrepancies']), field)
        self.write_files(corrupt=('base', 'p_na_m3_s', 1.005))      # within 1 %
        code, _ = v.validate(self.dir, run_dynamics=False, cal=cal())
        self.assertEqual(code, 0)

    def test_malformed_files(self):
        self.write_files(drop_col='ica_delay_s')
        code, a = v.validate(self.dir, run_dynamics=False, cal=cal())
        self.assertEqual(code, 1)
        self.assertIn('missing columns', a['error'])
        self.write_files()
        os.remove(os.path.join(self.dir, 'imposed.csv'))
        code, a = v.validate(self.dir, run_dynamics=False, cal=cal())
        self.assertEqual(code, 1)


if __name__ == '__main__':
    unittest.main()
