"""Unit tests for the study K (two-compartment calyx spike) validator pieces."""
import csv
import math
import os
import shutil
import tempfile
import unittest

import validate_two_compartment as v


class Kv3Gate(unittest.TestCase):
    def test_n_inf_cubed_is_measured_boltzmann(self):
        for vm in (-100.0, -60.0, -20.0, -2.9, 0.0, 20.0, 47.0):
            target = 1.0 / (1.0 + math.exp(-(vm + 2.9) / 7.8))
            self.assertAlmostEqual(v.n_inf(vm) ** 3, target, delta=1e-12)
        self.assertAlmostEqual(v.n_inf(v.V_HALF_N), 0.5, delta=1e-12)

    def test_delta3_aligns_half_points(self):
        # alpha = beta of Wang's tau shape at V_HALF_W; shifted tau peaks at n_inf = 0.5
        a = v.W3_A * math.exp(v.W3_S * v.V_HALF_W)
        self.assertAlmostEqual(a, v.W3_B, delta=1e-12)
        self.assertAlmostEqual(v.V_HALF_W + v.DELTA3, v.V_HALF_N, delta=1e-12)

    def test_kappa3_gives_half_ms_rise(self):
        k3 = v.calibrate_kappa3()
        self.assertAlmostEqual(v.kv3_rise_ms(k3), 0.5, delta=1e-9)
        tau = k3 * v.tau_w_ms(40.0 - v.DELTA3) * 1e-3
        sim = v.simulate_gate_rise(lambda x: v.n_inf(x * 1e3), tau, -80e-3, 40e-3, 3, dt=1e-8)
        self.assertLess(abs(sim - 0.5e-3) / 0.5e-3, 1e-3)


class Kv1Gate(unittest.TestCase):
    def test_kappa1_gives_two_ms_rise(self):
        k1 = v.calibrate_kappa1()
        self.assertAlmostEqual(v.kv1_rise_ms(k1), 2.0, delta=1e-9)
        tau = k1 * v.tau_l_ms(0.0 - v.delta1(-20.1)) * 1e-3
        self.assertAlmostEqual(tau * math.log(9.0), 2.0e-3, delta=1e-12)
        sim = v.simulate_gate_rise(lambda x: v.w_inf(x * 1e3), tau, -80e-3, 0.0, 1, dt=1e-8)
        self.assertLess(abs(sim - 2.0e-3) / 2.0e-3, 1e-3)

    def test_ishikawa_arm(self):
        k1 = v.calibrate_kappa1(-42.0, 2.3, 1.2, 20.0)
        self.assertAlmostEqual(v.kv1_rise_ms(k1, -42.0, 2.3, 20.0), 1.2, delta=1e-9)
        self.assertAlmostEqual(v.delta1(-42.0), -42.0 - v.V_HALF_L, delta=1e-12)


class Geometry(unittest.TestCase):
    def test_central(self):
        g = v.geometry(20, 100)
        self.assertAlmostEqual(g['r_ax_ohm'] / 2.73e6, 1.0, delta=0.002)
        self.assertAlmostEqual(g['c_h_f'], 1e-2 * math.pi * 2.16e-6 * 20e-6, delta=1e-20)
        self.assertAlmostEqual(g['c_h_f'] + g['c_c_f'], 16.7e-12, delta=1e-24)

    def test_scaling(self):
        a, b = v.geometry(12, 50), v.geometry(36, 200)
        self.assertAlmostEqual(b['r_ax_ohm'] / a['r_ax_ohm'], 3 * 4, delta=1e-9)


def passive_par(vh0_ok=True):
    g = v.geometry(20, 100)
    par = dict(g)
    par.update(p_na_m3_s=0.0, p_kv1_m3_s=0.0, p_kv3_m3_s=0.0, g_p=0.0, e_na=0.05, g_ca=0.0,
               g_leak_h_s=0.0, g_leak_c_s=0.0, e_leak_h_v=0.0, e_leak_c_v=0.0, i_hold_h_a=0.0, i_hold_c_a=0.0,
               q10=3.0, kappa1=1.0, kappa3=0.4, delta1_v=0.0, delta3_v=0.0, kv1_vh=-20.1, kv1_k=12.8)
    return par


class AxialCharge(unittest.TestCase):
    def test_rhs_axial_terms_cancel(self):
        """C_H dV_H/dt + C_C dV_C/dt = -(I_ion,H + I_ion,C) + I_stim at any state."""
        par = passive_par()
        par.update(p_na_m3_s=1e-15, p_kv1_m3_s=2e-15, p_kv3_m3_s=2e-15, g_p=4e-9, g_ca=48.9e-9)
        rhs = v.make_rhs(par)
        y = v.initial_state(par)
        y[0], y[8] = -40e-3, -70e-3
        d_full = rhs(y, 1e-9)
        par0 = dict(par)
        par0['r_ax_ohm'] = 1e300   # same state, axial coupling removed
        d0 = v.make_rhs(par0)(y, 1e-9)
        q_full = par['c_h_f'] * d_full[0] + par['c_c_f'] * d_full[8]
        q0 = par['c_h_f'] * d0[0] + par['c_c_f'] * d0[8]
        self.assertAlmostEqual(q_full / q0, 1.0, delta=1e-9)

    def test_passive_charge_conserved(self):
        par = passive_par()
        rhs = v.make_rhs(par)
        y = v.initial_state(par)
        y[0] = -20e-3
        q0 = par['c_h_f'] * y[0] + par['c_c_f'] * y[8]
        dt = 1e-8
        for _ in range(10000):   # ~30 equilibration time constants
            k1 = rhs(y, 0.0)
            k2 = rhs([a + dt / 2 * b for a, b in zip(y, k1)], 0.0)
            k3 = rhs([a + dt / 2 * b for a, b in zip(y, k2)], 0.0)
            k4 = rhs([a + dt * b for a, b in zip(y, k3)], 0.0)
            y = [a + dt / 6 * (p + 2 * q + 2 * r + s) for a, p, q, r, s in zip(y, k1, k2, k3, k4)]
        q1 = par['c_h_f'] * y[0] + par['c_c_f'] * y[8]
        self.assertLess(abs(q1 - q0) / abs(q0), 1e-12)
        vmean = q0 / 16.7e-12
        self.assertAlmostEqual(y[0], vmean, delta=1e-9)
        self.assertAlmostEqual(y[8], vmean, delta=1e-9)


class Decisions(unittest.TestCase):
    def test_windows(self):
        self.assertEqual(v.classify(191e-6, v.K1_HW), 'supported')
        self.assertEqual(v.classify(300e-6, v.K1_HW), 'same_order')
        self.assertEqual(v.classify(400e-6, v.K1_HW), 'not_supported')
        self.assertEqual(v.classify(110e-3, v.K2_AMP), 'not_supported')
        self.assertEqual(v.classify(800.0, v.K2_DVDT), 'same_order')

    def test_unreachable_central(self):
        d = v.decisions({'reachable': 0, 'half_width_s': float('nan')}, {})
        self.assertEqual(d['K1_half_width']['status'], 'not_supported')
        self.assertIsNotNone(d['K1_half_width']['cause'])


class SummaryReader(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.d)

    def _write(self, drop=None):
        p = os.path.join(self.d, 'summary.csv')
        cfgs = ['central', 'central_half'] + [v.grid_name(L, r) for L in v.GRID_L for r in v.GRID_RA] + list(v.ARMS)
        with open(p, 'w', newline='') as fh:
            w = csv.writer(fh)
            w.writerow(['config', 'key', 'value'])
            for c in cfgs:
                for k in v.SUMMARY_KEYS:
                    if (c, k) != drop:
                        w.writerow([c, k, '1' if k == 'reachable' else '1e-3'])
        return p

    def test_reads_complete(self):
        r = v.read_summary(self._write())
        self.assertEqual(r['central']['reachable'], 1.0)

    def test_missing_key_is_error(self):
        with self.assertRaises(v.InputError):
            v.read_summary(self._write(drop=('central', 'kappa3')))


if __name__ == '__main__':
    unittest.main()
