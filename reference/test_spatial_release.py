"""Known-answer tests for the v0.28 spatial-release validator (study M)."""
import csv
import math
import unittest
from pathlib import Path

import numpy as np

import validate_spatial_release as m
from validate_stochastic import SplitMix64

ROOT = Path(__file__).resolve().parent.parent
L_DIR = ROOT / 'output' / 'imposed_ap'


class FixedRng:
    def __init__(self, values):
        self.values = list(values)

    def next_f64(self):
        return self.values.pop(0)


class HexLattice(unittest.TestCase):
    def test_first_shells_and_tie_order(self):
        pts = m.hex_layout(7)
        # centre + first shell, centroid is the origin
        self.assertAlmostEqual(math.fsum(x for x, _ in pts), 0.0, delta=1e-24)
        self.assertAlmostEqual(math.fsum(y for _, y in pts), 0.0, delta=1e-24)
        self.assertEqual(pts[0], (0.0, 0.0))
        angles = [math.atan2(y, x) for x, y in pts[1:]]
        self.assertEqual(angles, sorted(angles))          # ties ordered by ascending angle
        self.assertAlmostEqual(angles[0], -2 * math.pi / 3, places=12)
        self.assertAlmostEqual(angles[-1], math.pi, places=12)  # negative x axis is +pi, not -pi
        for x, y in pts[1:]:
            self.assertAlmostEqual(math.hypot(x, y), m.MESH_M, delta=1e-20)

    def test_take_first_n_and_centre(self):
        pts = m.hex_layout(4)
        raw = [(0.0, 0.0)] + [(m.MESH_M * math.cos(a), m.MESH_M * math.sin(a)) for a in (-2 * math.pi / 3, -math.pi / 3, 0.0)]
        cx, cy = sum(p[0] for p in raw) / 4, sum(p[1] for p in raw) / 4
        for (x, y), (rx, ry) in zip(pts, raw):
            self.assertAlmostEqual(x, rx - cx, delta=1e-21)
            self.assertAlmostEqual(y, ry - cy, delta=1e-21)

    def test_nearest_neighbour_is_mesh(self):
        pts = m.hex_layout(73)
        d = min(math.hypot(a[0] - b[0], a[1] - b[1]) for i, a in enumerate(pts) for b in pts[i + 1:])
        self.assertAlmostEqual(d, m.MESH_M, delta=1e-18)


class SensorSearch(unittest.TestCase):
    def test_distance_equals_pcd(self):
        for seed in range(9000, 9030):
            for arm in ('full', 'random_full', 'ring_full', 'hex18'):
                g = m.geometry(seed, arm)
                for (sx, sy) in g['sensors']:
                    d = m.nearest(g['channels'], sx, sy)
                    self.assertGreaterEqual(d, m.PCD_RANGE[0] - 1e-12)
                    self.assertLessEqual(d, m.PCD_RANGE[1] + 1e-12)
        g = m.geometry(9000, 'hex18')
        for sx, sy in g['sensors']:
            self.assertAlmostEqual(m.nearest(g['channels'], sx, sy), 15e-9, delta=1e-12)

    def test_outermost_crossing(self):
        chans = m.hex_layout(18)
        for phi in (0.1, 1.3, 2.9, -2.2):
            x, y, fb = m.place_sensor(chans, phi, 13e-9)
            self.assertFalse(fb)
            self.assertAlmostEqual(m.nearest(chans, x, y), 13e-9, delta=1e-12)
            r = math.hypot(x, y)
            # every point farther out on the ray is at least PCD away
            for k in range(1, 400):
                rr = r + k * 0.05e-9
                self.assertGreaterEqual(m.nearest(chans, rr * math.cos(phi), rr * math.sin(phi)), 13e-9 - 1e-15)

    def test_fallback_case_from_amendment(self):
        chans = m.hex_layout(4)
        x, y, fb = m.place_sensor(chans, 0.0369, 12.13e-9)
        self.assertTrue(fb)
        self.assertAlmostEqual(m.nearest(chans, x, y), 12.13e-9, delta=1e-15)

    def test_fallback_counts_match_coordinator(self):
        # coordinator: 0 fallbacks in the hex18/hexN/hex18_pcd arms over seeds 9000-10999 (subset here);
        # full 8, random_full 30, ring_full 181 were reproduced once over all 2000 seeds (slow, not in CI)
        n = sum(m.geometry(s, 'hex18_pcd')['fallback'] for s in range(9000, 9100))
        self.assertEqual(n, 0)


class Draws(unittest.TestCase):
    def test_box_muller(self):
        z = m.box_muller(FixedRng([0.3, 0.1]))
        self.assertAlmostEqual(z, math.sqrt(-2 * math.log(0.7)) * math.cos(0.2 * math.pi), places=15)
        rng = SplitMix64(123)
        zs = [m.box_muller(rng) for _ in range(40000)]
        self.assertAlmostEqual(sum(zs) / len(zs), 0.0, delta=0.02)
        self.assertAlmostEqual(math.sqrt(sum(v * v for v in zs) / len(zs)), 1.0, delta=0.02)

    def test_lognormal_n(self):
        rng = SplitMix64(7)
        ns = [m.draw_n(rng) for _ in range(40000)]
        self.assertTrue(all(3 <= n <= 73 for n in ns))
        # registered: lognormal of mean 18 (before truncation), percentiles 1 and 99 = 2.8 and 72
        self.assertAlmostEqual(math.exp(2.645 + 0.7 ** 2 / 2), 18.0, delta=0.05)
        self.assertAlmostEqual(math.exp(2.645 - 2.3263 * 0.7), 2.8, delta=0.05)
        self.assertAlmostEqual(math.exp(2.645 + 2.3263 * 0.7), 72.0, delta=0.5)
        rng = SplitMix64(8)
        raw = [math.exp(m.LOGN_MU + m.LOGN_S * m.box_muller(rng)) for _ in range(40000)]
        self.assertAlmostEqual(sum(raw) / len(raw), 18.0, delta=0.4)
        # truncation to [3, 73] and rounding lower the mean of the drawn N to about 17.3
        self.assertAlmostEqual(sum(ns) / len(ns), 17.3, delta=0.3)

    def test_draw_order_shared_geometry(self):
        # hex18 and full draw differently; full, meanfield_full, jitter*, lou_full share exact geometry
        for seed in (9000, 9001, 9555):
            g = m.geometry(seed, 'full')
            for arm in ('meanfield_full', 'lou_full', 'egta_full', 'sheng015'):
                self.assertEqual(m.geometry(seed, arm)['sensors'], g['sensors'])
            j = m.geometry(seed, 'jitter100')
            self.assertEqual(j['sensors'], g['sensors'])
            rng = SplitMix64(seed + m.GEOMETRY_SEED_OFFSET)
            z1 = m.one_zone(rng, m.cfg_of('full'))
            want = min(max(1e-3 + 100e-6 * z1['z'], 0.6e-3), 1.4e-3)
            self.assertEqual(j['onset'], want)
            self.assertEqual(g['onset'], 1e-3)

    def test_meinrenken_range(self):
        for seed in range(9000, 9050):
            g = m.geometry(seed, 'meinrenken')
            for sx, sy in g['sensors']:
                self.assertTrue(30e-9 - 1e-18 <= math.hypot(sx, sy) <= 300e-9 + 1e-18)
                self.assertGreaterEqual(m.nearest(g['channels'], sx, sy), 5e-9)

    def test_random_min_separation(self):
        for seed in range(9000, 9040):
            ch = m.geometry(seed, 'random_full')['channels']
            for i, a in enumerate(ch):
                for b in ch[i + 1:]:
                    self.assertGreaterEqual(math.hypot(a[0] - b[0], a[1] - b[1]), 10e-9)


@unittest.skipUnless((L_DIR / 'per_seed.csv').exists(), 'study-L output not available')
class ReproducesStudyL(unittest.TestCase):
    def test_grid_distances(self):
        with open(L_DIR / 'terminal.csv', newline='') as f:
            row = next(r for r in csv.DictReader(f) if r['config'] == 'cos_kochubey_stochastic')
        want = [float(v) for v in row['distances'].split('|')]
        g = m.l_control_geometry()
        got = [math.hypot(g['sensors'][0][0] - x, g['sensors'][0][1] - y) for x, y in g['channels']]
        for a, b in zip(got, want):
            self.assertAlmostEqual(a, b, delta=1e-20)

    def test_seeds(self):
        with open(L_DIR / 'per_seed.csv', newline='') as f:
            ref = {int(r['seed']): float(r['pv']) for r in csv.DictReader(f) if r['arm'] == 'cos_kochubey'}
        for seed in (6000, 6001, 6017):
            _, _, _, sim = m.sim_job(('L_control', seed))
            self.assertLess(abs(sim['released'][0][-1] / ref[seed] - 1), 1e-12)

    def test_mean_field_trace(self):
        with open(L_DIR / 'release_cos_kochubey_mean_field.csv', newline='') as f:
            rows = list(csv.DictReader(f))
        cfg = m.cfg_of('L_control')
        cfg['stochastic'] = False
        sim = m.simulate(m.l_control_geometry(), cfg, None)
        self.assertLess(max(abs(float(r['mean_sensor_ca']) / c - 1) for r, c in zip(rows, sim['ca'][0])), 1e-12)
        self.assertLess(abs(float(rows[-1]['mean_released']) / sim['released'][0][-1] - 1), 1e-12)


class SharedChannels(unittest.TestCase):
    def test_sensor_order_does_not_matter_and_sites_independent(self):
        g = m.geometry(9003, 'full')
        cfg = m.cfg_of('meanfield_full')
        a = m.simulate(g, cfg, None)
        g2 = dict(g, sensors=list(reversed(g['sensors'])))
        b = m.simulate(g2, cfg, None)
        for s in range(3):
            self.assertAlmostEqual(a['released'][s][-1], b['released'][2 - s][-1], delta=1e-15)
        one = dict(g, sensors=[g['sensors'][1]])
        c = m.simulate(one, cfg, None)
        self.assertAlmostEqual(c['released'][0][-1], a['released'][1][-1], delta=1e-15)


class EquivalentFit(unittest.TestCase):
    def test_batched_model_matches_study_l(self):
        import validate_imposed_ap as vi
        times = [i * 1e-6 for i in range(6001)]
        sr, sf = 80e-6, 140e-6
        mod = m.SensorModel(m.KOCHUBEY, 1e-6, 6000, 1)
        got = mod.rates(np.array([0.03]), np.array([sr]), np.array([sf]), np.array([1.3e-3]))[:, 0]
        g = lambda t: m.CA_BASE + 0.03 * math.exp(-(t - 1.3e-3) ** 2 / (2 * (sr if t < 1.3e-3 else sf) ** 2))
        rel, _ = vi.sensor_run(m.KOCHUBEY, [(g(t), g(t + 5e-7), g(t + 1e-6)) for t in times[:-1]], 1e-6,
                               vi.binding_equilibrium(m.KOCHUBEY, m.CA_BASE))
        want = [(b - a) / 1e-6 for a, b in zip(rel, rel[1:])]
        self.assertLess(max(abs(a - b) for a, b in zip(got, want)) / max(want), 1e-11)

    def test_recovers_two_sided_pulse(self):
        mod = m.SensorModel(m.KOCHUBEY, 1e-6, 6000, 10)
        a, sr, sf, t0 = 0.035, 100e-6, 180e-6, 1.4e-3
        data = mod.rates(np.array([a]), np.array([sr]), np.array([sf]), np.array([t0]))
        # small deterministic ripple: with exact data the cost tends to 0 and the relative ftol test of the
        # study-L Nelder-Mead never stops before the iteration cap
        data = data * (1 + 1e-3 * np.sin(np.arange(data.shape[0]))[:, None])
        tp = (1 + int(np.argmax(data[:, 0]))) * 10e-6
        res = m.fit_problems(data, [tp], 1e-6, 10, True)[0]['best']
        self.assertAlmostEqual(res['A_uM'], 35.0, delta=0.35)
        self.assertAlmostEqual(res['sigma_rise_us'], 100.0, delta=2.0)
        self.assertAlmostEqual(res['sigma_fall_us'], 180.0, delta=2.0)
        self.assertAlmostEqual(res['FWHM_us'], 1.1774 * 280, delta=3.0)
        self.assertTrue(res['converged'])

    def test_lockstep_nm_equals_study_l_nm(self):
        import validate_imposed_ap as vi
        fun = lambda x: (x[0] - 1) ** 2 + 3 * (x[1] + 2) ** 2 + (x[0] * x[1]) ** 2 / 10
        f = lambda pts, cols: [fun(p) for p in pts]
        x0s = [[0.0, 0.0], [3.0, 1.0]]
        res = m.nm_lockstep(f, x0s, [0, 1], [0.3, 0.3], max_iter=600)
        for x0, (x, v, it) in zip(x0s, res):
            rx, rv, _, rit = vi.nelder_mead(fun, x0, [0.3, 0.3])
            self.assertEqual(x, rx)
            self.assertEqual(v, rv)
            self.assertEqual(it, rit)


class Rules(unittest.TestCase):
    def test_windows_and_frontera(self):
        self.assertEqual(m.window_status(300e-6, m.M1_SUPPORTED, m.M1_SAME), 'supported')
        self.assertEqual(m.window_status(200e-6, m.M1_SUPPORTED, m.M1_SAME), 'same_order')
        self.assertEqual(m.window_status(100e-6, m.M1_SUPPORTED, m.M1_SAME), 'not_supported')
        self.assertEqual(m.window_status(0.065, m.M3_SUPPORTED, m.M3_SAME), 'same_order')
        self.assertEqual(m.window_status(0.06, m.M3_SUPPORTED, m.M3_SAME), 'not_supported')
        self.assertTrue(m.crosses(dict(lo=0.06, hi=0.075), m.M3_SUPPORTED + m.M3_SAME))
        self.assertFalse(m.crosses(dict(lo=0.08, hi=0.2), m.M3_SUPPORTED + m.M3_SAME))
        self.assertEqual(m.label('same_order', True, True), 'same_order frontera')
        self.assertEqual(m.label('supported', False, False), 'unverified')


class UnitReporting(unittest.TestCase):
    def test_microsecond_interval_converts_values_without_changing_seconds(self):
        seconds = m.ci([170e-6, 180e-6, 190e-6])
        original = dict(seconds)
        reported = m.ci_microseconds(seconds)
        self.assertAlmostEqual(reported['lo'], 170.5, delta=1e-9)
        self.assertAlmostEqual(reported['hi'], 189.5, delta=1e-9)
        self.assertEqual(reported['n'], 3)
        self.assertEqual(reported['missing'], 0)
        self.assertEqual(seconds, original)

    def test_unavailable_interval_keeps_null_bounds_and_counts(self):
        seconds = m.ci([None, float('nan')])
        self.assertEqual(m.ci_microseconds(seconds), {'lo': None, 'hi': None, 'n': 0, 'missing': 2})


class AttributionFitCoverage(unittest.TestCase):
    def test_bootstrap_tasks_cover_every_registered_attribution_in_order(self):
        res = {}
        for i, arm in enumerate(m.POINT_FIT_ARMS):
            res[arm] = dict(rate_series=[i, i + 1, i + 2], rate={'t_peak': .001},
                            binned={'rate': [i + 3, i + 4, i + 5], 't_peak': .001},
                            boot={'rates': [[i + 6, i + 7, i + 8], [i + 9, i + 10, i + 11]],
                                  't_peaks': [.0011, .0012]})
        tasks = {task[0]: task for task in m.equivalent_fit_tasks(res, 2)}
        for arm in {a for pair in m.ATTRIBUTION for a in pair[:2]}:
            task = tasks['boot_' + arm]
            np.testing.assert_array_equal(task[1][:, 0], res[arm]['binned']['rate'])
            np.testing.assert_array_equal(task[1][:, 1:], np.array(res[arm]['boot']['rates']).T)
            self.assertEqual(task[2], [.001, .0011, .0012])
            self.assertTrue(task[5])

    def test_all_attribution_intervals_preserve_paired_replicates(self):
        fits = {'two_sided_point': [], 'symmetric_point': []}
        for i, arm in enumerate(m.POINT_FIT_ARMS):
            fits['two_sided_point'].append({'best': {'A_uM': 30., 'FWHM_us': 100. + i}})
            fits['boot_' + arm] = [dict(best=dict(A_uM=30., FWHM_us=100. + i, converged=True))]
            fits['boot_' + arm] += [dict(best=dict(A_uM=30., FWHM_us=100. + i + shift,
                                                   converged=True)) for shift in (1., 3., 2.)]
        fits['symmetric_point'] = [{'best': {}} for _ in m.FIT_ARMS]
        eq = m.equivalent_fit_results(fits)
        for arm, reference, paired in m.ATTRIBUTION:
            self.assertIsNotNone(eq[arm]['ci_FWHM_us']['lo'])
            diffs = [a - b for a, b in zip(eq[arm]['boot_FWHM_us'], eq[reference]['boot_FWHM_us'])]
            interval = m.ci(diffs)
            if paired:
                want = m.POINT_FIT_ARMS.index(arm) - m.POINT_FIT_ARMS.index(reference)
                self.assertEqual(interval['lo'], want)
                self.assertEqual(interval['hi'], want)


if __name__ == '__main__':
    unittest.main()
