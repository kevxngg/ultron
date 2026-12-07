"""Independent validator for the v0.28 spatial-release study (study M).

Registration: docs/science-superpowers/preregistrations/v0.28-spatial-release.md
Written from the registration (and the coordinator's amendment on perimeter
sensor placement) without reading the Rust code. It
- regenerates the active-zone geometry (SplitMix64(seed + 1 000 000), registered draw order);
- re-simulates a population of sensors sharing the channels of an active zone
  (mean field and stochastic C0-C1-O channels, five-site Kochubey sensor with fusion
  from the full state, refilling site, terminal residual Ca2+) with RK4 at dt;
- recomputes every registered measure from the Rust CSVs (Pv, r(t), sensor Ca2+,
  two-sided and symmetric equivalent Ca2+, bootstrap, paired attribution) and
  applies M1-M3 and the validity rules.

Usage:
    python reference/validate_spatial_release.py <dir>
    python reference/validate_spatial_release.py --self-test <dir> [--seeds 20] [--fit-boot 10]

Files expected in <dir> (written by `cargo run --release --example spatial_release`):
  geometry_<arm>.csv   seed,kind,index,x_m,y_m        arms full, random_full, ring_full, meinrenken,
                       overlap200; seeds 9000-9009; kind = channel | sensor | onset
                       (onset: index 0, x_m = AP onset in s, y_m = 0). Channel index = channel order
                       used by the RNG (overlap: zone 1 then zone 2); sensor index = site index.
                       Other kinds/columns are ignored.
  per_site_<arm>.csv   seed,site,pv                    every arm (L_control: site 0) incl. meanfield_full_half
  rate_<arm>.csv       time_s,mean_released,mean_sensor_ca   mean over all sites of all zones, every
                       time step 0..6 ms (meanfield_full_half: dt 0.5 us)
  az_released_<arm>.csv  seed,sites,c0,c1,...,c600     per zone: sum over its sites of `released` at
                       t = k * 10 us (k = 0..600); every arm. Needed for the bootstrap of r(t).
  trace_full_s<seed>_site<k>.csv  time_s,v,ca_sensor,released   seeds 9000-9002, every site
  meanfield_site_ca.csv  seed,site,ca_peak_mol_m3,ca_hw_s   meanfield_full, all zones (hw above the
                       t = 0 value, as in study L)
  summary.csv          arm,dt_s,azs,sites,pv_mean,pv_q05,pv_q25,pv_median,pv_q75,pv_q95,pv_max,pv_cv,
                       rate_peak_per_s,rate_hw_s,rate_peak_delay_s,sensor_ca_peak_mol_m3,sensor_ca_hw_s,
                       fallback_sensors
Writes <dir>/analysis.json. Exit code 0 when the cross-check agrees, 1 otherwise.
"""
import csv
import json
import math
import os
import random
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import validate_imposed_ap as vi  # noqa: E402
from validate_stochastic import SplitMix64  # noqa: E402
from validate_release import gate_rates, ghk, free, ratio_of  # noqa: E402
from constants import F  # noqa: E402

# ---------------------------------------------------------------- registered constants
REGISTRATION = 'docs/science-superpowers/preregistrations/v0.28-spatial-release.md'
END_S = 6e-3
AP_ONSET_S = 1e-3
MESH_M = 30e-9
N_FIXED = 18
LOGN_MU, LOGN_S, N_MIN, N_MAX = 2.645, 0.7, 3, 73
PCD_FIXED = 15e-9
PCD_RANGE = (11e-9, 19e-9)
RANDOM_MIN_SEP = 10e-9
RANDOM_MAX_TRIES = 10000
SEARCH_STEP = 0.1e-9
BISECT_TOL = 1e-13
MEIN_MEAN, MEIN_SD, MEIN_LO, MEIN_HI, MEIN_CLEAR = 118e-9, 59e-9, 30e-9, 300e-9, 5e-9
ONSET_CLIP = (0.6e-3, 1.4e-3)
SENSORS_PER_AZ = 3
GEOMETRY_SEED_OFFSET = 1_000_000
AZ_FIRST, AZ_COUNT = 9000, 2000
L_FIRST, L_COUNT = 6000, 2000
GEOM_SEEDS = range(9000, 9010)
TRACE_SEEDS = range(9000, 9003)
GEOM_ARMS = ('full', 'random_full', 'ring_full', 'meinrenken', 'overlap200')
L_PV_REFERENCE = 0.025362149416083196
MARK_STRIDE_S = 10e-6
N_MARKS = 600
BOOT, FIT_BOOT, BOOT_SEED = 1000, 200, 20260
CA_BASE = 1e-5          # 10 nM in mol/m3
SIGMA_RISE_MIN = 69e-6
FWHM_TWO_SIDED = 1.1774  # registered FWHM = 1.1774 * (sigma_rise + sigma_fall)
FWHM_PER_SIGMA = 2.3548
FIT_ARMS = ('L_control', 'hex18', 'full', 'meanfield_full', 'jitter100', 'meinrenken')
M1_SUPPORTED, M1_SAME = (249e-6, 405e-6), (164e-6, 654e-6)
M2_A_UM, M2_FWHM_US = (24.3, 45.9), (207.0, 433.0)
M3_SUPPORTED, M3_SAME = (0.07, 0.31), (0.19 / 3, 0.57)
CROSS_TOL = 0.01
GEOM_TOL = 1e-9

# Terminal of study L (TerminalParameters::calyx_p14_corrected_for_spike, values as exported by
# study L in output/imposed_ap/terminal.csv; p_channel gives 0.35 pA at V* of the cosine template).
TERMINAL = dict(temperature_k=297.15, ca_out=2.0, ca_rest=1e-5, p_channel=2.0093903209726547e-19,
                bouton_channels=30.0, diffusion_m2_s=2.2e-10, buffers=[(0.176, 5e5, 1e5)],
                volume_m3=5.654866776461626e-20, fixed_ratio=40.0, extrusion_s=820.0, refill_s=5.0)
KOCHUBEY = dict(kon=1.15e5, koff=7900.0, b=0.26, f=1.0, l_plus=0.0, fusion_full=6960.0)
LOU = dict(kon=1e5, koff=4000.0, b=0.5, f=31.3, l_plus=2e-4, fusion_full=0.0)   # study L cos_lou
EGTA = (10.0, 1.05e4, 0.735)  # self-test only (the Rust add_egta_10mm_calyx_p14 is not read)

ARMS = {
    'L_control': dict(layout='L'),
    'hex18': dict(n='fixed', pcd='fixed'),
    'hexN': dict(n='var', pcd='fixed'),
    'hex18_pcd': dict(n='fixed', pcd='uniform'),
    'full': dict(),
    'random_full': dict(layout='random'),
    'ring_full': dict(layout='ring'),
    'meinrenken': dict(pcd='meinrenken'),
    'overlap780': dict(overlap=780e-9),
    'overlap200': dict(overlap=200e-9),
    'meanfield_full': dict(stochastic=False),
    'jitter50': dict(sigma=50e-6),
    'jitter100': dict(sigma=100e-6),
    'sheng015': dict(p_channel='sheng'),
    'lou_full': dict(sensor='lou'),
    'egta_full': dict(egta=True),
    'meanfield_full_half': dict(stochastic=False, dt=5e-7),
}
DEFAULT_CFG = dict(layout='hex', n='var', pcd='uniform', overlap=None, sigma=0.0, stochastic=True,
                   sensor='kochubey', p_channel='L', egta=False, dt=1e-6)
MAIN_ARMS = [a for a in ARMS if a != 'meanfield_full_half']
ATTRIBUTION = [('hex18', 'L_control', False), ('hexN', 'hex18', True), ('hex18_pcd', 'hex18', True),
               ('full', 'meanfield_full', True), ('random_full', 'full', True), ('ring_full', 'full', True),
               ('overlap780', 'full', True), ('overlap200', 'full', True), ('jitter50', 'full', True),
               ('jitter100', 'full', True)]
POINT_FIT_ARMS = sorted({a for pair in ATTRIBUTION for a in pair[:2]} | set(FIT_ARMS), key=MAIN_ARMS.index)

AMBIGUITIES = [
    'Hex ties: lattice distance compared exactly in integers (i^2 + i*j + j^2), ties by atan2 in (-pi, pi]; '
    'y of the j = 0 row is +0.0 so the negative x axis has angle +pi.',
    'Centring on the centroid applies to hex only (the registry says so only for hex); random is centred on '
    'the disc centre, ring on its centre. Sensor rays start at that origin.',
    'Perimeter search (coordinator amendment): rho_k = R_max + PCD - k * 0.1 nm (multiplication, not '
    'accumulation), continuing through negative rho; bisection keeps the outer end (nearest channel >= PCD) '
    'until the bracket is <= 1e-13 m and returns that outer end. If rho < -(R_max + PCD) is reached without '
    'a point closer than PCD: sensor = c + PCD*u, c = channel with the largest projection c.u (first in '
    'channel order on ties). No extra draws.',
    'summary.csv fallback_sensors (coordinator addition) is compared exactly with the validator count over all '
    'zones of each arm (the registered geometry export, seeds 9000-9009, contains no fallback sensor).',
    'R_max = largest distance of a channel from the ray origin.',
    'Variable N: Box-Muller from two uniforms, N = floor(exp(2.645 + 0.7 z) + 0.5) (round half away from zero '
    'as Rust f64::round), whole draw repeated if N outside [3, 73]. Same Box-Muller for Meinrenken and onset.',
    'Meinrenken: one Box-Muller per attempt; any failure (outside [30, 300] nm or < 5 nm from a channel) '
    'redraws a fresh normal. Sensor at d*(cos phi_k, sin phi_k) from the hex centroid.',
    'Overlap: the second zone repeats draws 1-5 (N, positions, phi0, PCDs, onset draw) in the same generator, '
    'its sensors are placed against its own channels before the translation by D in x; channels are listed '
    'zone 1 then zone 2 (stochastic draws in that order), sites 0-2 then 3-5. Both zones share one AP '
    '(the onset of zone 1; sigma = 0 in the overlap arms anyway) and one residual Ca2+.',
    'Each sensor sees the planar distance to each channel (all in one plane), no cutoff, kernel '
    'exp(-r/lambda)/(4 pi D r) with lambda from the free ATP at the residual Ca2+, as in the study-L terminal.',
    'Jitter shifts the whole AP template of the zone; r(t) peak delay is measured from the nominal AP peak '
    '(1 ms + rise time).',
    'r(t) per step is assigned to the end of the step (study L); half-width above 0 with linear interpolation; '
    'sensor Ca2+ half-width above the t = 0 value (study L hw_above_rest).',
    'Pv quantiles: linear interpolation (numpy default); CV = sample SD (ddof 1) / mean, over all sites.',
    'Bootstrap: random.Random(20260); 1000 lists of n indices (randrange) shared by every paired arm; the '
    'unpaired L_control uses the next 1000 lists of the same generator. Fit bootstrap = first 200 lists. '
    '95 % CI = 2.5/97.5 percentiles (linear).',
    'Bootstrap of r(t) and of the equivalent fit uses per-zone released sampled every 10 us (az_released_*.csv, '
    'rate per 10 us bin); the point estimates use the full-resolution rate_*.csv. The binned point estimate is '
    'reported next to each CI.',
    'Two-sided fit: parameters (ln A[uM], ln sigma_rise[us], ln sigma_fall[us], t0*1e4 s), steps '
    '(0.3, 0.3, 0.3, 0.5), sigma_rise < 69 us gives cost 1e30 (also t0 outside [0, 6 ms], sigma < 0.1 us, '
    'A > 10 mM); the three registered starts all use t0 = time of the max of r(t) (registry gives t0 only for '
    'the first); best = lowest cost. Nelder-Mead as in study L (xtol 1e-7, ftol 1e-12) with max 1000 '
    'iterations. Symmetric variant = study L procedure (starts at t_peak, -50 us, +50 us); reported as the '
    'first-start fit (L definition) and the lowest-cost fit.',
    'Least squares on per-step r(t) scaled by 1/max r; model = deterministic Kochubey sensor from binding '
    'equilibrium at 10 nM, no refill, RK4 at the data dt with Ca at t, t+dt/2, t+dt. Where Ca equals 10 nM '
    'exactly in floating point the RK4 step is applied as its exact linear propagator (identical up to '
    'rounding).',
    'Two-sided point and bootstrap fits also cover every endpoint of the attribution list (hexN, hex18_pcd, '
    'random_full, ring_full, overlap*, jitter50), preserving the same first 200 resampling lists so every '
    'registered FWHM difference has its bootstrap CI. Symmetric fits remain limited to the six primary arms.',
    'Frontera: the 95 % CI strictly contains a window limit (M2: either the A or the FWHM CI). '
    'M3 same_order window is [0.19/3, 0.57] exactly as L1.',
    'Validity also checks summary.csv against the recomputation (pv_mean 1e-9, rate_hw_s 0.5 us, delays 1 dt, '
    'peaks 1e-9, sensor hw 2 dt, quantiles bracketed by order statistics, CV 1e-3).',
    'sheng015: 0.15 pA at 0 mV and 2 mM taken as P*2F*(2 mM - 0) (self-test only; the validator does not '
    're-simulate sheng015, lou_full or egta_full).',
]


def require(ok, message):
    if not ok:
        raise ValueError(message)


def cfg_of(arm):
    c = dict(DEFAULT_CFG)
    c.update(ARMS[arm])
    return c


# ---------------------------------------------------------------- random draws
def box_muller(rng):
    u1 = rng.next_f64()
    u2 = rng.next_f64()
    return math.sqrt(-2.0 * math.log(1.0 - u1)) * math.cos(2.0 * math.pi * u2)


def draw_n(rng):
    while True:
        n = int(math.floor(math.exp(LOGN_MU + LOGN_S * box_muller(rng)) + 0.5))
        if N_MIN <= n <= N_MAX:
            return n


# ---------------------------------------------------------------- layouts
def hex_layout(n, a=MESH_M):
    k = int(math.ceil(math.sqrt(n))) + 3
    limit = 3 * k * k / 4
    pts = []
    for i in range(-k, k + 1):
        for j in range(-k, k + 1):
            q = i * i + i * j + j * j
            if q < limit:
                x, y = a * (i + j / 2), a * (j * math.sqrt(3) / 2)
                pts.append((q, math.atan2(y, x), x, y))
    require(len(pts) >= n, 'hex lattice too small')
    pts.sort(key=lambda p: (p[0], p[1]))
    sel = [(p[2], p[3]) for p in pts[:n]]
    cx = math.fsum(p[0] for p in sel) / n
    cy = math.fsum(p[1] for p in sel) / n
    return [(x - cx, y - cy) for x, y in sel]


def random_layout(n, rng, a=MESH_M):
    radius = math.sqrt(n * (math.sqrt(3) / 2) * a * a / math.pi)
    out = []
    for _ in range(n):
        for _tries in range(RANDOM_MAX_TRIES):
            r = radius * math.sqrt(rng.next_f64())
            th = 2 * math.pi * rng.next_f64()
            x, y = r * math.cos(th), r * math.sin(th)
            if all(math.hypot(x - cx, y - cy) >= RANDOM_MIN_SEP for cx, cy in out):
                out.append((x, y))
                break
        else:
            raise ValueError('design error: random layout needed more than 10000 tries for one channel')
    return out


def ring_layout(n, a=MESH_M):
    rho = n * a / (2 * math.pi)
    return [(rho * math.cos(2 * math.pi * k / n), rho * math.sin(2 * math.pi * k / n)) for k in range(n)]


def nearest(chans, x, y):
    return min(math.hypot(x - cx, y - cy) for cx, cy in chans)


def place_sensor(chans, phi, pcd):
    """Registered perimeter search + coordinator fallback. Returns (x, y, fallback)."""
    ux, uy = math.cos(phi), math.sin(phi)
    rmax = max(math.hypot(cx, cy) for cx, cy in chans)
    r0 = rmax + pcd
    k = 0
    prev = None
    while True:
        rho = r0 - k * SEARCH_STEP
        if rho < -(rmax + pcd):
            proj = [cx * ux + cy * uy for cx, cy in chans]
            j = max(range(len(chans)), key=lambda i: proj[i])
            return chans[j][0] + pcd * ux, chans[j][1] + pcd * uy, True
        if nearest(chans, rho * ux, rho * uy) < pcd:
            break
        prev = rho
        k += 1
    require(prev is not None, 'perimeter search started inside PCD')
    hi, lo = prev, rho
    while hi - lo > BISECT_TOL:
        mid = 0.5 * (hi + lo)
        if nearest(chans, mid * ux, mid * uy) < pcd:
            lo = mid
        else:
            hi = mid
    return hi * ux, hi * uy, False


def one_zone(rng, cfg):
    n = N_FIXED if cfg['n'] == 'fixed' else draw_n(rng)
    if cfg['layout'] == 'hex':
        chans = hex_layout(n)
    elif cfg['layout'] == 'random':
        chans = random_layout(n, rng)
    elif cfg['layout'] == 'ring':
        chans = ring_layout(n)
    else:
        raise ValueError(cfg['layout'])
    phi0 = 2 * math.pi * rng.next_f64()
    sensors, fallback, dists = [], 0, []
    for k in range(SENSORS_PER_AZ):
        phi = phi0 + 2 * math.pi * k / 3
        if cfg['pcd'] == 'meinrenken':
            while True:
                d = MEIN_MEAN + MEIN_SD * box_muller(rng)
                if not (MEIN_LO <= d <= MEIN_HI):
                    continue
                x, y = d * math.cos(phi), d * math.sin(phi)
                if nearest(chans, x, y) < MEIN_CLEAR:
                    continue
                break
            sensors.append((x, y))
            dists.append(d)
            continue
        pcd = PCD_FIXED if cfg['pcd'] == 'fixed' else PCD_RANGE[0] + (PCD_RANGE[1] - PCD_RANGE[0]) * rng.next_f64()
        x, y, fb = place_sensor(chans, phi, pcd)
        sensors.append((x, y))
        dists.append(pcd)
        fallback += fb
    z = box_muller(rng)
    return dict(n=n, channels=chans, sensors=sensors, z=z, fallback=fallback, distances=dists)


def l_control_geometry():
    """4 x 4 grid at 20 nm; sensor 15 nm in front of column 1 (order as exported by study L)."""
    chans = [(x * 1e-9, y * 1e-9) for x in (0, 20, 40, 60) for y in (-20, 0, 20, 40)]
    return dict(channels=chans, sensors=[(-15e-9, 0.0)], onset=AP_ONSET_S, fallback=0, n=[16])


def geometry(seed, arm):
    cfg = cfg_of(arm)
    if cfg['layout'] == 'L':
        return l_control_geometry()
    rng = SplitMix64(seed + GEOMETRY_SEED_OFFSET)
    z1 = one_zone(rng, cfg)
    chans, sensors = list(z1['channels']), list(z1['sensors'])
    fallback, ns = z1['fallback'], [z1['n']]
    if cfg['overlap'] is not None:
        z2 = one_zone(rng, cfg)
        d = cfg['overlap']
        chans += [(x + d, y) for x, y in z2['channels']]
        sensors += [(x + d, y) for x, y in z2['sensors']]
        fallback += z2['fallback']
        ns.append(z2['n'])
    onset = min(max(AP_ONSET_S + cfg['sigma'] * z1['z'], ONSET_CLIP[0]), ONSET_CLIP[1])
    return dict(channels=chans, sensors=sensors, onset=onset, fallback=fallback, n=ns)


# ---------------------------------------------------------------- population simulator
def ap_v(t, onset):
    rise, fall = vi.template_phases('cos')
    s = t - onset
    if s <= 0 or s >= rise + fall:
        return vi.REST_V
    if s <= rise:
        frac = 0.5 * (1 - math.cos(math.pi * s / rise))
    else:
        frac = 0.5 * (1 + math.cos(math.pi * (s - rise) / fall))
    return vi.REST_V + vi.AMP_V * frac


def terminal_for(cfg):
    p = dict(TERMINAL)
    p['buffers'] = list(TERMINAL['buffers']) + ([EGTA] if cfg['egta'] else [])
    if cfg['p_channel'] == 'sheng':
        p['p_channel'] = 0.15e-12 / (2 * F * p['ca_out'])
    sp = dict(LOU if cfg['sensor'] == 'lou' else KOCHUBEY)
    return p, sp


def simulate(geom, cfg, seed, end=END_S):
    """Returns dict(times, v, released[s][i], ca[s][i]) for every site of one zone (or zone pair)."""
    p, sp = terminal_for(cfg)
    dt = cfg['dt']
    steps = int(round(end / dt))
    onset = geom['onset']
    volts = [ap_v(i * dt, onset) for i in range(steps + 1)]
    chans, sensors = geom['channels'], geom['sensors']
    nsens, nch = len(sensors), len(chans)
    D = p['diffusion_m2_s']
    fpd = 4 * math.pi * D
    dist = [[math.hypot(sx - cx, sy - cy) for cx, cy in chans] for sx, sy in sensors]
    stochastic = cfg['stochastic']
    kon, koff, bb, ff, lp, ffull = sp['kon'], sp['koff'], sp['b'], sp['f'], sp['l_plus'], sp['fusion_full']
    up = [(5 - k) * kon for k in range(6)]
    dn = [k * koff * bb ** (k - 1) if k else 0.0 for k in range(6)]
    fu = [lp * ff ** k + (ffull if k == 5 else 0.0) for k in range(6)]
    bufs = p['buffers']
    co, T, pch, rest = p['ca_out'], p['temperature_k'], p['p_channel'], p['ca_rest']
    nb, vol, ext, fr, refill = p['bouton_channels'], p['volume_m3'], p['extrusion_s'], p['fixed_ratio'], p['refill_s']

    def weights(lam, m, open_idx):
        out = []
        for s in range(nsens):
            ds = dist[s]
            if open_idx is None:
                w = sum(math.exp(-r / lam) / (fpd * r) for r in ds) * (m * m)
            else:
                w = sum(math.exp(-ds[j] / lam) / (fpd * ds[j]) for j in open_idx)
            out.append(w)
        return out

    def sensor_values(x, v, open_idx):
        ca = x[1]
        i = ghk(pch, v, ca, co, T)
        per = max(-i / (2 * F), 0.0)
        rate = sum(b[1] * free(b, ca) for b in bufs)
        lam = math.sqrt(D / rate) if rate > 0 else math.inf
        return [ca + per * w for w in weights(lam, x[0], open_idx)], i

    def deriv(x, v, open_idx):
        a, b = gate_rates(v)
        m, ca = x[0], x[1]
        cs, i = sensor_values(x, v, open_idx)
        entry = -i / (2 * F) * nb * m * m
        extr = ext * (ca - rest) * vol
        ratio = 1 + fr + sum(ratio_of(bf, ca) for bf in bufs)
        d = [a * (1 - m) - b * m, (entry - extr) / (vol * ratio)] + [0.0] * (8 * nsens)
        for s in range(nsens):
            o = 2 + 8 * s
            c = cs[s]
            rel = 0.0
            for k in range(6):
                ok = x[o + k]
                u = up[k] * c * ok
                w = dn[k] * ok
                z = fu[k] * ok
                d[o + k] -= u + w + z
                if k < 5:
                    d[o + k + 1] += u
                if k:
                    d[o + k - 1] += w
                rel += z
            rf = x[o + 6] / refill
            d[o] += rf
            d[o + 6] = rel - rf
            d[o + 7] = rel
        return d

    a0, b0 = gate_rates(volts[0])
    m0 = a0 / (a0 + b0)
    x = [m0, rest] + [0.0] * (8 * nsens)
    channels, rng = None, None
    if stochastic:
        rng = SplitMix64(seed)
        c0p, c1p = (1.0 - m0) * (1.0 - m0), 2.0 * m0 * (1.0 - m0)
        channels = []
        for _ in range(nch):
            u = rng.next_f64()
            channels.append(0 if u < c0p else 1 if u < c0p + c1p else 2)
    open_of = (lambda: [j for j, c in enumerate(channels) if c == 2]) if stochastic else (lambda: None)
    opened = open_of()
    cs0, _ = sensor_values(x, volts[0], opened)
    for s in range(nsens):
        occ = [1.0]
        for i in range(5):
            occ.append(occ[-1] * (5 - i) * kon * cs0[s] / ((i + 1) * koff * bb ** i))
        tot = sum(occ)
        x[2 + 8 * s: 8 + 8 * s] = [o / tot for o in occ]
    released = [[0.0] for _ in range(nsens)]
    ca_tr = [[c] for c in cs0]
    for v0, v1 in zip(volts, volts[1:]):
        vm = 0.5 * (v0 + v1)
        if stochastic:
            ga, gb = gate_rates(vm)
            for j, c in enumerate(channels):
                upr, dnr = (2 * ga, 0.0) if c == 0 else (ga, gb) if c == 1 else (0.0, 2 * gb)
                if rng.next_f64() < -math.expm1(-(upr + dnr) * dt):
                    if c == 1:
                        channels[j] = 2 if rng.next_f64() * (upr + dnr) < upr else 0
                    else:
                        channels[j] = 1
            opened = open_of()
        k1 = deriv(x, v0, opened)
        k2 = deriv([a + dt / 2 * b for a, b in zip(x, k1)], vm, opened)
        k3 = deriv([a + dt / 2 * b for a, b in zip(x, k2)], vm, opened)
        k4 = deriv([a + dt * b for a, b in zip(x, k3)], v1, opened)
        x = [a + dt / 6 * (q1 + 2 * q2 + 2 * q3 + q4) for a, q1, q2, q3, q4 in zip(x, k1, k2, k3, k4)]
        cs, _ = sensor_values(x, v1, opened)
        for s in range(nsens):
            released[s].append(x[2 + 8 * s + 7])
            ca_tr[s].append(cs[s])
    return dict(times=[i * dt for i in range(steps + 1)], v=volts, released=released, ca=ca_tr, dt=dt)


def fallback_job(job):
    arm, seeds = job
    return arm, sum(geometry(seed, arm)['fallback'] for seed in seeds)


def check_fallbacks(fb_summary, seeds_of, problems, workers):
    """Fallback placements over every zone of every arm (the 9000-9009 geometry export may contain none)."""
    jobs = [(a, seeds_of[a][i:i + 100]) for a in ARMS if a != 'L_control' for i in range(0, len(seeds_of[a]), 100)]
    mine = {a: 0 for a in ARMS}
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for arm, n in ex.map(fallback_job, jobs):
            mine[arm] += n
    for a in ARMS:
        if fb_summary.get(a) != mine[a]:
            problems.append(f'summary.csv {a}: fallback_sensors {fb_summary.get(a)} != validator {mine[a]}')
    return mine


def sim_job(job):
    arm, seed = job
    cfg = cfg_of(arm)
    g = geometry(seed, arm)
    return arm, seed, g, simulate(g, cfg, seed if cfg['stochastic'] else None)


# ---------------------------------------------------------------- generic helpers
def read_csv(path):
    require(path.exists(), f'missing file: {path}')
    with open(path, newline='') as f:
        return list(csv.DictReader(f))


def half_width(times, ys, base):
    return vi.half_width(times, ys, base)


def pct(vals, q):
    vals = [v for v in vals if v is not None]
    if not vals:
        return None
    return float(np.percentile(np.array(vals), q))


def ci(vals):
    good = [v for v in vals if v is not None and math.isfinite(v)]
    if not good:
        return dict(lo=None, hi=None, n=0, missing=len(vals))
    lo, hi = np.percentile(np.array(good), [2.5, 97.5])
    return dict(lo=float(lo), hi=float(hi), n=len(good), missing=len(vals) - len(good))


def ci_microseconds(interval_s):
    """Convert report bounds only; internal time intervals remain in seconds."""
    return {key: (None if value is None else value * 1e6) if key in ('lo', 'hi') else value
            for key, value in interval_s.items()}


def ap_peak():
    return AP_ONSET_S + vi.template_phases('cos')[0]


def rate_descriptives(times, released, dt):
    rate = [(b - a) / dt for a, b in zip(released, released[1:])]
    t_end = times[1:]
    i = max(range(len(rate)), key=lambda k: rate[k])
    return dict(peak=rate[i], t_peak=t_end[i], delay=t_end[i] - ap_peak(), hw=half_width(t_end, rate, 0.0)), rate, t_end


# ---------------------------------------------------------------- equivalent Ca2+ (batched)
class SensorModel:
    """Deterministic sensor (no refill) for many Ca(t) at once; state rows o0..o5, released."""

    def __init__(self, sp, dt, steps, stride, base=CA_BASE):
        self.dt, self.steps, self.stride, self.base = dt, steps, stride, base
        up = [(5 - k) * sp['kon'] for k in range(6)]
        dn = [k * sp['koff'] * sp['b'] ** (k - 1) if k else 0.0 for k in range(6)]
        fu = [sp['l_plus'] * sp['f'] ** k + (sp['fusion_full'] if k == 5 else 0.0) for k in range(6)]
        a0, a1 = np.zeros((7, 7)), np.zeros((7, 7))
        for k in range(6):
            a0[k, k] -= dn[k] + fu[k]
            if k:
                a0[k - 1, k] += dn[k]
            a0[6, k] += fu[k]
            a1[k, k] -= up[k]
            if k < 5:
                a1[k + 1, k] += up[k]
        self.aa = np.vstack([a0, a1])
        hm = dt * (a0 + base * a1)
        h2 = hm @ hm
        h3 = h2 @ hm
        self.P = np.eye(7) + hm + h2 / 2 + h3 / 6 + h3 @ hm / 24
        x0 = np.array(vi.binding_equilibrium(sp, base) + [0.0])
        E = np.empty((steps + 1, 7))
        X = np.empty((steps + 1, 7))
        e = np.zeros(7)
        e[6] = 1.0
        xs = x0.copy()
        for k in range(steps + 1):
            E[k], X[k] = e, xs
            e = e @ self.P
            xs = self.P @ xs
        self.E, self.X = E, X
        self.tt = np.arange(2 * steps + 1) * (dt / 2)

    def cumulative(self, a, sr, sf, t0):
        dt, steps, base = self.dt, self.steps, self.base
        tt = self.tt[:, None]
        sig = np.where(tt < t0[None, :], sr[None, :], sf[None, :])
        c = base + a[None, :] * np.exp(-(tt - t0[None, :]) ** 2 / (2 * sig * sig))
        nb = np.nonzero((c != base).any(axis=1))[0]
        B = len(a)
        cum = np.empty((steps + 1, B))
        if len(nb) == 0:
            cum[:] = self.X[:, 6][:, None]
            return cum
        n0 = max(0, (int(nb[0]) - 1) // 2)
        n1 = min(steps, int(nb[-1]) // 2 + 1)
        cum[:n0 + 1] = self.X[:n0 + 1, 6][:, None]
        x = np.repeat(self.X[n0][:, None], B, axis=1)
        aa, h = self.aa, dt / 2
        for n in range(n0, n1):
            c0, cm, c1 = c[2 * n], c[2 * n + 1], c[2 * n + 2]
            y = aa @ x
            k1 = y[:7] + c0 * y[7:]
            y = aa @ (x + h * k1)
            k2 = y[:7] + cm * y[7:]
            y = aa @ (x + h * k2)
            k3 = y[:7] + cm * y[7:]
            y = aa @ (x + dt * k3)
            k4 = y[:7] + c1 * y[7:]
            x = x + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            cum[n + 1] = x[6]
        cum[n1:] = self.E[:steps + 1 - n1] @ x
        return cum

    def rates(self, a, sr, sf, t0):
        cum = self.cumulative(a, sr, sf, t0)[::self.stride]
        return (cum[1:] - cum[:-1]) / (self.stride * self.dt)


def unpack(x, two_sided):
    a = math.exp(x[0]) * 1e-3
    if two_sided:
        return a, math.exp(x[1]) * 1e-6, math.exp(x[2]) * 1e-6, x[3] * 1e-4
    s = math.exp(x[1]) * 1e-6 / FWHM_PER_SIGMA
    return a, s, s, x[2] * 1e-4


def make_cost(model, data, two_sided, t_end):
    """data: array (bins, columns). Returns f(points, cols) -> list of costs."""
    scale = 1.0 / np.maximum(np.abs(data).max(axis=0), 1e-300)

    def f(points, cols):
        out = [1e30] * len(points)
        ok, prm = [], []
        for i, x in enumerate(points):
            a, sr, sf, t0 = unpack(x, two_sided)
            bad = not (0 <= t0 <= t_end) or min(sr, sf) < 1e-7 or a > 10
            if two_sided and sr < SIGMA_RISE_MIN:
                bad = True
            if not bad:
                ok.append(i)
                prm.append((a, sr, sf, t0))
        if ok:
            arr = np.array(prm).T
            m = model.rates(*arr)
            cc = np.array([cols[i] for i in ok])
            res = (m - data[:, cc]) * scale[cc][None, :]
            costs = (res * res).sum(axis=0)
            for j, i in enumerate(ok):
                out[i] = float(costs[j])
        return out
    return f


def nm_lockstep(f, x0s, cols, steps, max_iter=1000, xtol=1e-7, ftol=1e-12):
    """Study-L Nelder-Mead run for many problems at once (one batched evaluation per phase)."""
    R, n = len(x0s), len(steps)
    pts = [[list(x0)] + [[x + (s if i == j else 0.0) for j, x in enumerate(x0)] for i, s in enumerate(steps)]
           for x0 in x0s]
    flat = [p for ps in pts for p in ps]
    fv = f(flat, [cols[r] for r in range(R) for _ in range(n + 1)])
    vals = [fv[r * (n + 1):(r + 1) * (n + 1)] for r in range(R)]
    done = [False] * R
    iters = [max_iter] * R
    for it in range(max_iter):
        active = []
        for r in range(R):
            if done[r]:
                continue
            order = sorted(range(n + 1), key=lambda i: vals[r][i])
            pts[r] = [pts[r][i] for i in order]
            vals[r] = [vals[r][i] for i in order]
            size = max(max(abs(p[j] - pts[r][0][j]) for j in range(n)) for p in pts[r][1:])
            best_cost = abs(vals[r][0])
            # The normalized residuals subtract two nearly equal signals.
            # At low SSE, their floating-point noise scales with sqrt(SSE).
            roundoff = 32 * math.ulp(1.0) * math.sqrt(best_cost)
            cost_tol = max(ftol * best_cost, roundoff)
            if size < xtol and abs(vals[r][-1] - vals[r][0]) <= cost_tol:
                done[r] = True
                iters[r] = it + 1
            else:
                active.append(r)
        if not active:
            break
        cen = {r: [sum(p[j] for p in pts[r][:-1]) / n for j in range(n)] for r in active}
        trial = lambda r, c: [cj + c * (cj - wj) for cj, wj in zip(cen[r], pts[r][-1])]
        xr = {r: trial(r, 1.0) for r in active}
        frs = f([xr[r] for r in active], [cols[r] for r in active])
        fr = dict(zip(active, frs))
        need, kind = [], {}
        for r in active:
            if fr[r] < vals[r][0]:
                kind[r] = ('e', trial(r, 2.0))
                need.append(r)
            elif fr[r] < vals[r][-2]:
                pts[r][-1], vals[r][-1] = xr[r], fr[r]
            else:
                kind[r] = ('c', trial(r, 0.5) if fr[r] < vals[r][-1] else trial(r, -0.5))
                need.append(r)
        fs = f([kind[r][1] for r in need], [cols[r] for r in need]) if need else []
        shrink = []
        for r, fx in zip(need, fs):
            k, xp = kind[r]
            if k == 'e':
                pts[r][-1], vals[r][-1] = (xp, fx) if fx < fr[r] else (xr[r], fr[r])
            elif fx < min(fr[r], vals[r][-1]):
                pts[r][-1], vals[r][-1] = xp, fx
            else:
                shrink.append(r)
        if shrink:
            sp_pts = []
            for r in shrink:
                for i in range(1, n + 1):
                    pts[r][i] = [b0 + 0.5 * (bi - b0) for b0, bi in zip(pts[r][0], pts[r][i])]
                    sp_pts.append(pts[r][i])
            sv = f(sp_pts, [cols[r_] for r_ in shrink for _ in range(n)])
            sv = [sv[i:i + n] for i in range(0, len(sv), n)]
            for r, v in zip(shrink, sv):
                vals[r][1:] = v
    out = []
    for r in range(R):
        b = min(range(n + 1), key=lambda i: vals[r][i])
        out.append((pts[r][b], vals[r][b], iters[r]))
    return out


def fit_problems(data, t_peaks, dt, stride, two_sided, sp=KOCHUBEY):
    """data: (bins, P) rates on bins of stride*dt ending at k*stride*dt. Three starts per problem."""
    steps = data.shape[0] * stride
    model = SensorModel(sp, dt, steps, stride)
    f = make_cost(model, data, two_sided, steps * dt)
    x0s, cols = [], []
    for col, tp in enumerate(t_peaks):
        if two_sided:
            starts = [(20.0, 300.0 / FWHM_PER_SIGMA, tp), (35.0, 320.0 / FWHM_PER_SIGMA, tp),
                      (10.0, 600.0 / FWHM_PER_SIGMA, tp)]
            for a, s, t in starts:
                x0s.append([math.log(a), math.log(s), math.log(s), t * 1e4])
                cols.append(col)
        else:
            for a, w, t in ((20.0, 300.0, tp), (35.0, 320.0, tp - 50e-6), (10.0, 600.0, tp + 50e-6)):
                x0s.append([math.log(a), math.log(w), t * 1e4])
                cols.append(col)
    steps_nm = [0.3, 0.3, 0.3, 0.5] if two_sided else [0.3, 0.3, 0.5]
    res = nm_lockstep(f, x0s, cols, steps_nm)
    scale = 1.0 / np.maximum(np.abs(data).max(axis=0), 1e-300)
    out = []
    for col in range(data.shape[1]):
        fits = []
        for k in range(3):
            x, cost, iters = res[3 * col + k]
            a, sr, sf, t0 = unpack(x, two_sided)
            d = data[:, col] * scale[col]
            sst = float(((d - d.mean()) ** 2).sum())
            fwhm = FWHM_TWO_SIDED * (sr + sf) if two_sided else FWHM_PER_SIGMA * sr
            fits.append(dict(A_uM=a * 1e3, FWHM_us=fwhm * 1e6, sigma_rise_us=sr * 1e6, sigma_fall_us=sf * 1e6,
                             t0_s=t0, sse_scaled=cost, r2=1 - cost / sst if sst > 0 else None, iterations=iters,
                             converged=iters < 1000, rise_at_bound=two_sided and sr < SIGMA_RISE_MIN * 1.001))
        best = min(fits, key=lambda q: q['sse_scaled'])
        out.append(dict(best=best, first_start=fits[0], fits=fits))
    return out


def fit_task(task):
    name, data, t_peaks, dt, stride, two_sided = task
    t = time.time()
    res = fit_problems(np.asarray(data), t_peaks, dt, stride, two_sided)
    return name, res, time.time() - t


# ---------------------------------------------------------------- loading
def load_arm(root, arm, seeds, sites_per):
    rows = read_csv(root / f'per_site_{arm}.csv')
    pv = {}
    for r in rows:
        pv.setdefault(int(r['seed']), {})[int(r['site'])] = float(r['pv'])
    require(sorted(pv) == list(seeds), f'per_site_{arm}.csv: seeds are not {seeds[0]}..{seeds[-1]}')
    bad = [s for s, d in pv.items() if sorted(d) != list(range(sites_per))]
    require(not bad, f'per_site_{arm}.csv: seed {bad[:1]} does not have sites 0..{sites_per - 1}')
    rate = read_csv(root / f'rate_{arm}.csv')
    for c in ('time_s', 'mean_released', 'mean_sensor_ca'):
        require(c in rate[0], f'rate_{arm}.csv: missing column {c}')
    rate = {c: [float(r[c]) for r in rate] for c in ('time_s', 'mean_released', 'mean_sensor_ca')}
    az = None
    path = root / f'az_released_{arm}.csv'
    require(path.exists() or arm == 'meanfield_full_half', f'missing file: {path}')
    if path.exists():
        with open(path, newline='') as f:
            rd = csv.reader(f)
            head = next(rd)
            require(head[:2] == ['seed', 'sites'] and len(head) == N_MARKS + 3,
                    f'az_released_{arm}.csv: header must be seed,sites,c0..c{N_MARKS}')
            az = {}
            for r in rd:
                az[int(r[0])] = (int(r[1]), [float(v) for v in r[2:]])
        require(sorted(az) == list(seeds), f'az_released_{arm}.csv: seeds')
    return dict(pv=pv, rate=rate, az=az)


def open_or_fail(root, name):
    p = root / name
    require(p.exists(), f'missing file: {p}')
    return p


# ---------------------------------------------------------------- checks against own simulation
def check_geometry(root, problems):
    worst, counts = {}, {}
    for arm in GEOM_ARMS:
        rows = read_csv(root / f'geometry_{arm}.csv')
        got = {}
        for r in rows:
            got.setdefault(int(r['seed']), {}).setdefault(r['kind'], {})[int(r['index'])] = (float(r['x_m']), float(r['y_m']))
        err, fb = 0.0, 0
        for seed in GEOM_SEEDS:
            g = geometry(seed, arm)
            fb += g['fallback']
            mine = dict(channel=dict(enumerate(g['channels'])), sensor=dict(enumerate(g['sensors'])))
            have = got.get(seed, {})
            for kind in ('channel', 'sensor'):
                h = have.get(kind, {})
                if sorted(h) != sorted(mine[kind]):
                    problems.append(f'geometry_{arm} s{seed}: {kind} count {len(h)} != {len(mine[kind])}')
                    err = math.inf
                    continue
                for i, (x, y) in mine[kind].items():
                    err = max(err, abs(h[i][0] - x), abs(h[i][1] - y))
            on = have.get('onset', {}).get(0)
            if on is None or abs(on[0] - g['onset']) > 1e-12:
                problems.append(f'geometry_{arm} s{seed}: onset {on} != {g["onset"]}')
        worst[arm] = err
        counts[arm] = fb
        if not err <= GEOM_TOL:
            problems.append(f'geometry_{arm}: max position error {err:.3e} m > 1e-9 m')
    return worst, counts


def rel_err_series(got, ref):
    floor = max(1e-3 * max(abs(v) for v in ref), 1e-300)
    return max(abs(a - b) / max(abs(b), floor) for a, b in zip(got, ref))


def cross_check_sims(root, data, problems, workers):
    jobs = [('meanfield_full', s) for s in GEOM_SEEDS] + [('full', s) for s in TRACE_SEEDS]
    with ProcessPoolExecutor(max_workers=workers) as ex:
        results = list(ex.map(sim_job, jobs))
    mf, tr, mf_ca = {}, {}, {}
    site_ca = {}
    p = open_or_fail(root, 'meanfield_site_ca.csv')
    for r in read_csv(p):
        site_ca[(int(r['seed']), int(r['site']))] = (float(r['ca_peak_mol_m3']), float(r['ca_hw_s']))
    for arm, seed, g, sim in results:
        pvs = data[arm]['pv'][seed]
        if arm == 'meanfield_full':
            for s, rel in enumerate(sim['released']):
                e = abs(pvs[s] - rel[-1]) / max(abs(rel[-1]), 1e-300)
                mf[f's{seed}_site{s}'] = e
                if e > CROSS_TOL:
                    problems.append(f'meanfield_full s{seed} site {s}: Pv {pvs[s]} vs {rel[-1]} ({e:.2e})')
                peak = max(sim['ca'][s])
                hw = half_width(sim['times'], sim['ca'][s], sim['ca'][s][0])
                have = site_ca.get((seed, s))
                if have is None or abs(have[0] - peak) > CROSS_TOL * peak or hw is None or abs(have[1] - hw) > 2 * sim['dt']:
                    problems.append(f'meanfield_site_ca s{seed} site {s}: {have} vs ({peak}, {hw})')
                mf_ca[f's{seed}_site{s}'] = dict(peak_rel=None if have is None else abs(have[0] - peak) / peak,
                                                 hw_diff_s=None if have is None or hw is None else abs(have[1] - hw))
        else:
            for s, rel in enumerate(sim['released']):
                rows = read_csv(open_or_fail(root, f'trace_full_s{seed}_site{s}.csv'))
                require(len(rows) == len(rel), f'trace_full_s{seed}_site{s}: {len(rows)} rows != {len(rel)}')
                col = lambda c: [float(r[c]) for r in rows]
                e_pv = abs(pvs[s] - rel[-1]) / max(abs(rel[-1]), 1e-300)
                e_tr = abs(col('released')[-1] - rel[-1]) / max(abs(rel[-1]), 1e-300)
                e_ca = rel_err_series(col('ca_sensor'), sim['ca'][s])
                e_rel = rel_err_series(col('released'), rel)
                e_v = max(abs(a - b) for a, b in zip(col('v'), sim['v']))
                e_t = max(abs(a - b) for a, b in zip(col('time_s'), sim['times']))
                tr[f's{seed}_site{s}'] = dict(pv_rel=e_pv, trace_pv_rel=e_tr, ca_sensor_rel=e_ca, released_rel=e_rel,
                                              v_abs=e_v, pv=rel[-1])
                if max(e_pv, e_tr, e_ca, e_rel) > CROSS_TOL or e_v > 1e-9 or e_t > 1e-12:
                    problems.append(f'trace_full_s{seed}_site{s}: pv {e_pv:.2e} ca {e_ca:.2e} released {e_rel:.2e} '
                                    f'v {e_v:.2e}')
    return dict(meanfield_pv_rel=mf, meanfield_site_ca=mf_ca, traces=tr,
                max_rel=max(list(mf.values()) + [max(v['pv_rel'], v['ca_sensor_rel'], v['released_rel'])
                                                  for v in tr.values()]))


# ---------------------------------------------------------------- analysis of one arm
def bootstrap_lists(n_main, n_l, count):
    rng = random.Random(BOOT_SEED)
    main = [[rng.randrange(n_main) for _ in range(n_main)] for _ in range(count)]
    lctl = [[rng.randrange(n_l) for _ in range(n_l)] for _ in range(count)]
    return main, lctl


def counts_of(lists, n):
    return np.array([np.bincount(np.array(ix), minlength=n) for ix in lists], dtype=float)


def analyse_arm(arm, d, seeds, dt, counts):
    flat = [v for s in seeds for v in d['pv'][s].values()]
    arr = np.array(flat)
    q = np.percentile(arr, [5, 25, 50, 75, 95])
    pv = dict(mean=float(arr.mean()), q05=float(q[0]), q25=float(q[1]), median=float(q[2]), q75=float(q[3]),
              q95=float(q[4]), max=float(arr.max()), cv=float(arr.std(ddof=1) / arr.mean()) if len(arr) > 1 else None,
              sites=len(arr), azs=len(seeds))
    rt = d['rate']
    require(all(abs(t - i * dt) < 1e-12 for i, t in enumerate(rt['time_s'])) and abs(rt['time_s'][-1] - END_S) < 1e-12,
             f'rate_{arm}.csv: time grid is not 0..6 ms at dt {dt}')
    rd, rate, t_end = rate_descriptives(rt['time_s'], rt['mean_released'], dt)
    ca = rt['mean_sensor_ca']
    sens = dict(peak=max(ca), hw=half_width(rt['time_s'], ca, ca[0]))
    checks = dict(final_released_vs_pv_mean=abs(rt['mean_released'][-1] - pv['mean']) / max(pv['mean'], 1e-300))
    out = dict(pv=pv, rate=rd, sensor_ca=sens, checks=checks, rate_series=rate, t_end=t_end)
    if d['az'] is None:
        return out
    S = np.array([d['az'][s][0] for s in seeds], dtype=float)
    Rm = np.array([d['az'][s][1] for s in seeds])
    P = np.array([sum(d['pv'][s].values()) for s in seeds])
    checks['az_sites'] = bool(all(d['az'][s][0] == len(d['pv'][s]) for s in seeds))
    checks['az_final_vs_pv'] = float(np.max(np.abs(Rm[:, -1] - P) / np.maximum(np.abs(P), 1e-12)))
    stride = int(round(MARK_STRIDE_S / dt))
    mean_marks = Rm.sum(axis=0) / S.sum()
    ref = np.array(rt['mean_released'][::stride])
    checks['az_marks_vs_rate_file'] = float(np.max(np.abs(mean_marks - ref)) / max(abs(ref[-1]), 1e-300))
    tb = np.arange(1, N_MARKS + 1) * MARK_STRIDE_S
    binned = np.diff(mean_marks) / MARK_STRIDE_S
    ib = int(np.argmax(binned))
    out['binned'] = dict(rate=binned, t_end=tb, hw=half_width(list(tb), list(binned), 0.0), t_peak=float(tb[ib]))
    pv_b = (counts @ P) / (counts @ S)
    curves = (counts @ Rm) / (counts @ S)[:, None]
    rates_b = np.diff(curves, axis=1) / MARK_STRIDE_S
    hw_b = [half_width(list(tb), list(r), 0.0) for r in rates_b]
    out['boot'] = dict(pv=list(map(float, pv_b)), hw=hw_b, rates=rates_b,
                       t_peaks=[float(tb[int(np.argmax(r))]) for r in rates_b])
    return out


def window_status(value, supported, same=None):
    if supported[0] <= value <= supported[1]:
        return 'supported'
    if same is not None and same[0] <= value <= same[1]:
        return 'same_order'
    return 'not_supported'


def crosses(c, bounds):
    if c is None or c.get('lo') is None:
        return False
    return any(c['lo'] < b < c['hi'] for b in bounds)


def label(status, frontera, valid):
    if not valid:
        return 'unverified'
    return status + (' frontera' if frontera else '')


# ---------------------------------------------------------------- summary.csv
SUMMARY_COLS = ['arm', 'dt_s', 'azs', 'sites', 'pv_mean', 'pv_q05', 'pv_q25', 'pv_median', 'pv_q75', 'pv_q95',
                'pv_max', 'pv_cv', 'rate_peak_per_s', 'rate_hw_s', 'rate_peak_delay_s', 'sensor_ca_peak_mol_m3',
                'sensor_ca_hw_s', 'fallback_sensors']


def check_summary(root, res, data, seeds_of, problems):
    rows = read_csv(root / 'summary.csv')
    missing = [c for c in SUMMARY_COLS if c not in rows[0]]
    require(not missing, f'summary.csv: missing columns {missing}')
    by = {r['arm']: r for r in rows}
    require(set(by) == set(ARMS), f'summary.csv arms {sorted(by)} != registered {sorted(ARMS)}')
    rel = lambda a, b: abs(a - b) / max(abs(b), 1e-300)
    for arm, a in res.items():
        r = {k: float(v) for k, v in by[arm].items() if k != 'arm' and v not in ('', 'nan', 'NaN')}
        dt = cfg_of(arm)['dt']
        pv = a['pv']
        flat = sorted(v for s in seeds_of[arm] for v in data[arm]['pv'][s].values())
        checks = [('dt_s', abs(r.get('dt_s', -1) - dt) < 1e-15), ('azs', r.get('azs') == pv['azs']),
                  ('sites', r.get('sites') == pv['sites']), ('pv_mean', rel(r['pv_mean'], pv['mean']) <= 1e-9),
                  ('pv_max', rel(r['pv_max'], pv['max']) <= 1e-12),
                  ('pv_cv', pv['cv'] is None or rel(r['pv_cv'], pv['cv']) <= 1e-3),
                  ('rate_peak_per_s', rel(r['rate_peak_per_s'], a['rate']['peak']) <= 1e-6),
                  ('rate_hw_s', a['rate']['hw'] is not None and abs(r['rate_hw_s'] - a['rate']['hw']) <= 0.5e-6),
                  ('rate_peak_delay_s', abs(r['rate_peak_delay_s'] - a['rate']['delay']) <= 1.01 * dt),
                  ('sensor_ca_peak_mol_m3', rel(r['sensor_ca_peak_mol_m3'], a['sensor_ca']['peak']) <= 1e-9),
                  ('sensor_ca_hw_s', a['sensor_ca']['hw'] is not None and abs(r['sensor_ca_hw_s'] - a['sensor_ca']['hw']) <= 2 * dt)]
        n = len(flat)
        for qq, k in ((0.05, 'pv_q05'), (0.25, 'pv_q25'), (0.5, 'pv_median'), (0.75, 'pv_q75'), (0.95, 'pv_q95')):
            pos = qq * (n - 1)
            lo, hi = flat[max(0, math.floor(pos) - 1)], flat[min(n - 1, math.ceil(pos) + 1)]
            checks.append((k, lo - 1e-15 <= r[k] <= hi + 1e-15))
        for k, ok in checks:
            if not ok:
                problems.append(f'summary.csv {arm}: {k} = {by[arm].get(k)} disagrees with the recomputation')
    return {a: float(by[a]['fallback_sensors']) for a in by}


def equivalent_fit_tasks(res, fit_boot):
    """Fit the registered primary arms and every endpoint of an attribution pair.

    The per-arm bootstrap rows already share the registered resampling indices;
    keep their order so later differences retain the paired covariance.
    """
    full_res = np.array([res[a]['rate_series'] for a in POINT_FIT_ARMS]).T
    tp = [res[a]['rate']['t_peak'] for a in POINT_FIT_ARMS]
    sym = np.array([res[a]['rate_series'] for a in FIT_ARMS]).T
    tasks = [('two_sided_point', full_res, tp, 1e-6, 1, True),
             ('symmetric_point', sym, [res[a]['rate']['t_peak'] for a in FIT_ARMS], 1e-6, 1, False)]
    stride = int(round(MARK_STRIDE_S / 1e-6))
    for a in POINT_FIT_ARMS:
        b = res[a]
        cols = [b['binned']['rate']] + [b['boot']['rates'][i] for i in range(fit_boot)]
        tps = [b['binned']['t_peak']] + b['boot']['t_peaks'][:fit_boot]
        tasks.append((f'boot_{a}', np.array(cols).T, tps, 1e-6, stride, True))
    return tasks


def equivalent_fit_results(fits):
    eq = {a: dict(two_sided=fits['two_sided_point'][i]) for i, a in enumerate(POINT_FIT_ARMS)}
    for i, a in enumerate(FIT_ARMS):
        eq[a]['symmetric'] = fits['symmetric_point'][i]
    for a in POINT_FIT_ARMS:
        bt = fits[f'boot_{a}']
        eq[a]['two_sided_binned'] = bt[0]['best']
        eq[a]['boot_A_uM'] = [r['best']['A_uM'] for r in bt[1:]]
        eq[a]['boot_FWHM_us'] = [r['best']['FWHM_us'] for r in bt[1:]]
        eq[a]['ci_A_uM'] = ci(eq[a]['boot_A_uM'])
        eq[a]['ci_FWHM_us'] = ci(eq[a]['boot_FWHM_us'])
        eq[a]['boot_not_converged'] = sum(not r['best']['converged'] for r in bt[1:])
    return eq


# ---------------------------------------------------------------- main validation
def validate(root, n_az=AZ_COUNT, n_l=L_COUNT, l_reference=L_PV_REFERENCE, boot=BOOT, fit_boot=FIT_BOOT,
             workers=None):
    t_start = time.time()
    root = Path(root)
    require(root.is_dir(), f'not a directory: {root}')
    workers = workers or max(1, min(12, (os.cpu_count() or 2) - 1))
    timings = {}
    seeds_of = {a: list(range(L_FIRST, L_FIRST + n_l)) if a == 'L_control' else list(range(AZ_FIRST, AZ_FIRST + n_az))
                for a in ARMS}
    sites_of = {a: 1 if a == 'L_control' else 6 if cfg_of(a)['overlap'] else 3 for a in ARMS}
    # fail early and clearly if anything is missing
    needed = [f'{k}_{a}.csv' for a in ARMS for k in ('per_site', 'rate')] + \
             [f'az_released_{a}.csv' for a in MAIN_ARMS] + [f'geometry_{a}.csv' for a in GEOM_ARMS] + \
             [f'trace_full_s{s}_site{k}.csv' for s in TRACE_SEEDS for k in range(3)] + \
             ['meanfield_site_ca.csv', 'summary.csv']
    missing = [n for n in needed if not (root / n).exists()]
    require(not missing, f'missing files in {root}: {missing}')
    data = {a: load_arm(root, a, seeds_of[a], sites_of[a]) for a in ARMS}
    timings['load_s'] = time.time() - t_start
    problems = []

    t = time.time()
    geom_err, fb_counts = check_geometry(root, problems)
    timings['geometry_s'] = time.time() - t
    t = time.time()
    sim = cross_check_sims(root, data, problems, workers)
    timings['resimulation_s'] = time.time() - t

    t = time.time()
    main_lists, l_lists = bootstrap_lists(n_az, n_l, boot)
    cm, cl = counts_of(main_lists, n_az), counts_of(l_lists, n_l)
    res = {a: analyse_arm(a, data[a], seeds_of[a], cfg_of(a)['dt'], cl if a == 'L_control' else cm) for a in ARMS}
    for a, r in res.items():
        c = r['checks']
        if c['final_released_vs_pv_mean'] > 1e-9:
            problems.append(f'rate_{a}.csv: final mean_released differs from the per-site mean')
        if 'az_final_vs_pv' in c and (c['az_final_vs_pv'] > 1e-8 or c['az_marks_vs_rate_file'] > 1e-8 or not c['az_sites']):
            problems.append(f'az_released_{a}.csv: inconsistent with per_site/rate files {c}')
    timings['bootstrap_s'] = time.time() - t
    fb_summary = check_summary(root, res, data, seeds_of, problems)
    t = time.time()
    fb_all = check_fallbacks(fb_summary, seeds_of, problems, workers)
    timings['fallback_count_s'] = time.time() - t

    # equivalent Ca2+ fits (parallel)
    t = time.time()
    tasks = equivalent_fit_tasks(res, fit_boot)
    fits = {}
    with ProcessPoolExecutor(max_workers=min(workers, len(tasks))) as ex:
        for name, out, secs in ex.map(fit_task, tasks):
            fits[name] = out
            timings[f'fit_{name}_s'] = secs
    timings['fits_wall_s'] = time.time() - t
    eq = equivalent_fit_results(fits)

    # per-arm report
    arms_out = {}
    for a, r in res.items():
        o = dict(pv=r['pv'], rate=r['rate'], sensor_ca=r['sensor_ca'], checks=r['checks'])
        if 'boot' in r:
            pv_ci = ci(r['boot']['pv'])
            hw_ci = ci(r['boot']['hw'])
            o['bootstrap'] = dict(pv_mean_ci=pv_ci, rate_hw_ci_binned=hw_ci, rate_hw_binned_point=r['binned']['hw'],
                                  pv_ci_half_width=(pv_ci['hi'] - pv_ci['lo']) / 2,
                                  pv_ci_half_width_over_mean=(pv_ci['hi'] - pv_ci['lo']) / 2 / r['pv']['mean'],
                                  rate_hw_ci_half_width=None if hw_ci['lo'] is None else (hw_ci['hi'] - hw_ci['lo']) / 2)
        arms_out[a] = o
    site_rows = read_csv(root / 'meanfield_site_ca.csv')
    pk = np.array([float(x['ca_peak_mol_m3']) for x in site_rows])
    hw = np.array([float(x['ca_hw_s']) for x in site_rows])
    arms_out['meanfield_full']['per_site_sensor_ca'] = dict(
        n=len(pk), peak_quantiles_mol_m3=dict(zip(('q05', 'q25', 'q50', 'q75', 'q95'), map(float, np.percentile(pk, [5, 25, 50, 75, 95])))),
        hw_quantiles_s=dict(zip(('q05', 'q25', 'q50', 'q75', 'q95'), map(float, np.percentile(hw, [5, 25, 50, 75, 95])))))

    # attribution
    attribution = []
    for x, y, paired in ATTRIBUTION:
        rx, ry = res[x], res[y]
        d = dict(arm=x, reference=y, paired=paired,
                 pv_mean_diff=rx['pv']['mean'] - ry['pv']['mean'],
                 rate_hw_diff_s=None if rx['rate']['hw'] is None or ry['rate']['hw'] is None else rx['rate']['hw'] - ry['rate']['hw'])
        d['pv_mean_diff_ci'] = ci([p - q for p, q in zip(rx['boot']['pv'], ry['boot']['pv'])])
        d['rate_hw_diff_ci_binned'] = ci([None if p is None or q is None else p - q
                                          for p, q in zip(rx['boot']['hw'], ry['boot']['hw'])])
        fx, fy = eq.get(x, {}).get('two_sided'), eq.get(y, {}).get('two_sided')
        d['fwhm_eq_diff_us'] = None if not fx or not fy else fx['best']['FWHM_us'] - fy['best']['FWHM_us']
        if 'boot_FWHM_us' in eq.get(x, {}) and 'boot_FWHM_us' in eq.get(y, {}):
            d['fwhm_eq_diff_ci_us'] = ci([p - q for p, q in zip(eq[x]['boot_FWHM_us'], eq[y]['boot_FWHM_us'])])
        else:
            d['fwhm_eq_diff_ci_us'] = None
        attribution.append(d)

    # validity
    l_pv = res['L_control']['pv']['mean']
    l_err = None if l_reference is None else abs(l_pv - l_reference) / l_reference
    l_ok = True if l_reference is None else l_err <= 1e-9
    pv_full_mf, pv_half_mf = res['meanfield_full']['pv']['mean'], res['meanfield_full_half']['pv']['mean']
    half_change = abs(pv_full_mf - pv_half_mf) / pv_half_mf
    half_ok = half_change <= 0.01
    verified = not problems
    valid = verified and l_ok and half_ok

    # decisions on `full`
    f = arms_out['full']
    hw_full = res['full']['rate']['hw']
    m1s = window_status(hw_full, M1_SUPPORTED, M1_SAME) if hw_full is not None else 'not_supported'
    m1f = crosses(f['bootstrap']['rate_hw_ci_binned'], M1_SUPPORTED + M1_SAME)
    fit_full = eq['full']['two_sided']['best']
    m2s = 'supported' if (M2_A_UM[0] <= fit_full['A_uM'] <= M2_A_UM[1] and M2_FWHM_US[0] <= fit_full['FWHM_us'] <= M2_FWHM_US[1]) else 'not_supported'
    m2f = crosses(eq['full']['ci_A_uM'], M2_A_UM) or crosses(eq['full']['ci_FWHM_us'], M2_FWHM_US)
    pvm = res['full']['pv']['mean']
    m3s = window_status(pvm, M3_SUPPORTED, M3_SAME)
    m3f = crosses(f['bootstrap']['pv_mean_ci'], M3_SUPPORTED + M3_SAME)
    decisions = dict(
        M1=dict(rate_hw_us=None if hw_full is None else hw_full * 1e6, ci_us_binned=ci_microseconds(f['bootstrap']['rate_hw_ci_binned']),
                rule_status=m1s, frontera=m1f, status=label(m1s, m1f, valid)),
        M2=dict(A_uM=fit_full['A_uM'], FWHM_us=fit_full['FWHM_us'], sigma_rise_us=fit_full['sigma_rise_us'],
                sigma_fall_us=fit_full['sigma_fall_us'], rise_at_bound=fit_full['rise_at_bound'], r2=fit_full['r2'],
                ci_A_uM=eq['full']['ci_A_uM'], ci_FWHM_us=eq['full']['ci_FWHM_us'], rule_status=m2s, frontera=m2f,
                status=label(m2s, m2f, valid)),
        M3=dict(pv_mean=pvm, ci=f['bootstrap']['pv_mean_ci'], rule_status=m3s, frontera=m3f, status=label(m3s, m3f, valid)))
    limitation = f['bootstrap']['pv_ci_half_width_over_mean'] > 0.10
    predictions = dict(
        M1_same_order_180_240=m1s == 'same_order' and hw_full is not None and 180e-6 <= hw_full <= 240e-6,
        M2_not_supported_FWHM_100_170_A_35_60=m2s == 'not_supported' and 100 <= fit_full['FWHM_us'] <= 170 and 35 <= fit_full['A_uM'] <= 60,
        M3_pv_0p03_0p07=0.03 <= pvm <= 0.07, cv_above_1=(res['full']['pv']['cv'] or 0) > 1,
        meanfield_below_full=res['meanfield_full']['pv']['mean'] < pvm,
        overlap780_below_1pct=abs(res['overlap780']['pv']['mean'] / pvm - 1) < 0.01,
        overlap200_below_5pct=abs(res['overlap200']['pv']['mean'] / pvm - 1) < 0.05,
        jitter100_widens_50_100us=(res['jitter100']['rate']['hw'] is not None and hw_full is not None
                                   and 50e-6 <= res['jitter100']['rate']['hw'] - hw_full <= 100e-6),
        meinrenken_pv_below_0p02=res['meinrenken']['pv']['mean'] < 0.02)
    eq_out = {}
    for a, e in eq.items():
        eq_out[a] = {k: v for k, v in e.items() if k not in ('boot_A_uM', 'boot_FWHM_us')}
    report = dict(
        scope='conditional model verification against experimental references; not biological validation',
        registration=REGISTRATION, n_az=n_az, n_l_control=n_l, bootstrap=dict(resamples=boot, fit_resamples=fit_boot, seed=BOOT_SEED),
        decisions=decisions, convergence_limitation_pv_ci_over_10pct=limitation,
        validity=dict(L_control_pv=l_pv, L_reference=l_reference, L_rel_error=l_err, L_ok=l_ok,
                      meanfield_half_step_change=half_change, half_step_ok=half_ok, geometry_max_error_m=geom_err,
                      resimulation=sim, problems=problems, verified=verified, valid=valid),
        fallback_sensors=dict(validator_seeds_9000_9009=fb_counts, validator_all_seeds=fb_all, summary_csv=fb_summary),
        arms=arms_out, equivalent_ca=eq_out, attribution=attribution, predictions_met=predictions,
        AMBIGUITIES=AMBIGUITIES)
    timings['total_s'] = time.time() - t_start
    report['timings'] = timings
    (root / 'analysis.json').write_text(json.dumps(report, indent=2, allow_nan=False, default=_json_default) + '\n',
                                        encoding='utf-8')
    print('GEOMETRY max error (m):', geom_err, 'fallback sensors (seeds 9000-9009):', fb_counts)
    print('RESIMULATION max rel error:', sim['max_rel'])
    print(f'L_control Pv={l_pv!r} ref={l_reference} rel={l_err}')
    print(f'meanfield half-step change: {half_change:.3e}')
    for pmsg in problems:
        print('PROBLEM:', pmsg)
    for k, v in decisions.items():
        print(k, {kk: vv for kk, vv in v.items() if not isinstance(vv, dict)})
    print('timings:', {k: round(v, 1) for k, v in timings.items()})
    return report


def _json_default(o):
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, np.bool_):
        return bool(o)
    raise TypeError(type(o))


# ---------------------------------------------------------------- self-test: synthetic Rust-like output
def fmt(v):
    return repr(float(v))


def write_synthetic(root, n_az, workers):
    root = Path(root)
    root.mkdir(parents=True, exist_ok=True)
    jobs = [(a, s) for a in ARMS for s in (range(L_FIRST, L_FIRST + n_az) if a == 'L_control'
                                          else range(AZ_FIRST, AZ_FIRST + n_az))]
    agg = {}
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for arm, seed, g, sim in ex.map(sim_job, jobs, chunksize=2):
            agg.setdefault(arm, []).append((seed, g, sim))
    analysis_rows = []
    for arm, runs in agg.items():
        runs.sort(key=lambda r: r[0])
        dt = cfg_of(arm)['dt']
        with open(root / f'per_site_{arm}.csv', 'w', newline='') as f:
            w = csv.writer(f)
            w.writerow(['seed', 'site', 'pv'])
            for seed, g, sim in runs:
                for s, rel in enumerate(sim['released']):
                    w.writerow([seed, s, fmt(rel[-1])])
        steps = len(runs[0][2]['times'])
        tot_sites = sum(len(sim['released']) for _, _, sim in runs)
        rel_sum = [math.fsum(sim['released'][s][i] for _, _, sim in runs for s in range(len(sim['released'])))
                   / tot_sites for i in range(steps)]
        ca_sum = [math.fsum(sim['ca'][s][i] for _, _, sim in runs for s in range(len(sim['ca']))) / tot_sites
                  for i in range(steps)]
        times = runs[0][2]['times']
        with open(root / f'rate_{arm}.csv', 'w', newline='') as f:
            w = csv.writer(f)
            w.writerow(['time_s', 'mean_released', 'mean_sensor_ca'])
            for t, a, c in zip(times, rel_sum, ca_sum):
                w.writerow([fmt(t), fmt(a), fmt(c)])
        stride = int(round(MARK_STRIDE_S / dt))
        with open(root / f'az_released_{arm}.csv', 'w', newline='') as f:
            w = csv.writer(f)
            w.writerow(['seed', 'sites'] + [f'c{k}' for k in range(N_MARKS + 1)])
            for seed, g, sim in runs:
                w.writerow([seed, len(sim['released'])] +
                           [fmt(math.fsum(r[k * stride] for r in sim['released'])) for k in range(N_MARKS + 1)])
        if arm == 'full':
            for seed, g, sim in runs:
                if seed in TRACE_SEEDS:
                    for s in range(len(sim['released'])):
                        with open(root / f'trace_full_s{seed}_site{s}.csv', 'w', newline='') as f:
                            w = csv.writer(f)
                            w.writerow(['time_s', 'v', 'ca_sensor', 'released'])
                            for i in range(steps):
                                w.writerow([fmt(sim['times'][i]), fmt(sim['v'][i]), fmt(sim['ca'][s][i]),
                                            fmt(sim['released'][s][i])])
        if arm == 'meanfield_full':
            with open(root / 'meanfield_site_ca.csv', 'w', newline='') as f:
                w = csv.writer(f)
                w.writerow(['seed', 'site', 'ca_peak_mol_m3', 'ca_hw_s'])
                for seed, g, sim in runs:
                    for s, ca in enumerate(sim['ca']):
                        w.writerow([seed, s, fmt(max(ca)), fmt(half_width(sim['times'], ca, ca[0]))])
        if arm in GEOM_ARMS:
            with open(root / f'geometry_{arm}.csv', 'w', newline='') as f:
                w = csv.writer(f)
                w.writerow(['seed', 'kind', 'index', 'x_m', 'y_m'])
                for seed, g, sim in runs:
                    if seed not in GEOM_SEEDS:
                        continue
                    for i, (x, y) in enumerate(g['channels']):
                        w.writerow([seed, 'channel', i, fmt(x), fmt(y)])
                    for i, (x, y) in enumerate(g['sensors']):
                        w.writerow([seed, 'sensor', i, fmt(x), fmt(y)])
                    w.writerow([seed, 'onset', 0, fmt(g['onset']), '0.0'])
        flat = np.array([rel[-1] for _, _, sim in runs for rel in sim['released']])
        q = np.percentile(flat, [5, 25, 50, 75, 95])
        rd, _, _ = rate_descriptives(times, rel_sum, dt)
        analysis_rows.append([arm, fmt(dt), len(runs), len(flat), fmt(flat.mean()), *map(fmt, q), fmt(flat.max()),
                              fmt(flat.std(ddof=1) / flat.mean()), fmt(rd['peak']), fmt(rd['hw']), fmt(rd['delay']),
                              fmt(max(ca_sum)), fmt(half_width(times, ca_sum, ca_sum[0])),
                              sum(g['fallback'] for _, g, _ in runs)])
    with open(root / 'summary.csv', 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(SUMMARY_COLS)
        w.writerows(analysis_rows)


def l_reference_for(n):
    path = HERE.parent / 'output' / 'imposed_ap' / 'per_seed.csv'
    if not path.exists():
        return None
    vals = {int(r['seed']): float(r['pv']) for r in read_csv(path) if r['arm'] == 'cos_kochubey'}
    seeds = range(L_FIRST, L_FIRST + n)
    if not all(s in vals for s in seeds):
        return None
    return math.fsum(vals[s] for s in seeds) / n


def main(argv):
    args = list(argv[1:])
    opts = {}
    for key in ('--seeds', '--fit-boot', '--boot', '--workers'):
        if key in args:
            i = args.index(key)
            opts[key] = int(args[i + 1])
            del args[i:i + 2]
    try:
        if args and args[0] == '--self-test':
            require(len(args) == 2, 'usage: --self-test <dir>')
            n = opts.get('--seeds', 20)
            workers = opts.get('--workers', max(1, min(12, (os.cpu_count() or 2) - 1)))
            t = time.time()
            write_synthetic(args[1], n, workers)
            print(f'synthetic files written in {time.time() - t:.1f} s')
            ref = l_reference_for(n)
            print('L reference for the self-test (study-L mean of the same seeds):', ref)
            report = validate(args[1], n_az=n, n_l=n, l_reference=ref, boot=opts.get('--boot', BOOT),
                              fit_boot=opts.get('--fit-boot', 10), workers=workers)
        else:
            require(len(args) == 1, 'usage: validate_spatial_release.py <dir> | --self-test <dir>')
            report = validate(args[0], boot=opts.get('--boot', BOOT), fit_boot=opts.get('--fit-boot', FIT_BOOT),
                              workers=opts.get('--workers'))
    except (ValueError, OSError, KeyError) as e:
        print('VALIDATION FAILED:', e)
        return 1
    return 0 if report['validity']['verified'] else 1


if __name__ == '__main__':
    sys.exit(main(sys.argv))
