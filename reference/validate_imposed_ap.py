"""Independent validator for the v0.28 imposed-AP release study (study L).

Registration: docs/science-superpowers/preregistrations/v0.28-imposed-ap-release.md
- recomputes the registered AP templates and checks every exported voltage;
- re-integrates all mean-field arms and the cos_kochubey seeds 6000-6002 with
  reference/validate_stochastic.py (SplitMix64 + C0-C1-O chain + five-site sensor,
  extended with fusion from the fully bound state);
- checks summary.csv against per_seed.csv and the mean release traces;
- fits the Gaussian equivalent local Ca2+ (Kochubey 2009 method) with its own
  Nelder-Mead and applies the L1, L2 and validity rules exactly as registered.
Exit code 0 when the cross-check agrees (whatever the scientific outcome), 1 otherwise.
"""
import csv
import json
import math
import statistics
import sys
from pathlib import Path

import validate_stochastic as vs
from validate_release import buffers_of, ghk

# Registered AP template (Taschenberger & von Gersdorff 2000, P12-14, 21-23 C).
REST_V = -0.080
AMP_V = 0.126
HALF_WIDTH_S = 191e-6
MAX_SLOPE_V_S = 1108.0
ONSET_S = 1e-3
END_S = 6e-3
V_TOL = 1e-9

ARMS = {'cos_kochubey': ('cos', 'kochubey'), 'cos_lou': ('cos', 'lou'),
        'cos_s2': ('cos', 'kochubey_s2'), 'lin_kochubey': ('lin', 'kochubey')}
CONFIGS = [f'{a}_{m}' for a in ARMS for m in ('stochastic', 'mean_field')] + ['cos_kochubey_mean_field_half']
SEEDS, FIRST_SEED, TRACED = 2000, 6000, 3
KOCHUBEY = dict(kon=1.15e5, koff=7900.0, b=0.26, fusion_full=6960.0)
S2_FUSION = 696.0
CA_REST = 1e-5  # 10 nM in mol/m3

CROSS_TOL = 0.01      # registered: <= 1 % relative
HALF_STEP_TOL = 0.01  # registered: mean-field Pv change between 1 and 0.5 us
L1_REF = 0.19
L1_SUPPORTED = (0.07, 0.31)
L1_SAME_ORDER = (L1_REF / 3, L1_REF * 3)
L2_A_UM = (24.3, 45.9)
L2_FWHM_US = (207.0, 433.0)
FWHM_PER_SIGMA = 2.3548
FIT_START = dict(a_um=20.0, fwhm_us=300.0)
TRACE_COLS = ['m', 'ca_res', 'ca_sensor', 'x0', 'x1', 'x2', 'x3', 'x4', 'x5', 'empty', 'released',
              'entered', 'extruded', 'open']


def require(ok, message):
    if not ok:
        raise ValueError(message)


# ---------------------------------------------------------------- template
def template_phases(shape):
    """(rise, fall) in s; half amplitude is reached half way through each phase."""
    if shape == 'cos':
        rise = math.pi * AMP_V / (2 * MAX_SLOPE_V_S)
    elif shape == 'lin':
        rise = AMP_V / MAX_SLOPE_V_S
    else:
        raise ValueError('unknown shape ' + shape)
    return rise, 2 * HALF_WIDTH_S - rise


def template_v(shape, t):
    rise, fall = template_phases(shape)
    s = t - ONSET_S
    if s <= 0 or s >= rise + fall:
        return REST_V
    if s <= rise:
        u = s / rise
        frac = 0.5 * (1 - math.cos(math.pi * u)) if shape == 'cos' else u
    else:
        u = (s - rise) / fall
        frac = 0.5 * (1 + math.cos(math.pi * u)) if shape == 'cos' else 1 - u
    return REST_V + AMP_V * frac


def ap_peak_time(shape):
    return ONSET_S + template_phases(shape)[0]


def shape_of(text):
    t = text.strip().lower()
    if 'cos' in t:
        return 'cos'
    if 'lin' in t:
        return 'lin'
    raise ValueError('unknown shape column ' + text)


# ---------------------------------------------------------------- deterministic five-site sensor
def sensor_params(p):
    return dict(kon=p['kon'], koff=p['koff'], b=p['b'], f=p['f'], l_plus=p['l_plus'],
                fusion_full=p.get('fusion_full', 0.0))


def fusion_rates(sp):
    return [sp['l_plus'] * sp['f'] ** k + (sp['fusion_full'] if k == 5 else 0.0) for k in range(6)]


def binding_equilibrium(sp, ca):
    """Binding/unbinding equilibrium (no fusion) at a fixed Ca2+, normalised to one site."""
    occ = [1.0]
    for i in range(5):
        occ.append(occ[-1] * (5 - i) * sp['kon'] * ca / ((i + 1) * sp['koff'] * sp['b'] ** i))
    s = sum(occ)
    return [o / s for o in occ]


def sensor_run(sp, ca_steps, dt, occ0):
    """RK4 of the five-site sensor without refill.

    ca_steps: list of (ca_start, ca_mid, ca_end) per step. Returns cumulative fused fraction
    after every step (length len(ca_steps) + 1) and the final occupancies.
    """
    kon, koff, b = sp['kon'], sp['koff'], sp['b']
    up = [(5 - k) * kon for k in range(6)]
    dn = [k * koff * b ** (k - 1) if k else 0.0 for k in range(6)]
    fu = fusion_rates(sp)

    def d(o, c):
        out = [0.0] * 7
        for k in range(6):
            ok = o[k]
            u = up[k] * c * ok
            w = dn[k] * ok
            z = fu[k] * ok
            out[k] -= u + w + z
            if k < 5:
                out[k + 1] += u
            if k:
                out[k - 1] += w
            out[6] += z
        return out

    o = list(occ0) + [0.0]
    rel = [0.0]
    h = dt / 2
    for c0, cm, c1 in ca_steps:
        k1 = d(o, c0)
        k2 = d([a + h * q for a, q in zip(o, k1)], cm)
        k3 = d([a + h * q for a, q in zip(o, k2)], cm)
        k4 = d([a + dt * q for a, q in zip(o, k3)], c1)
        o = [a + dt / 6 * (q1 + 2 * q2 + 2 * q3 + q4) for a, q1, q2, q3, q4 in zip(o, k1, k2, k3, k4)]
        rel.append(o[6])
    return rel, o[:6]


def gaussian_ca_steps(times, dt, a, sigma, t0, base=CA_REST):
    g = lambda t: base + a * math.exp(-(t - t0) ** 2 / (2 * sigma * sigma))
    return [(g(t), g(t + dt / 2), g(t + dt)) for t in times[:-1]]


def model_rate(sp, times, a, sigma, t0, base=CA_REST):
    dt = times[1] - times[0]
    rel, _ = sensor_run(sp, gaussian_ca_steps(times, dt, a, sigma, t0, base), dt, binding_equilibrium(sp, base))
    return [(y - x) / dt for x, y in zip(rel, rel[1:])]


# ---------------------------------------------------------------- Nelder-Mead
def nelder_mead(fun, x0, steps, max_iter=600, xtol=1e-7, ftol=1e-12):
    n = len(x0)
    pts = [list(x0)] + [[x + (s if i == j else 0.0) for j, x in enumerate(x0)] for i, s in enumerate(steps)]
    vals = [fun(p) for p in pts]
    evals = n + 1
    it = 0
    for it in range(max_iter):
        order = sorted(range(n + 1), key=lambda i: vals[i])
        pts, vals = [pts[i] for i in order], [vals[i] for i in order]
        size = max(max(abs(p[j] - pts[0][j]) for j in range(n)) for p in pts[1:])
        if size < xtol and abs(vals[-1] - vals[0]) <= ftol * max(abs(vals[0]), 1e-300):
            break
        cen = [sum(p[j] for p in pts[:-1]) / n for j in range(n)]
        trial = lambda c: [cj + c * (cj - wj) for cj, wj in zip(cen, pts[-1])]
        xr = trial(1.0)
        fr = fun(xr)
        evals += 1
        if fr < vals[0]:
            xe = trial(2.0)
            fe = fun(xe)
            evals += 1
            pts[-1], vals[-1] = (xe, fe) if fe < fr else (xr, fr)
            continue
        if fr < vals[-2]:
            pts[-1], vals[-1] = xr, fr
            continue
        xc = trial(0.5) if fr < vals[-1] else trial(-0.5)
        fc = fun(xc)
        evals += 1
        if fc < min(fr, vals[-1]):
            pts[-1], vals[-1] = xc, fc
            continue
        for i in range(1, n + 1):
            pts[i] = [b0 + 0.5 * (bi - b0) for b0, bi in zip(pts[0], pts[i])]
            vals[i] = fun(pts[i])
            evals += 1
    best = min(range(n + 1), key=lambda i: vals[i])
    return pts[best], vals[best], evals, it + 1


def fit_equivalent_ca(sp, times, r_data, a_um, fwhm_us, t0_s, base=CA_REST):
    """Least-squares Gaussian Ca(t) reproducing r(t); parameters searched as (ln A, ln FWHM, t0)."""
    rs = 1.0 / max(max(abs(r) for r in r_data), 1e-300)

    def unpack(x):
        a = math.exp(x[0]) * 1e-3          # uM -> mol/m3
        fwhm = math.exp(x[1]) * 1e-6        # us -> s
        return a, fwhm / FWHM_PER_SIGMA, x[2] * 1e-4

    def cost(x):
        a, sigma, t0 = unpack(x)
        if not (0 <= t0 <= times[-1]) or sigma < 1e-7 or a > 10:
            return 1e30
        m = model_rate(sp, times, a, sigma, t0, base)
        return sum(((u - v) * rs) ** 2 for u, v in zip(m, r_data))

    x0 = [math.log(a_um), math.log(fwhm_us), t0_s * 1e4]
    x, f, evals, iters = nelder_mead(cost, x0, [0.3, 0.3, 0.5])
    a, sigma, t0 = unpack(x)
    mean = sum(r_data) / len(r_data)
    sst = sum(((r - mean) * rs) ** 2 for r in r_data)
    return dict(A_uM=a * 1e3, FWHM_us=FWHM_PER_SIGMA * sigma * 1e6, sigma_s=sigma, t0_s=t0,
                sse_scaled=f, r2=1 - f / sst if sst > 0 else None, evaluations=evals, iterations=iters,
                start=dict(A_uM=a_um, FWHM_us=fwhm_us, t0_s=t0_s))


# ---------------------------------------------------------------- decision rules
def l1_status(pv):
    if L1_SUPPORTED[0] <= pv <= L1_SUPPORTED[1]:
        return 'supported'
    if L1_SAME_ORDER[0] <= pv <= L1_SAME_ORDER[1]:
        return 'same_order'
    return 'not_supported'


def l2_status(a_um, fwhm_us):
    ok = L2_A_UM[0] <= a_um <= L2_A_UM[1] and L2_FWHM_US[0] <= fwhm_us <= L2_FWHM_US[1]
    return 'supported' if ok else 'not_supported'


def final_status(status, valid):
    return status if valid else 'unverified'


# ---------------------------------------------------------------- I/O
def read_rows(path):
    with open(path, newline='') as f:
        return [{k: float(v) for k, v in r.items()} for r in csv.DictReader(f)]


def load_terminal(root):
    with open(root / 'terminal.csv', newline='') as f:
        rows = list(csv.DictReader(f))
    params = {}
    for r in rows:
        p = {k: float(v) for k, v in r.items() if k not in ('config', 'distances', 'buffers', 'shape')}
        p['distances'] = [float(v) for v in r['distances'].split('|') if v]
        p['buffers'] = buffers_of(r['buffers'])
        p['clamp'] = p['clamp'] == 1.0
        p['stochastic'] = p['stochastic'] == 1.0
        p['shape'] = shape_of(r['shape'])
        params[r['config']] = p
    require(sorted(params) == sorted(CONFIGS), f'terminal.csv configs {sorted(params)} != registered {sorted(CONFIGS)}')
    return params


def check_identity(params):
    """Registered identity of each configuration; returns a list of problems."""
    bad = []
    shared = ('temperature_k', 'ca_out', 'ca_rest', 'cluster_channels', 'bouton_channels',
              'coupling_m', 'diffusion_m2_s', 'volume_m3', 'fixed_ratio', 'extrusion_s', 'refill_s')
    ref = params['cos_kochubey_stochastic']
    close = lambda a, b: math.isclose(a, b, rel_tol=1e-9, abs_tol=0.0)
    for name, p in params.items():
        arm, mode = arm_mode(name)
        shape, sensor = ARMS[arm]
        if p['shape'] != shape:
            bad.append(f'{name}: shape {p["shape"]} != {shape}')
        if not close(p['dt_s'], 5e-7 if mode == 'mean_field_half' else 1e-6):
            bad.append(f'{name}: dt {p["dt_s"]}')
        if p['stochastic'] != (mode == 'stochastic'):
            bad.append(f'{name}: stochastic flag')
        if mode == 'stochastic' and (p['seeds'] != SEEDS or p['first_seed'] != FIRST_SEED or p['traced'] != TRACED):
            bad.append(f'{name}: seeds {p["seeds"]}/{p["first_seed"]}/{p["traced"]}')
        if p['clamp']:
            bad.append(f'{name}: residual clamp on')
        if not (p['cluster_channels'] == 16 and len(p['distances']) == 16):
            bad.append(f'{name}: not 16 cluster channels')
        if not (close(p['ca_out'], 2.0) and close(p['temperature_k'], 297.15) and close(p['fixed_ratio'], 40.0)
                and close(p['diffusion_m2_s'], 0.22e-9) and close(p['ca_rest'], CA_REST)):
            bad.append(f'{name}: terminal constants (Ca_out, T, fixed ratio, D, rest)')
        if not any(close(bf[0], 0.176) for bf in p['buffers']):
            bad.append(f'{name}: ATP 0.176 mM missing')
        for k in shared:
            if not close(p[k], ref[k]):
                bad.append(f'{name}: {k} differs between arms')
        # p_channel is calibrated per template (0.35 pA at the voltage of peak ICa of that template).
        if not close(p['p_channel'], params[f'{ARMS[arm][0]}_kochubey_mean_field']['p_channel']):
            bad.append(f'{name}: p_channel differs within the {shape} template')
        if p['distances'] != ref['distances'] or p['buffers'] != ref['buffers']:
            bad.append(f'{name}: geometry or buffers differ between arms')
        if sensor in ('kochubey', 'kochubey_s2'):
            want = dict(KOCHUBEY, fusion_full=S2_FUSION if sensor == 'kochubey_s2' else KOCHUBEY['fusion_full'])
            for k, v in want.items():
                if not close(p[k], v):
                    bad.append(f'{name}: {k}={p[k]} != {v}')
            for k in ('l_plus', 'f'):
                if not close(p[k], ref[k]) and not (p[k] == ref[k]):
                    bad.append(f'{name}: {k} differs from cos_kochubey')
        else:
            if p['fusion_full'] != 0.0 or p['l_plus'] <= 0:
                bad.append(f'{name}: Lou sensor should fuse via l_plus*f^k only')
    return bad


def arm_mode(name):
    for m in ('mean_field_half', 'mean_field', 'stochastic'):
        if name.endswith('_' + m):
            return name[:-len(m) - 1], m
    raise ValueError(name)


# ---------------------------------------------------------------- re-integration
def reintegrate(p, rows, seed):
    """Re-integrate one exported trace; returns worst relative errors and ancillary checks."""
    dt = p['dt_s']
    require(all(abs(r['time_s'] - i * dt) < 1e-12 for i, r in enumerate(rows)), 'time grid')
    volts = [r['v'] for r in rows]
    seen = []
    original = vs.deriv

    def spy(pp, x, v, sampled):  # records the channel configuration used in each step
        seen.append(sampled)
        return original(pp, x, v, sampled)
    vs.deriv = spy
    try:
        states, opens = vs.simulate(p, volts, dt, seed)
    finally:
        vs.deriv = original
    chan = [None] + seen[::4]
    ref = {c: [] for c in TRACE_COLS}
    for i, (x, n) in enumerate(zip(states, opens)):
        ref['m'].append(x[0])
        ref['ca_res'].append(x[1])
        for k in range(6):
            ref[f'x{k}'].append(x[2 + k])
        ref['empty'].append(x[8])
        ref['released'].append(x[9])
        ref['entered'].append(x[10])
        ref['extruded'].append(x[11])
        ref['open'].append(n)
        st = chan[i]
        if seed is not None and st is None:  # row 0: everything closed or recomputed from open count
            ref['ca_sensor'].append(rows[0]['ca_sensor'] if n else vs.sensor_ca(p, x[0], [0] * 16, x[1], volts[i]))
        else:
            ref['ca_sensor'].append(vs.sensor_ca(p, x[0], st, x[1], volts[i]))
    worst = {}
    for c in TRACE_COLS:
        col = ref[c]
        floor = max(1e-3 * max(abs(v) for v in col), 1e-300)
        worst[c] = max(abs(r[c] - v) / max(abs(v), floor) for r, v in zip(rows, col))
    pv_ref = ref['released'][-1]
    pv_err = abs(rows[-1]['released'] - pv_ref) / max(abs(pv_ref), 1e-300)
    conservation = max(abs(sum(r[f'x{k}'] for k in range(6)) + r['empty'] - 1) for r in rows)
    return dict(pv=rows[-1]['released'], pv_reference=pv_ref, pv_rel_error=pv_err,
                worst_column=max(worst, key=worst.get), worst_rel_error=max(worst.values()),
                column_errors=worst, site_conservation=conservation)


def unitary_current_check(p, rows):
    """Registered: unitary current 0.35 pA at the voltage of peak ICa (mean-field trace)."""
    ica = [r['open'] * ghk(p['p_channel'], r['v'], r['ca_res'], p['ca_out'], p['temperature_k']) for r in rows]
    i = min(range(len(ica)), key=lambda k: ica[k])
    v = rows[i]['v']
    return dict(v_at_peak_ica=v, t_at_peak_ica=rows[i]['time_s'],
                unitary_pA_with_ca_res=-ghk(p['p_channel'], v, rows[i]['ca_res'], p['ca_out'], p['temperature_k']) * 1e12,
                unitary_pA_with_ca_rest=-ghk(p['p_channel'], v, p['ca_rest'], p['ca_out'], p['temperature_k']) * 1e12,
                unitary_pA_with_zero_ca=-ghk(p['p_channel'], v, 0.0, p['ca_out'], p['temperature_k']) * 1e12)


# ---------------------------------------------------------------- summary checks
def quantile_bracket(sorted_vals, q):
    n = len(sorted_vals)
    pos = q * (n - 1)
    lo = max(0, math.floor(pos) - 1)
    hi = min(n - 1, math.ceil(pos) + 1)
    return sorted_vals[lo], sorted_vals[hi]


def check_summary(summary, per_seed, release_final):
    """summary: {(arm, mode): row}; per_seed: {arm: [pv]}; release_final: {(arm, mode): final mean_released}."""
    bad = []
    rel = lambda a, b: abs(a - b) / max(abs(b), 1e-300)
    for (arm, mode), r in summary.items():
        fin = release_final.get((arm, mode))
        if fin is None or rel(r['pv_mean'], fin) > 1e-9:
            bad.append(f'{arm} {mode}: pv_mean {r["pv_mean"]} != final mean_released {fin}')
        if mode != 'stochastic':
            continue
        vals = sorted(per_seed.get(arm, []))
        if len(vals) != SEEDS or int(r['seeds']) != SEEDS:
            bad.append(f'{arm}: {len(vals)} per-seed rows, summary seeds {r["seeds"]}')
            continue
        mean = math.fsum(vals) / len(vals)
        if rel(r['pv_mean'], mean) > 1e-9:
            bad.append(f'{arm}: pv_mean {r["pv_mean"]} != per-seed mean {mean}')
        if rel(r['pv_max'], vals[-1]) > 1e-12:
            bad.append(f'{arm}: pv_max')
        if rel(r['pv_median'], statistics.median(vals)) > 1e-9:
            bad.append(f'{arm}: pv_median')
        for q, k in ((0.05, 'pv_q05'), (0.95, 'pv_q95')):
            lo, hi = quantile_bracket(vals, q)
            if not lo - 1e-15 <= r[k] <= hi + 1e-15:
                bad.append(f'{arm}: {k} {r[k]} outside order statistics [{lo}, {hi}]')
    return bad


def half_width(times, ys, base):
    peak_i = max(range(len(ys)), key=lambda i: ys[i])
    level = base + 0.5 * (ys[peak_i] - base)

    def cross(rng):
        prev = peak_i
        for i in rng:
            if ys[i] < level:
                y0, y1 = ys[i], ys[prev]
                return times[i] + (level - y0) / (y1 - y0) * (times[prev] - times[i])
            prev = i
        return None
    left = cross(range(peak_i - 1, -1, -1))
    right = cross(range(peak_i + 1, len(ys)))
    return None if left is None or right is None else right - left


def release_descriptives(rows, dt, shape):
    times = [r['time_s'] for r in rows]
    ca = [r['mean_sensor_ca'] for r in rows]
    peak = max(ca)
    hw_base = half_width(times, ca, ca[0])
    hw_zero = half_width(times, ca, 0.0)
    rate = [(b['mean_released'] - a['mean_released']) / dt for a, b in zip(rows, rows[1:])]
    i = max(range(len(rate)), key=lambda k: rate[k])
    t_rate = times[i + 1]
    return dict(sensor_ca_peak=peak, hw_above_rest=hw_base, hw_of_peak=hw_zero,
                rate_peak=rate[i], rate_peak_time_end_of_step=t_rate,
                rate_peak_delay=t_rate - ap_peak_time(shape)), rate


# ---------------------------------------------------------------- main
def validate(root, fit_starts=None):
    root = Path(root)
    params = load_terminal(root)
    problems = check_identity(params)
    with open(root / 'summary.csv', newline='') as f:
        summary = {}
        for r in csv.DictReader(f):
            summary[(r['arm'], r['mode'])] = {k: (float(v) if k not in ('arm', 'mode') else v) for k, v in r.items()}
    want = {arm_mode(c) for c in CONFIGS}
    require(set(summary) == want, f'summary.csv rows {sorted(summary)} != registered {sorted(want)}')
    per_seed = {}
    with open(root / 'per_seed.csv', newline='') as f:
        for r in csv.DictReader(f):
            per_seed.setdefault(r['arm'], {})[int(r['seed'])] = float(r['pv'])
    for arm, d in per_seed.items():
        if sorted(d) != list(range(FIRST_SEED, FIRST_SEED + SEEDS)):
            problems.append(f'{arm}: per-seed seeds are not {FIRST_SEED}..{FIRST_SEED + SEEDS - 1}')

    # (a) voltage template in every trace and release file; (b) re-integration
    v_err = {}
    release, release_final = {}, {}
    for name in CONFIGS:
        arm, mode = arm_mode(name)
        rows = read_rows(root / f'release_{name}.csv')
        release[(arm, mode)] = rows
        release_final[(arm, mode)] = rows[-1]['mean_released']
        shape = params[name]['shape']
        v_err[f'release_{name}'] = max(abs(r['v'] - template_v(shape, r['time_s'])) for r in rows)
        require(abs(rows[-1]['time_s'] - END_S) < 1e-12, f'release_{name}: does not end at 6 ms')
    cross, cross_extra = {}, {}
    unitary = {}
    traces = [(n, None) for n in CONFIGS if 'mean_field' in n]
    traces += [(f'{a}_stochastic', s) for a in ARMS for s in range(FIRST_SEED, FIRST_SEED + TRACED)]
    for name, seed in traces:
        arm, mode = arm_mode(name)
        fname = f'{arm}_s{seed}.csv' if seed is not None else f'{name}.csv'
        path = root / fname
        registered = seed is None or arm == 'cos_kochubey'
        if not path.exists():
            if registered:
                problems.append(f'{fname}: missing trace')
            continue
        rows = read_rows(path)
        p = params[name]
        if name in ('cos_kochubey_mean_field', 'lin_kochubey_mean_field'):
            unitary[p['shape']] = unitary_current_check(p, rows)
        v_err[fname] = max(abs(r['v'] - template_v(p['shape'], r['time_s'])) for r in rows)
        res = reintegrate(p, rows, seed)
        if seed is None:
            mf = release[(arm, mode)]
            res['release_file_mismatch'] = max(abs(a['mean_released'] - b['released']) for a, b in zip(mf, rows))
            res['release_file_sensor_mismatch'] = max(abs(a['mean_sensor_ca'] - b['ca_sensor']) / b['ca_sensor']
                                                      for a, b in zip(mf, rows))
            if res['release_file_mismatch'] > 1e-12 or res['release_file_sensor_mismatch'] > 1e-9:
                problems.append(f'{fname}: release file differs from the mean-field trace')
            if abs(summary[(arm, mode)]['pv_mean'] - rows[-1]['released']) > 1e-12 * max(rows[-1]['released'], 1):
                problems.append(f'{fname}: summary pv_mean differs from the trace')
        else:
            got = per_seed.get(arm, {}).get(seed)
            if got is None or abs(got - rows[-1]['released']) > 1e-15 + 1e-12 * abs(got):
                problems.append(f'{fname}: per_seed pv differs from the trace')
        if res['site_conservation'] > 1e-9:
            problems.append(f'{fname}: sites not conserved')
        (cross if registered else cross_extra)[fname] = res
        print(f'{fname}: Pv={res["pv"]:.6g} ref={res["pv_reference"]:.6g} '
              f'worst={res["worst_rel_error"]:.2e} ({res["worst_column"]})', flush=True)
    for k, e in v_err.items():
        if e > V_TOL:
            problems.append(f'{k}: voltage differs from the registered template by {e:.3e} V')
    cross_max = max(max(r['pv_rel_error'], r['worst_rel_error']) for r in cross.values())
    cross_ok = cross_max <= CROSS_TOL and len(cross) == 8

    # (c) summary consistency
    problems += check_summary(summary, {a: list(d.values()) for a, d in per_seed.items()}, release_final)

    # descriptives from the mean release files, compared with summary
    desc_arm = {}
    for (arm, mode), rows in release.items():
        d, _ = release_descriptives(rows, params[f'{arm}_{mode}']['dt_s'], ARMS[arm][0])
        s = summary[(arm, mode)]
        dt = params[f'{arm}_{mode}']['dt_s']
        if abs(s['sensor_ca_peak_mol_m3'] - d['sensor_ca_peak']) > 1e-9 * d['sensor_ca_peak']:
            problems.append(f'{arm} {mode}: sensor_ca_peak differs from the release file')
        hw_ok = [k for k in ('hw_above_rest', 'hw_of_peak') if d[k] is not None and abs(s['sensor_ca_hw_s'] - d[k]) <= 2 * dt]
        d['summary_hw_matches'] = hw_ok
        if not hw_ok:
            problems.append(f'{arm} {mode}: sensor_ca_hw_s {s["sensor_ca_hw_s"]} matches no half-width definition')
        if abs(s['rate_peak_delay_s'] - d['rate_peak_delay']) > 1.01 * dt:
            problems.append(f'{arm} {mode}: rate_peak_delay_s {s["rate_peak_delay_s"]} vs {d["rate_peak_delay"]}')
        desc_arm[f'{arm}_{mode}'] = d

    # validity: half step
    pv_full = summary[('cos_kochubey', 'mean_field')]['pv_mean']
    pv_half = summary[('cos_kochubey', 'mean_field_half')]['pv_mean']
    half_change = abs(pv_full - pv_half) / pv_half
    half_ok = half_change <= HALF_STEP_TOL
    verified = cross_ok and not problems
    valid = verified and half_ok

    # L1
    pv = summary[('cos_kochubey', 'stochastic')]['pv_mean']
    l1 = l1_status(pv)

    # (d) L2: equivalent Gaussian Ca2+
    kp = params['cos_kochubey_stochastic']
    sp = sensor_params(kp)
    rows = release[('cos_kochubey', 'stochastic')]
    times = [r['time_s'] for r in rows]
    _, r_data = release_descriptives(rows, kp['dt_s'], 'cos')
    t_peak = times[1 + max(range(len(r_data)), key=lambda k: r_data[k])]
    starts = fit_starts or [(FIT_START['a_um'], FIT_START['fwhm_us'], t_peak),
                            (35.0, 320.0, t_peak - 50e-6), (10.0, 600.0, t_peak + 50e-6)]
    fits = []
    for a0, w0, t0 in starts:
        fit = fit_equivalent_ca(sp, times, r_data, a0, w0, t0)
        print(f'L2 fit from A={a0} uM FWHM={w0} us t0={t0 * 1e3:.4f} ms -> A={fit["A_uM"]:.4f} uM '
              f'FWHM={fit["FWHM_us"]:.2f} us t0={fit["t0_s"] * 1e3:.4f} ms R2={fit["r2"]:.5f}', flush=True)
        fits.append(fit)
    primary_fit = fits[0]
    spread = dict(A_rel=(max(f['A_uM'] for f in fits) - min(f['A_uM'] for f in fits)) / primary_fit['A_uM'],
                  FWHM_rel=(max(f['FWHM_us'] for f in fits) - min(f['FWHM_us'] for f in fits)) / primary_fit['FWHM_us'])
    best = min(fits, key=lambda f: f['sse_scaled'])
    robust = spread['A_rel'] < 0.01 and spread['FWHM_rel'] < 0.01
    l2 = l2_status(primary_fit['A_uM'], primary_fit['FWHM_us'])

    # (f) descriptives
    pvs = {f'{a}_{m}': s['pv_mean'] for (a, m), s in summary.items()}
    ratios = dict(
        kochubey_over_lou_stochastic=pvs['cos_kochubey_stochastic'] / pvs['cos_lou_stochastic'],
        kochubey_over_s2_stochastic=pvs['cos_kochubey_stochastic'] / pvs['cos_s2_stochastic'],
        kochubey_over_lou_mean_field=pvs['cos_kochubey_mean_field'] / pvs['cos_lou_mean_field'],
        kochubey_over_s2_mean_field=pvs['cos_kochubey_mean_field'] / pvs['cos_s2_mean_field'],
        cos_over_lin_kochubey_stochastic=pvs['cos_kochubey_stochastic'] / pvs['lin_kochubey_stochastic'])
    dist = {a: {k: summary[(a, 'stochastic')][k] for k in ('pv_mean', 'pv_median', 'pv_q05', 'pv_q95', 'pv_max')}
            for a in ARMS}
    predictions = dict(
        L1_pv_in_0p03_0p07=0.03 <= pv <= 0.07,
        L2_A_in_15_25_uM_and_FWHM_inside=15 <= primary_fit['A_uM'] <= 25 and L2_FWHM_US[0] <= primary_fit['FWHM_us'] <= L2_FWHM_US[1],
        ratio_kochubey_lou_1_to_1p5=1 <= ratios['kochubey_over_lou_stochastic'] <= 1.5,
        ratio_kochubey_s2_above_1p3=ratios['kochubey_over_s2_stochastic'] > 1.3)
    report = dict(
        scope='conditional model verification against one experimental measurement; not biological validation',
        registration='docs/science-superpowers/preregistrations/v0.28-imposed-ap-release.md',
        L1=dict(pv=pv, reference=L1_REF, supported_window=L1_SUPPORTED, same_order_window=L1_SAME_ORDER,
                rule_status=l1, status=final_status(l1, valid)),
        L2=dict(A_uM=primary_fit['A_uM'], FWHM_us=primary_fit['FWHM_us'], t0_s=primary_fit['t0_s'],
                r2=primary_fit['r2'], A_window_uM=L2_A_UM, FWHM_window_us=L2_FWHM_US, rule_status=l2,
                status=final_status(l2, valid), fits=fits, start_spread=spread, robust_to_start=robust,
                lowest_cost_fit=dict(A_uM=best['A_uM'], FWHM_us=best['FWHM_us']),
                method='Gaussian Ca on 10 nM, deterministic Kochubey sensor from binding equilibrium at 10 nM, '
                       'no refill, RK4 on the export grid, least squares on per-step r(t) over 0-6 ms'),
        validity=dict(half_step_change=half_change, half_step_ok=half_ok, cross_check_max_rel_error=cross_max,
                      cross_check_ok=cross_ok, problems=problems, verified=verified, valid=valid),
        unitary_current=unitary, cross_check=cross, cross_check_extra_arms=cross_extra, voltage_max_error_V=v_err,
        descriptive=dict(pv=pvs, per_seed_distribution=dist, ratios=ratios, release=desc_arm),
        predictions_met=predictions)
    (root / 'analysis.json').write_text(json.dumps(report, indent=2, allow_nan=False) + '\n', encoding='utf-8')
    print('VOLTAGE max error (V):', max(v_err.values()))
    for shape, u in unitary.items():
        print(f'UNITARY ({shape}, informative): V at peak ICa={u["v_at_peak_ica"] * 1e3:.2f} mV, '
              f'i={u["unitary_pA_with_ca_res"]:.4f} pA (Ca_res) / {u["unitary_pA_with_zero_ca"]:.4f} pA (Ca_i=0)')
    print('CROSS-CHECK max rel error:', cross_max, 'ok' if cross_ok else 'FAILED')
    print('HALF STEP change:', half_change, 'ok' if half_ok else 'FAILED')
    for pmsg in problems:
        print('PROBLEM:', pmsg)
    print('PV:', {k: round(v, 6) for k, v in pvs.items()})
    print('RATIOS:', {k: round(v, 4) for k, v in ratios.items()})
    print(f'L1: Pv={pv:.5f} -> {report["L1"]["status"]}')
    print(f'L2: A={primary_fit["A_uM"]:.3f} uM FWHM={primary_fit["FWHM_us"]:.1f} us R2={primary_fit["r2"]:.4f} '
          f'robust={robust} -> {report["L2"]["status"]}')
    print('PREDICTIONS met:', predictions)
    return report


def main(argv):
    try:
        report = validate(argv[1])
    except (ValueError, OSError, KeyError) as e:
        print('VALIDATION FAILED:', e)
        return 1
    return 0 if report['validity']['verified'] else 1


if __name__ == '__main__':
    sys.exit(main(sys.argv))
