"""Independent validator for the v0.24 stochastic calyx study (study E).

Registration: docs/science-superpowers/preregistrations/v0.24-stochastic-calyx.md
Re-implements the SplitMix64 generator, the C0-C1-O channel chain and the
terminal equations from docs/PRESYNAPTIC.md; re-integrates every traced run
(first seeds of each stochastic arm and all mean-field arms) and applies the
registered decision rules to the per-seed summary.
"""
import csv
import json
import math
import sys
from pathlib import Path
from validate_release import (F, require, gate_rates, ghk, buffers_of, free, ratio_of, total_ca, slope)

MASK = (1 << 64) - 1
ATP = (0.176, 5e5, 1e5)
EGTA = (10.0, 1.05e4, 0.735)
BAPTA = (10.0, 40 * 1.05e4, 40 * 0.735)
EXPECTED = {
    'ca050': (0.5, [ATP], False, True, False), 'ca075': (0.75, [ATP], False, True, False),
    'ca100': (1.0, [ATP], False, True, False), 'ca150': (1.5, [ATP], False, True, False),
    'ca200': (2.0, [ATP], False, True, False), 'egta10': (2.0, [ATP, EGTA], False, True, False),
    'bapta10': (2.0, [ATP, BAPTA], False, True, False), 'clamp100': (1.0, [ATP], True, True, False),
    'ca200_half': (2.0, [ATP], False, True, True), 'mf_ca200': (2.0, [ATP], False, False, False),
    'mf_egta10': (2.0, [ATP, EGTA], False, False, False), 'mf_ca200_half': (2.0, [ATP], False, False, True),
}
SEEDS = 200
TRACED = 3
EGTA_RANGE = (0.40, 0.72)
TOL = 1e-8


class SplitMix64:
    def __init__(self, seed):
        self.state = seed & MASK

    def next_u64(self):
        self.state = (self.state + 0x9E3779B97F4A7C15) & MASK
        z = self.state
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & MASK
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & MASK
        return z ^ (z >> 31)

    def next_f64(self):
        return (self.next_u64() >> 11) * (1.0 / (1 << 53))


def sensor_ca(p, m, states, ca, v):
    """states: channel states (0, 1, 2 = open) of a stochastic cluster, or None."""
    i = ghk(p['p_channel'], v, ca, p['ca_out'], p['temperature_k'])
    per = max(-i / (2 * F), 0.0)
    rate = sum(b[1] * free(b, ca) for b in p['buffers'])
    lam = math.sqrt(p['diffusion_m2_s'] / rate) if rate > 0 else math.inf
    distances = p.get('distances')
    if distances:
        kernel = lambda r: math.exp(-r / lam) / (4 * math.pi * p['diffusion_m2_s'] * r)
        if states is not None:
            weighted = sum(kernel(r) for r, c in zip(distances, states) if c == 2)
        else:
            weighted = m * m * sum(kernel(r) for r in distances)
        return ca + per * weighted
    if states is not None:
        influx = per * float(sum(1 for c in states if c == 2))
    else:
        influx = per * p['cluster_channels'] * m * m
    r = p['coupling_m']
    return ca + influx / (4 * math.pi * p['diffusion_m2_s'] * r) * math.exp(-r / lam)


def deriv(p, x, v, sampled):
    d = [0.0] * 12
    a, b = gate_rates(v)
    m, ca = x[0], x[1]
    d[0] = a * (1 - m) - b * m
    i = ghk(p['p_channel'], v, ca, p['ca_out'], p['temperature_k'])
    entry = -i / (2 * F) * p['bouton_channels'] * m * m
    extr = p['extrusion_s'] * (ca - p['ca_rest']) * p['volume_m3']
    ratio = 1 + p['fixed_ratio'] + sum(ratio_of(bf, ca) for bf in p['buffers'])
    d[1] = 0.0 if p['clamp'] else (entry - extr) / (p['volume_m3'] * ratio)
    cs = sensor_ca(p, m, sampled, ca, v)
    occ = x[2:8]
    rel = 0.0
    for k in range(6):
        up = (5 - k) * p['kon'] * cs * occ[k] if k < 5 else 0.0
        down = k * p['koff'] * p['b'] ** (k - 1) * occ[k] if k > 0 else 0.0
        fuse = p['l_plus'] * p['f'] ** k * occ[k]
        if k == 5:
            # Optional fusion from the fully bound state (Kochubey 2009); 0 keeps the older studies.
            fuse += p.get('fusion_full', 0.0) * occ[k]
        d[2 + k] -= up + down + fuse
        if k < 5:
            d[3 + k] += up
        if k > 0:
            d[1 + k] += down
        rel += fuse
    refill = x[8] / p['refill_s']
    d[2] += refill
    d[8] = rel - refill
    d[9] = rel
    d[10], d[11] = (0.0, 0.0) if p['clamp'] else (entry, extr)
    return d


def simulate(p, volts, dt, seed):
    """Returns per-step states and open counts; seed None means mean field."""
    a, b = gate_rates(volts[0])
    x = [0.0] * 12
    x[0] = a / (a + b)
    x[1] = p['ca_rest']
    rng, channels = None, []
    if seed is not None:
        rng = SplitMix64(seed)
        m = x[0]
        c0, c1 = (1.0 - m) * (1.0 - m), 2.0 * m * (1.0 - m)
        for _ in range(int(p['cluster_channels'])):
            u = rng.next_f64()
            channels.append(0 if u < c0 else 1 if u < c0 + c1 else 2)
    sampled = (lambda: list(channels)) if rng else (lambda: None)
    count = lambda: float(sum(1 for c in channels if c == 2))
    cs = sensor_ca(p, x[0], sampled(), x[1], volts[0])
    occ = [1.0]
    for i in range(5):
        occ.append(occ[-1] * (5 - i) * p['kon'] * cs / ((i + 1) * p['koff'] * p['b'] ** i))
    s = sum(occ)
    x[2:8] = [o / s for o in occ]
    states, opens = [list(x)], [count() if rng else p['cluster_channels'] * x[0] * x[0]]
    for v0, v1 in zip(volts, volts[1:]):
        vm = 0.5 * (v0 + v1)
        if rng:
            ga, gb = gate_rates(vm)
            for j, c in enumerate(channels):
                up, down = (2 * ga, 0.0) if c == 0 else (ga, gb) if c == 1 else (0.0, 2 * gb)
                if rng.next_f64() < -math.expm1(-(up + down) * dt):
                    if c == 1:
                        channels[j] = 2 if rng.next_f64() * (up + down) < up else 0
                    else:
                        channels[j] = 1
        n = sampled()
        k1 = deriv(p, x, v0, n)
        k2 = deriv(p, [a_ + dt / 2 * b_ for a_, b_ in zip(x, k1)], vm, n)
        k3 = deriv(p, [a_ + dt / 2 * b_ for a_, b_ in zip(x, k2)], vm, n)
        k4 = deriv(p, [a_ + dt * b_ for a_, b_ in zip(x, k3)], v1, n)
        x = [a_ + dt / 6 * (b1 + 2 * b2 + 2 * b3 + b4) for a_, b1, b2, b3, b4 in zip(x, k1, k2, k3, k4)]
        if p['clamp']:
            x[1] = p['ca_rest']
        states.append(list(x))
        opens.append(count() if rng else p['cluster_channels'] * x[0] * x[0])
    return states, opens


def load(root):
    with open(root / 'metadata.csv', newline='') as f:
        meta = {r['arm']: r for r in csv.DictReader(f)}
    require(set(meta) == set(EXPECTED), 'unregistered or missing arms')
    params = {}
    for name, r in meta.items():
        p = {k: float(v) for k, v in r.items() if k not in ('arm', 'buffers', 'pulses_s')}
        p['buffers'] = buffers_of(r['buffers'])
        p['clamp'] = p['clamp'] == 1.0
        p['stochastic'] = p['stochastic'] == 1.0
        p['pulses'] = [float(v) for v in r['pulses_s'].split('|')]
        params[name] = p
    return params


def check_identity(params):
    for name, (ca_out, buffers, clamp, stochastic, half) in EXPECTED.items():
        p = params[name]
        same = len(p['buffers']) == len(buffers) and all(
            all(math.isclose(a, b, rel_tol=1e-12) for a, b in zip(g, w)) for g, w in zip(p['buffers'], buffers))
        require(math.isclose(p['ca_out'], ca_out, rel_tol=1e-12) and same and p['clamp'] == clamp
                and p['stochastic'] == stochastic, name + ': arm does not match its registered identity')
        require(math.isclose(p['dt_s'], 5e-7 if half else 1e-6, rel_tol=1e-12), name + ': time step')
        require(p['seeds'] == (SEEDS if stochastic else 1) and p['traced'] == (TRACED if stochastic else 1),
                name + ': seeds or traced runs')
        require(p['cluster_channels'] == 18 and math.isclose(p['coupling_m'], 19e-9, rel_tol=1e-12)
                and p['ca_rest'] == 1e-5 and p['fixed_ratio'] == 40 and p['neuron_celsius'] == 24
                and math.isclose(p['temperature_k'], 297.15, rel_tol=1e-12), name + ': calyx parameters')


def read_rows(path):
    with open(path, newline='') as f:
        return [{k: float(v) for k, v in r.items()} for r in csv.DictReader(f)]


def check_trace(name, seed, p, rows):
    dt = p['dt_s']
    require(all(abs(r['time_s'] - i * dt) < 1e-12 for i, r in enumerate(rows)), f'{name}: time grid')
    states, opens = simulate(p, [r['v'] for r in rows], dt, seed)
    cols = ['m', 'ca_res'] + [f'x{i}' for i in range(6)] + ['empty', 'released', 'entered', 'extruded']
    total0 = total_ca(p, rows[0]['ca_res'])
    for r, x, n in zip(rows, states, opens):
        for c, val in zip(cols, x):
            scale = {'ca_res': p['ca_rest'], 'entered': 1e-24, 'extruded': 1e-24}.get(c, 1e-12)
            require(abs(r[c] - val) <= TOL * max(abs(val), scale), f'{name} s{seed}: {c} at t={r["time_s"]}')
        require(abs(r['open'] - n) <= TOL * max(abs(n), 1e-12), f'{name} s{seed}: open channels at t={r["time_s"]}')
        require(abs(sum(r[f'x{i}'] for i in range(6)) + r['empty'] - 1) < 1e-12, f'{name}: sites not conserved')
        if not p['clamp']:
            bal = total0 + r['entered'] - r['extruded'] - total_ca(p, r['ca_res'])
            require(abs(bal) <= 1e-9 * max(r['entered'], 1e-24) + 1e-30, f'{name}: Ca2+ mass balance')
    t1, t2 = p['pulses']
    at = lambda t: rows[int(round(t / dt))]['released']
    return at(t2) - at(t1), rows[-1]['released'] - at(t2)


def stats(values):
    n = len(values)
    mean = sum(values) / n
    sd = math.sqrt(sum((v - mean) ** 2 for v in values) / (n - 1)) if n > 1 else 0.0
    return dict(mean=mean, se=sd / math.sqrt(n), n=n)


def evaluate(q1, q2, ca_out):
    m = {a: stats(v)['mean'] for a, v in q1.items()}
    inhibition = 1 - m['egta10'] / m['ca200'] if m['ca200'] > 0 else None
    e1 = None if inhibition is None else EGTA_RANGE[0] <= inhibition <= EGTA_RANGE[1]
    bapta = 1 - m['bapta10'] / m['ca200'] if m['ca200'] > 0 else None
    e2 = None if bapta is None or inhibition is None else (bapta > 0.8 and bapta > inhibition)
    e3 = 0.05 <= m['ca200'] <= 0.5
    pts = [(ca_out[a], m[a]) for a in ('ca050', 'ca075', 'ca100')]
    s = slope(pts) if all(v > 0 for _, v in pts) else None
    e4 = None if s is None else 3.0 <= s <= 4.5
    ppr = {a: stats(q2[a])['mean'] / m[a] for a in ('ca100', 'clamp100', 'ca200')}
    return dict(E1_egta_inhibition=inhibition, E1_supported=e1, E2_bapta_inhibition=bapta, E2_supported=e2,
                E3_mean_Q1_ca200=m['ca200'], E3_supported=e3, E4_slope=s, E4_supported=e4,
                mean_PPR=ppr, mean_Q1=m)


def status(c, converged, validated):
    if not converged or not validated:
        return 'unverified'
    e1 = c['E1_supported']
    return 'indeterminate' if e1 is None else ('supported' if e1 else 'not_supported')


def validate(root):
    root = Path(root)
    params = load(root)
    check_identity(params)
    with open(root / 'summary.csv', newline='') as f:
        summary = list(csv.DictReader(f))
    q1, q2, peaks = {}, {}, {}
    for r in summary:
        require(r['failure'] == 'none', f"{r['arm']} s{r['seed']}: failed run")
        q1.setdefault(r['arm'], []).append(float(r['Q1']))
        q2.setdefault(r['arm'], []).append(float(r['Q2']))
        peaks.setdefault(r['arm'], []).append(float(r['peak_open']))
    for a, p in params.items():
        require(len(q1.get(a, [])) == p['seeds'], a + ': summary rows')
        require(all(-1e-12 <= v <= 1.5 for v in q1[a] + q2[a]), a + ': released fraction out of range')
    rows_by = {}
    for a, p in params.items():
        for seed in range(int(p['traced'])):
            rows = read_rows(root / f'{a}_s{seed}.csv')
            got = check_trace(a, seed if p['stochastic'] else None, p, rows)
            require(abs(got[0] - q1[a][seed]) <= 1e-12 + TOL * q1[a][seed]
                    and abs(got[1] - q2[a][seed]) <= 1e-12 + TOL * q2[a][seed], f'{a} s{seed}: summary differs')
            rows_by[(a, seed)] = rows
    v_full, v_half = rows_by[('mf_ca200', 0)], rows_by[('mf_ca200_half', 0)]
    require(all(abs(x['v'] - y['v']) < 1e-3 for x, y in zip(v_full, v_half[::2])), 'neuron traces disagree')
    mf = {a: (q1[a][0], q2[a][0]) for a in ('mf_ca200', 'mf_ca200_half')}
    conv_mf = {k: abs(mf['mf_ca200'][i] - mf['mf_ca200_half'][i]) / max(abs(mf['mf_ca200_half'][i]), 1e-300)
               for i, k in enumerate(('Q1', 'Q2'))}
    s_full, s_half = stats(q1['ca200']), stats(q1['ca200_half'])
    z = abs(s_full['mean'] - s_half['mean']) / max(math.hypot(s_full['se'], s_half['se']), 1e-300)
    converged = all(v < 1e-3 for v in conv_mf.values()) and z < 3
    ca_out = {a: params[a]['ca_out'] for a in params}
    comps = evaluate({a: q1[a] for a in EXPECTED if not a.startswith('mf') and a != 'ca200_half'},
                     {a: q2[a] for a in EXPECTED if not a.startswith('mf') and a != 'ca200_half'}, ca_out)
    descriptive = dict(
        stochastic_over_meanfield_ca200=stats(q1['ca200'])['mean'] / q1['mf_ca200'][0],
        stochastic_over_meanfield_egta10=stats(q1['egta10'])['mean'] / q1['mf_egta10'][0],
        meanfield_egta_inhibition=1 - q1['mf_egta10'][0] / q1['mf_ca200'][0],
        peak_open_mean={a: stats(peaks[a])['mean'] for a in ('ca100', 'ca200')},
        q1_stats={a: stats(v) for a, v in q1.items()})
    report = dict(scope='conditional model verification against one experimental measurement; not biological validation',
                  experimental_reference='Nakamura et al. 2015: 10 mM EGTA inhibits P14 calyx EPSCs by 56%',
                  convergence=dict(meanfield=conv_mf, stochastic_z=z), converged=converged, components=comps,
                  descriptive=descriptive, primary_status=status(comps, converged, True))
    (root / 'analysis.json').write_text(json.dumps(report, indent=2, allow_nan=False) + '\n', encoding='utf-8')
    print('PRIMARY:', report['primary_status'])
    print('COMPONENTS:', {k: v for k, v in comps.items() if k != 'mean_Q1'})
    print('DESCRIPTIVE:', {k: v for k, v in descriptive.items() if k != 'q1_stats'})
    print('CONVERGENCE:', report['convergence'])
    require(converged, 'convergence failed; report preserved')
    return report


if __name__ == '__main__':
    validate(sys.argv[1])
