"""Independent validator for study J (v0.28, calyx spike).

Written only from docs/science-superpowers/preregistrations/v0.28-calyx-spike.md
and the channel equations of the stage-1 reading notes (Yang 2014 Na 5-state,
Kv3/Kv1 6-state, Borst & Sakmann 1998 Ca m^2). It does not use the Rust code.

Usage: python reference/validate_calyx_spike.py <dir>
Reads <dir>/arms.csv and <dir>/imposed.csv, writes <dir>/analysis.json.
Exit 0 if the Rust/Python cross-validation agrees (results may be negative),
1 on a Rust/Python discrepancy or malformed input.

Pure Python (no numpy). SI units everywhere except inside the rate formulas,
which take V in mV and give ms^-1 (converted to s^-1 here).
"""
import csv
import json
import math
import os
import sys
import time

F = 96485.33212        # C/mol
R = 8.314462618        # J/(mol K)
T_MODEL = 295.15       # 22 C
TOL = 0.01             # 1 % relative

# Concentrations during the AP (mM = mol/m^3)
K_IN, K_OUT = 150.0, 2.5
NA_IN, NA_OUT = 4.0, 153.25

# Ca channel (Borst & Sakmann 1998)
G_CA = 48.9e-9
E_CA = 43.9e-3

C_BASE = 16.7e-12
C_CAP20 = 20e-12
G_REST_TOTAL = 1.0 / 191e6
K_TOTAL_SCALE = (13.6 + 6.2 + 2.7) / (13.6 + 6.2)

T_STIM = 1e-3
STIM_DUR = 0.1e-3
T_END = 6e-3
DT = 1e-8
DT_HALF = 5e-9
AHP_WINDOW = 2e-3

# Rate constants: (a in ms^-1, scale in mV) for k = a*exp(V/scale)
NA_RATES = {
    'alpha': (48.9, 128.4), 'beta': (1.46, -8.9),
    'gamma': (392.8, 36.0), 'delta': (0.73, -15.5),
    'theta': (7.8, 35.9),    # O -> I
    'eps': (0.01, -18.0),    # I -> O
}
KV3 = {'a': 1.097, 'b': 57.404, 'c': 0.794, 'd': 79.264, 'gamma': 33.750, 'delta': 74.360}
KV1 = {'a': 1.204, 'b': 37.574, 'c': 0.360, 'd': 230.0, 'gamma': 245.488, 'delta': 132.566}
CA_RATES = {'alpha': (1.78, 23.3), 'beta': (0.14, -15.0)}

# Template of Borst & Sakmann 1998
TPL_REST = -80e-3
TPL_PEAK = 36e-3
TPL_HW = 0.49e-3
TPL_SLOPE = 654.0
TPL_T0 = 1e-3
TPL_TEND = TPL_T0 + 3e-3

# Decision windows (inclusive)
J1_HW = {'supported': (159e-6, 223e-6), 'same_order': (95.5e-6, 382e-6)}
J2_AMP = {'supported': (118e-3, 134e-3)}          # no factor-2 window registered
J2_DVDT = {'supported': (1068.0, 1148.0), 'same_order': (554.0, 2216.0)}
J3_WIN = {'ica_peak_a': (-3.37e-9, -1.63e-9), 'ica_fwhm_s': (0.27e-3, 0.45e-3),
          'ica_charge_c': (0.48e-12, 1.36e-12)}

ARMS_COLS = ['arm', 'dt_s', 'capacitance_f', 'rest_v', 'p_na_m3_s', 'p_kv3_m3_s', 'p_kv1_m3_s',
             'g_channels_rest_s', 'g_leak_s', 'e_leak_v', 'i_hold_a', 'threshold_a', 'stim_a', 'v0_v',
             'vmax_v', 'amplitude_v', 'half_width_s', 'dvdt_max_v_s', 'ahp_min_v', 'ica_peak_a',
             'ica_fwhm_s', 'ica_charge_c', 'ica_delay_s']
ARMS_ROWS = {'base': DT, 'cap20': DT, 'rest88': DT, 'ktotal': DT, 'base_half': DT_HALF}
IMPOSED_COLS = ['shape', 'dt_s', 'ica_peak_a', 'ica_fwhm_s', 'ica_charge_c']
IMPOSED_ROWS = [('cosine', DT), ('cosine', DT_HALF), ('linear', DT)]


class InputError(Exception):
    pass


# ---------------------------------------------------------------- physics
def ghk_factor(v, c_in, c_out, temp):
    """GHK current per unit permeability (A per m^3/s). Positive = outward."""
    u = F * v / (R * temp)
    e = math.exp(-u)
    if abs(u) < 1e-6:
        x = 1.0 + u / 2.0 + u * u / 12.0
    else:
        x = u / (1.0 - e)
    return F * x * (c_in - c_out * e)


def nernst(c_in, c_out, temp):
    return R * temp / F * math.log(c_out / c_in)


def na_rates(v):
    vm = v * 1e3
    return tuple(1e3 * a * math.exp(vm / s) for a, s in
                 (NA_RATES[k] for k in ('alpha', 'beta', 'gamma', 'delta', 'theta', 'eps')))


def kv_rates(v, p):
    vm = v * 1e3
    return (1e3 * p['a'] * math.exp(vm / p['b']), 1e3 * p['c'] * math.exp(-vm / p['d']),
            1e3 * p['gamma'], 1e3 * p['delta'])


def ca_rates(v):
    vm = v * 1e3
    a, sa = CA_RATES['alpha']
    b, sb = CA_RATES['beta']
    return 1e3 * a * math.exp(vm / sa), 1e3 * b * math.exp(vm / sb)


def na_ss(v):
    """Steady state of C1-C2-C3-O-I by detailed balance (linear chain)."""
    a, b, g, d, th, ep = na_rates(v)
    w = [1.0]
    w.append(w[-1] * 2 * a / b)
    w.append(w[-1] * a / (2 * b))
    w.append(w[-1] * g / d)
    w.append(w[-1] * th / ep)
    s = sum(w)
    return [x / s for x in w]


def kv_ss(v, p):
    a, b, g, d = kv_rates(v, p)
    w = [1.0]
    for k in range(4):
        w.append(w[-1] * (4 - k) * a / ((k + 1) * b))
    w.append(w[-1] * g / d)
    s = sum(w)
    return [x / s for x in w]


def m_inf(v):
    a, b = ca_rates(v)
    return a / (a + b)


def na_deriv(y, r):
    a, b, g, d, th, ep = r
    c1, c2, c3, o, i = y
    return (-2 * a * c1 + b * c2,
            2 * a * c1 - (a + b) * c2 + 2 * b * c3,
            a * c2 - (2 * b + g) * c3 + d * o,
            g * c3 - (d + th) * o + ep * i,
            th * o - ep * i)


def kv_deriv(y, r):
    a, b, g, d = r
    c0, c1, c2, c3, c4, o = y
    return (-4 * a * c0 + b * c1,
            4 * a * c0 - (3 * a + b) * c1 + 2 * b * c2,
            3 * a * c1 - (2 * a + 2 * b) * c2 + 3 * b * c3,
            2 * a * c2 - (a + 3 * b) * c3 + 4 * b * c4,
            a * c3 - (4 * b + g) * c4 + d * o,
            g * c4 - d * o)


def _rk4_const(f, y, r, h, n, observe):
    """RK4 at fixed voltage (rates r constant); observe(i, y) after each step."""
    h2 = h / 2
    for i in range(1, n + 1):
        k1 = f(y, r)
        k2 = f([a + h2 * b for a, b in zip(y, k1)], r)
        k3 = f([a + h2 * b for a, b in zip(y, k2)], r)
        k4 = f([a + h * b for a, b in zip(y, k3)], r)
        y = [a + h / 6 * (p + 2 * q + 2 * s + t) for a, p, q, s, t in zip(y, k1, k2, k3, k4)]
        observe(i, y)
    return y


CAL_DT = 1e-7   # step for the constant-voltage calibration protocols (linear ODE, smooth)


def calibrate_na(dt=CAL_DT):
    """P_Na: from steady state at -100 mV, step to -30 mV; peak O within 10 ms -> 12.2 nA."""
    y = na_ss(-100e-3)
    best = [y[3], 0.0]

    def obs(i, s):
        if s[3] > best[0]:
            best[0], best[1] = s[3], i * dt
    _rk4_const(na_deriv, y, na_rates(-30e-3), dt, int(round(10e-3 / dt)), obs)
    ghk = ghk_factor(-30e-3, 10.0, 153.25, 296.15)
    return {'p': -12.2e-9 / (best[0] * ghk), 'o_peak': best[0], 't_peak_s': best[1], 'ghk': ghk}


def calibrate_kv(p, current, dt=CAL_DT):
    """P_Kv: step -80 -> +47 mV, O at 10 ms, K 32.5/2.5 mM, 26 C."""
    y = _rk4_const(kv_deriv, kv_ss(-80e-3, p), kv_rates(47e-3, p), dt, int(round(10e-3 / dt)),
                   lambda i, s: None)
    ghk = ghk_factor(47e-3, 32.5, 2.5, 299.15)
    return {'p': current / (y[5] * ghk), 'o_10ms': y[5], 'ghk': ghk}


def i_channels_ss(v, p_na, p_kv3, p_kv1):
    o_na = na_ss(v)[3]
    o3 = kv_ss(v, KV3)[5]
    o1 = kv_ss(v, KV1)[5]
    m = m_inf(v)
    return (p_na * o_na * ghk_factor(v, NA_IN, NA_OUT, T_MODEL)
            + (p_kv3 * o3 + p_kv1 * o1) * ghk_factor(v, K_IN, K_OUT, T_MODEL)
            + G_CA * m * m * (v - E_CA))


def arm_spec(arm):
    spec = {'capacitance_f': C_BASE, 'rest_v': -80e-3, 'k_scale': 1.0}
    if arm == 'cap20':
        spec['capacitance_f'] = C_CAP20
    elif arm == 'rest88':
        spec['rest_v'] = -88e-3
    elif arm == 'ktotal':
        spec['k_scale'] = K_TOTAL_SCALE
    elif arm not in ('base', 'base_half'):
        raise InputError('unknown arm %r' % arm)
    return spec


def arm_parameters(arm, cal):
    spec = arm_spec(arm)
    p_na = cal['na']['p']
    p_kv3 = cal['kv3']['p'] * spec['k_scale']
    p_kv1 = cal['kv1']['p'] * spec['k_scale']
    vr = spec['rest_v']
    dv = 0.1e-3
    g_can = (i_channels_ss(vr + dv, p_na, p_kv3, p_kv1) - i_channels_ss(vr - dv, p_na, p_kv3, p_kv1)) / (2 * dv)
    i_rest = i_channels_ss(vr, p_na, p_kv3, p_kv1)
    g_leak = G_REST_TOTAL - g_can
    out = {'capacitance_f': spec['capacitance_f'], 'rest_v': vr, 'p_na_m3_s': p_na,
           'p_kv3_m3_s': p_kv3, 'p_kv1_m3_s': p_kv1, 'g_channels_rest_s': g_can,
           'i_channels_rest_a': i_rest}
    if g_leak > 0:
        out.update(g_leak_s=g_leak, e_leak_v=vr + i_rest / g_leak, i_hold_a=0.0, design_incoherence=False)
    else:
        # injected holding current that cancels the channel current at rest
        out.update(g_leak_s=0.0, e_leak_v=float('nan'), i_hold_a=i_rest, design_incoherence=True)
    return out


def calibrate(dt=CAL_DT):
    return {'na': calibrate_na(dt), 'kv3': calibrate_kv(KV3, 13.6e-9, dt), 'kv1': calibrate_kv(KV1, 6.2e-9, dt)}


# ---------------------------------------------------------------- AP model
def initial_state(vr):
    return [vr] + na_ss(vr) + kv_ss(vr, KV3) + kv_ss(vr, KV1) + [m_inf(vr)]


def make_rhs(par):
    exp = math.exp
    cap = par['capacitance_f']
    p_na, p_kv3, p_kv1 = par['p_na_m3_s'], par['p_kv3_m3_s'], par['p_kv1_m3_s']
    g_l = par['g_leak_s']
    e_l = par['e_leak_v'] if g_l > 0 else 0.0
    i_hold = par['i_hold_a']
    fr = F / (R * T_MODEL)
    na = [(1e3 * NA_RATES[k][0], 1.0 / NA_RATES[k][1]) for k in ('alpha', 'beta', 'gamma', 'delta', 'theta', 'eps')]
    (na_a, na_sa), (na_b, na_sb), (na_g, na_sg), (na_d, na_sd), (na_t, na_st), (na_e, na_se) = na
    k3a, k3sa, k3b, k3sb = 1e3 * KV3['a'], 1.0 / KV3['b'], 1e3 * KV3['c'], -1.0 / KV3['d']
    k3g, k3d = 1e3 * KV3['gamma'], 1e3 * KV3['delta']
    k1a, k1sa, k1b, k1sb = 1e3 * KV1['a'], 1.0 / KV1['b'], 1e3 * KV1['c'], -1.0 / KV1['d']
    k1g, k1d = 1e3 * KV1['gamma'], 1e3 * KV1['delta']
    caa, casa = 1e3 * CA_RATES['alpha'][0], 1.0 / CA_RATES['alpha'][1]
    cab, casb = 1e3 * CA_RATES['beta'][0], 1.0 / CA_RATES['beta'][1]

    def rhs(y, i_stim):
        (v, n1, n2, n3, no, ni, a0, a1, a2, a3, a4, ao, b0, b1, b2, b3, b4, bo, m) = y
        vm = v * 1e3
        a = na_a * exp(vm * na_sa)
        b = na_b * exp(vm * na_sb)
        g = na_g * exp(vm * na_sg)
        d = na_d * exp(vm * na_sd)
        th = na_t * exp(vm * na_st)
        ep = na_e * exp(vm * na_se)
        al3 = k3a * exp(vm * k3sa)
        be3 = k3b * exp(vm * k3sb)
        al1 = k1a * exp(vm * k1sa)
        be1 = k1b * exp(vm * k1sb)
        am = caa * exp(vm * casa)
        bm = cab * exp(vm * casb)
        u = fr * v
        e = exp(-u)
        if -1e-6 < u < 1e-6:
            x = F * (1.0 + 0.5 * u + u * u / 12.0)
        else:
            x = F * u / (1.0 - e)
        i_ca = G_CA * m * m * (v - E_CA)
        i_ion = (p_na * no * x * (NA_IN - NA_OUT * e) + (p_kv3 * ao + p_kv1 * bo) * x * (K_IN - K_OUT * e)
                 + i_ca + g_l * (v - e_l))
        return (
            (i_stim + i_hold - i_ion) / cap,
            -2 * a * n1 + b * n2,
            2 * a * n1 - (a + b) * n2 + 2 * b * n3,
            a * n2 - (2 * b + g) * n3 + d * no,
            g * n3 - (d + th) * no + ep * ni,
            th * no - ep * ni,
            -4 * al3 * a0 + be3 * a1,
            4 * al3 * a0 - (3 * al3 + be3) * a1 + 2 * be3 * a2,
            3 * al3 * a1 - (2 * al3 + 2 * be3) * a2 + 3 * be3 * a3,
            2 * al3 * a2 - (al3 + 3 * be3) * a3 + 4 * be3 * a4,
            al3 * a3 - (4 * be3 + k3g) * a4 + k3d * ao,
            k3g * a4 - k3d * ao,
            -4 * al1 * b0 + be1 * b1,
            4 * al1 * b0 - (3 * al1 + be1) * b1 + 2 * be1 * b2,
            3 * al1 * b1 - (2 * al1 + 2 * be1) * b2 + 3 * be1 * b3,
            2 * al1 * b2 - (al1 + 3 * be1) * b3 + 4 * be1 * b4,
            al1 * b3 - (4 * be1 + k1g) * b4 + k1d * bo,
            k1g * b4 - k1d * bo,
            am * (1.0 - m) - bm * m,
        )
    return rhs


def simulate_ap(par, stim, dt=DT, t_end=T_END, stop_above=None):
    """Fixed-step RK4. Stimulus is on for the whole steps [t_stim, t_stim+0.1 ms).
    Returns dict with V and ICa sampled on the grid t = i*dt and max dV/dt (exact RHS at grid points)."""
    rhs = make_rhs(par)
    y = initial_state(par['rest_v'])
    n = int(round(t_end / dt))
    on0 = int(round(T_STIM / dt))
    on1 = int(round((T_STIM + STIM_DUR) / dt))
    h2, h6 = dt / 2, dt / 6
    vs = [y[0]]
    icas = [G_CA * y[18] * y[18] * (y[0] - E_CA)]
    dvdt_max = -float('inf')
    for i in range(n):
        s = stim if on0 <= i < on1 else 0.0
        k1 = rhs(y, s)
        if k1[0] > dvdt_max:
            dvdt_max = k1[0]
        k2 = rhs([p + h2 * q for p, q in zip(y, k1)], s)
        k3 = rhs([p + h2 * q for p, q in zip(y, k2)], s)
        k4 = rhs([p + dt * q for p, q in zip(y, k3)], s)
        y = [p + h6 * (q1 + 2 * q2 + 2 * q3 + q4) for p, q1, q2, q3, q4 in zip(y, k1, k2, k3, k4)]
        vs.append(y[0])
        icas.append(G_CA * y[18] * y[18] * (y[0] - E_CA))
        if stop_above is not None and y[0] > stop_above:
            break
    k1 = rhs(y, 0.0)
    dvdt_max = max(dvdt_max, k1[0])
    return {'v': vs, 'ica': icas, 'dt': dt, 'dvdt_max': dvdt_max, 'i_stim_start': on0}


def crosses_zero(par, stim, dt=DT):
    r = simulate_ap(par, stim, dt=dt, stop_above=0.0)
    return max(r['v']) > 0.0


# ---------------------------------------------------------------- measures
def _interp(t0, y0, y1, level, dt):
    return t0 + dt * (level - y0) / (y1 - y0)


def width_at(y, dt, ipk, level, above=True):
    """Width between the crossings of `level` around index ipk (linear interpolation).
    above=True: signal is above level near the peak."""
    sgn = 1.0 if above else -1.0
    i = ipk
    while i > 0 and sgn * (y[i - 1] - level) >= 0:
        i -= 1
    if i == 0:
        return float('nan')
    t_up = _interp((i - 1) * dt, y[i - 1], y[i], level, dt)
    j = ipk
    n = len(y)
    while j < n - 1 and sgn * (y[j + 1] - level) >= 0:
        j += 1
    if j == n - 1:
        return float('nan')
    t_dn = _interp(j * dt, y[j], y[j + 1], level, dt)
    return t_dn - t_up


def ap_measures(v, dt, i_stim_start, dvdt_max=None):
    v0 = v[i_stim_start]
    ipk = max(range(len(v)), key=v.__getitem__)
    vmax = v[ipk]
    amp = vmax - v0
    hw = width_at(v, dt, ipk, v0 + amp / 2)
    if dvdt_max is None:
        dvdt_max = max((v[k + 1] - v[k]) / dt for k in range(len(v) - 1))
    jend = min(len(v), ipk + int(round(AHP_WINDOW / dt)) + 1)
    ahp = min(v[ipk + 1:jend]) if jend > ipk + 1 else float('nan')
    return {'v0_v': v0, 'vmax_v': vmax, 'amplitude_v': amp, 'half_width_s': hw,
            'dvdt_max_v_s': dvdt_max, 'ahp_min_v': ahp, 't_peak_s': ipk * dt}


def ica_measures(ica, dt):
    ipk = min(range(len(ica)), key=ica.__getitem__)
    peak = ica[ipk]
    fwhm = width_at(ica, dt, ipk, peak / 2, above=False)
    charge = sum(abs(ica[k]) + abs(ica[k + 1]) for k in range(len(ica) - 1)) * dt / 2
    return {'ica_peak_a': peak, 'ica_fwhm_s': fwhm, 'ica_charge_c': charge, 't_peak_s': ipk * dt}


# ---------------------------------------------------------------- template (J3)
def template_durations(shape):
    if shape == 'cosine':
        tr = math.pi * (TPL_PEAK - TPL_REST) / (2 * TPL_SLOPE)
    elif shape == 'linear':
        tr = (TPL_PEAK - TPL_REST) / TPL_SLOPE
    else:
        raise ValueError(shape)
    return tr, 2 * TPL_HW - tr


def template(shape):
    tr, td = template_durations(shape)
    amp = TPL_PEAK - TPL_REST
    t0 = TPL_T0
    if shape == 'cosine':
        def v(t):
            s = t - t0
            if s <= 0:
                return TPL_REST
            if s < tr:
                return TPL_REST + amp * 0.5 * (1 - math.cos(math.pi * s / tr))
            s -= tr
            if s < td:
                return TPL_PEAK - amp * 0.5 * (1 - math.cos(math.pi * s / td))
            return TPL_REST
    else:
        def v(t):
            s = t - t0
            if s <= 0:
                return TPL_REST
            if s < tr:
                return TPL_REST + amp * s / tr
            s -= tr
            if s < td:
                return TPL_PEAK - amp * s / td
            return TPL_REST
    return v


def imposed_ica(shape, dt=DT):
    vt = template(shape)
    exp = math.exp
    caa, casa = 1e3 * CA_RATES['alpha'][0], 1e3 / CA_RATES['alpha'][1]
    cab, casb = 1e3 * CA_RATES['beta'][0], 1e3 / CA_RATES['beta'][1]

    def f(m, v):
        return caa * exp(v * casa) * (1 - m) - cab * exp(v * casb) * m
    m = m_inf(TPL_REST)
    n = int(round(TPL_TEND / dt))
    out = [G_CA * m * m * (TPL_REST - E_CA)]
    for i in range(n):
        t = i * dt
        va, vb, vc = vt(t), vt(t + dt / 2), vt(t + dt)
        k1 = f(m, va)
        k2 = f(m + dt / 2 * k1, vb)
        k3 = f(m + dt / 2 * k2, vb)
        k4 = f(m + dt * k3, vc)
        m += dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        out.append(G_CA * m * m * (vc - E_CA))
    return out


# ---------------------------------------------------------------- decisions
def classify(value, windows):
    if value is None or not math.isfinite(value):
        return 'not_supported'
    for label in ('supported', 'same_order'):
        if label in windows:
            lo, hi = windows[label]
            if lo <= value <= hi:
                return label
    return 'not_supported'


def classify_j3(vals):
    inside = {k: (vals.get(k) is not None and math.isfinite(vals[k]) and lo <= vals[k] <= hi)
              for k, (lo, hi) in J3_WIN.items()}
    return ('supported' if all(inside.values()) else 'not_supported'), inside


def rel_diff(a, b):
    if a == b:
        return 0.0
    if not (math.isfinite(a) and math.isfinite(b)):
        return float('inf')
    return abs(a - b) / max(abs(b), 1e-300)


ABS_FLOOR = {'ica_delay_s': 1e-7, 'g_leak_s': 1e-13, 'i_hold_a': 1e-14, 'e_leak_v': 1e-5}


def compare(name, rust, py, tol=TOL):
    d = rel_diff(py, rust)
    ok = d <= tol or (math.isfinite(rust) and math.isfinite(py) and abs(py - rust) <= ABS_FLOOR.get(name.split('.')[-1], 0.0))
    return {'field': name, 'rust': rust, 'python': py, 'rel_diff': d, 'ok': bool(ok)}


# ---------------------------------------------------------------- IO
def _num(s):
    s = s.strip()
    if s == '' or s.lower() == 'nan':
        return float('nan')
    return float(s)


def read_arms(path):
    if not os.path.isfile(path):
        raise InputError('missing file %s' % path)
    with open(path, newline='') as fh:
        rows = list(csv.reader(fh))
    if not rows:
        raise InputError('empty %s' % path)
    head = [h.strip() for h in rows[0]]
    missing = [c for c in ARMS_COLS if c not in head]
    if missing:
        raise InputError('arms.csv missing columns: %s' % ', '.join(missing))
    out = {}
    for r in rows[1:]:
        if not r or all(not x.strip() for x in r):
            continue
        if len(r) != len(head):
            raise InputError('arms.csv row has %d fields, header has %d' % (len(r), len(head)))
        rec = dict(zip(head, r))
        arm = rec['arm'].strip()
        if arm in out:
            raise InputError('duplicate arm %s' % arm)
        try:
            out[arm] = {c: _num(rec[c]) for c in ARMS_COLS if c != 'arm'}
        except ValueError as e:
            raise InputError('arms.csv non-numeric value in arm %s: %s' % (arm, e))
    for arm, dt in ARMS_ROWS.items():
        if arm not in out:
            raise InputError('arms.csv missing arm %s' % arm)
        if rel_diff(out[arm]['dt_s'], dt) > 1e-6:
            raise InputError('arms.csv arm %s has dt %g, expected %g' % (arm, out[arm]['dt_s'], dt))
        for c in ARMS_COLS[1:]:
            if c == 'e_leak_v':
                continue
            if not math.isfinite(out[arm][c]):
                raise InputError('arms.csv arm %s column %s is not finite' % (arm, c))
    return out


def read_imposed(path):
    if not os.path.isfile(path):
        raise InputError('missing file %s' % path)
    with open(path, newline='') as fh:
        rows = list(csv.reader(fh))
    if not rows:
        raise InputError('empty %s' % path)
    head = [h.strip() for h in rows[0]]
    missing = [c for c in IMPOSED_COLS if c not in head]
    if missing:
        raise InputError('imposed.csv missing columns: %s' % ', '.join(missing))
    recs = []
    for r in rows[1:]:
        if not r or all(not x.strip() for x in r):
            continue
        if len(r) != len(head):
            raise InputError('imposed.csv row has %d fields, header has %d' % (len(r), len(head)))
        rec = dict(zip(head, r))
        try:
            vals = {c: _num(rec[c]) for c in IMPOSED_COLS if c != 'shape'}
        except ValueError as e:
            raise InputError('imposed.csv non-numeric value: %s' % e)
        recs.append((rec['shape'].strip(), vals))
    out = {}
    for shape, dt in IMPOSED_ROWS:
        found = [v for s, v in recs if s == shape and rel_diff(v['dt_s'], dt) <= 1e-6]
        if len(found) != 1:
            raise InputError('imposed.csv needs exactly one row %s dt=%g (found %d)' % (shape, dt, len(found)))
        for c in IMPOSED_COLS[1:]:
            if not math.isfinite(found[0][c]):
                raise InputError('imposed.csv %s dt=%g column %s not finite' % (shape, dt, c))
        out[(shape, dt)] = found[0]
    return out


# ---------------------------------------------------------------- validation
def check_parameters(arms, cal):
    """Part (a). Returns (python values per arm, comparison list)."""
    comps, py = [], {}
    for arm in ARMS_ROWS:
        p = arm_parameters(arm, cal)
        py[arm] = p
        r = arms[arm]
        for c in ('capacitance_f', 'rest_v', 'p_na_m3_s', 'p_kv3_m3_s', 'p_kv1_m3_s', 'g_channels_rest_s', 'g_leak_s'):
            comps.append(compare('%s.%s' % (arm, c), r[c], p[c]))
        if p['design_incoherence']:
            comps.append(compare('%s.i_hold_a' % arm, r['i_hold_a'], p['i_hold_a']))
            comps.append({'field': '%s.e_leak_v' % arm, 'rust': r['e_leak_v'], 'python': None,
                          'rel_diff': 0.0, 'ok': not math.isfinite(r['e_leak_v'])})
        else:
            comps.append(compare('%s.e_leak_v' % arm, r['e_leak_v'], p['e_leak_v']))
            comps.append({'field': '%s.i_hold_a' % arm, 'rust': r['i_hold_a'], 'python': 0.0,
                          'rel_diff': abs(r['i_hold_a']), 'ok': r['i_hold_a'] == 0.0})
    return py, comps


def check_base_ap(arms, params, check_threshold=True):
    """Part (b)."""
    comps = []
    base = arms['base']
    thr, stim = base['threshold_a'], base['stim_a']
    comps.append({'field': 'base.stim_a == 1.5*threshold_a', 'rust': stim, 'python': 1.5 * thr,
                  'rel_diff': rel_diff(stim, 1.5 * thr), 'ok': rel_diff(stim, 1.5 * thr) <= 1e-4})
    par = params['base']
    sim = simulate_ap(par, stim, DT)
    m = ap_measures(sim['v'], DT, sim['i_stim_start'], sim['dvdt_max'])
    q = ica_measures(sim['ica'], DT)
    m.update({k: q[k] for k in ('ica_peak_a', 'ica_fwhm_s', 'ica_charge_c')})
    m['ica_delay_s'] = q['t_peak_s'] - m['t_peak_s']
    for c in ('v0_v', 'vmax_v', 'amplitude_v', 'half_width_s', 'dvdt_max_v_s', 'ahp_min_v',
              'ica_peak_a', 'ica_fwhm_s', 'ica_charge_c', 'ica_delay_s'):
        comps.append(compare('base.' + c, base[c], m[c]))
    if check_threshold:
        # threshold bracket at +/-1 %: below must not cross 0 mV, above must
        lo = crosses_zero(par, thr * (1 - TOL))
        hi = crosses_zero(par, thr * (1 + TOL))
        comps.append({'field': 'base.threshold_a bracket (0.99x no spike, 1.01x spike)', 'rust': thr,
                      'python': {'spike_at_0.99': lo, 'spike_at_1.01': hi}, 'rel_diff': None,
                      'ok': (not lo) and hi})
    return m, comps


def check_imposed(imposed):
    """Part (c)."""
    comps, py = [], {}
    for shape in ('cosine', 'linear'):
        q = ica_measures(imposed_ica(shape, DT), DT)
        py[shape] = q
        r = imposed[(shape, DT)]
        for c in ('ica_peak_a', 'ica_fwhm_s', 'ica_charge_c'):
            comps.append(compare('imposed.%s.%s' % (shape, c), r[c], q[c]))
    return py, comps


def decide(arms, imposed, cross_ok, py_base=None, py_imp=None):
    """Part (d): registered decision rules, applied to the Rust primary outputs."""
    b, bh = arms['base'], arms['base_half']
    c8, c9 = imposed[('cosine', DT)], imposed[('cosine', DT_HALF)]
    step = []
    for c in ('half_width_s', 'amplitude_v', 'dvdt_max_v_s'):
        d = rel_diff(bh[c], b[c])
        step.append({'measure': 'base.' + c, 'dt_1e-8': b[c], 'dt_5e-9': bh[c], 'rel_change': d, 'ok': d <= TOL})
    for c in ('ica_peak_a', 'ica_fwhm_s', 'ica_charge_c'):
        d = rel_diff(c9[c], c8[c])
        step.append({'measure': 'imposed.cosine.' + c, 'dt_1e-8': c8[c], 'dt_5e-9': c9[c], 'rel_change': d, 'ok': d <= TOL})
    step_ok = all(s['ok'] for s in step)
    reasons = []
    if not step_ok:
        reasons.append('step halving changes a J1-J3 measure by more than 1 %')
    if not cross_ok:
        reasons.append('Python validator differs from Rust by more than 1 %')
    unverified = bool(reasons)

    j3_vals = {k: c8[k] for k in J3_WIN}
    raw = {
        'J1_half_width': (b['half_width_s'], J1_HW, classify(b['half_width_s'], J1_HW)),
        'J2_amplitude': (b['amplitude_v'], J2_AMP, classify(b['amplitude_v'], J2_AMP)),
        'J2_dvdt_max': (b['dvdt_max_v_s'], J2_DVDT, classify(b['dvdt_max_v_s'], J2_DVDT)),
    }
    out = {}
    for k, (val, win, st) in raw.items():
        out[k] = {'value': val, 'windows': {w: list(v) for w, v in win.items()}, 'status_by_window': st,
                  'status': 'unverified' if unverified else st}
        if py_base is not None:
            key = {'J1_half_width': 'half_width_s', 'J2_amplitude': 'amplitude_v', 'J2_dvdt_max': 'dvdt_max_v_s'}[k]
            out[k]['python_value'] = py_base[key]
            out[k]['python_status_by_window'] = classify(py_base[key], win)
    j3_st, inside = classify_j3(j3_vals)
    out['J3_imposed_cosine'] = {'values': j3_vals, 'windows': {k: list(v) for k, v in J3_WIN.items()},
                                'inside': inside, 'status_by_window': j3_st,
                                'status': 'unverified' if unverified else j3_st}
    if py_imp is not None:
        pv = {k: py_imp['cosine'][k] for k in J3_WIN}
        out['J3_imposed_cosine']['python_values'] = pv
        out['J3_imposed_cosine']['python_status_by_window'] = classify_j3(pv)[0]
    validity = {'step_halving': step, 'step_halving_ok': step_ok, 'cross_validation_ok': cross_ok,
                'unverified': unverified, 'reasons': reasons}
    return out, validity


def validate(d, run_dynamics=True, check_threshold=True, cal=None):
    """Returns (exit_code, analysis dict). Writes nothing.
    run_dynamics=False checks only files and part (a) (used by the unit tests)."""
    t_start = time.time()
    analysis = {'study': 'J v0.28 calyx spike', 'dir': d, 'tolerance_rel': TOL}
    try:
        arms = read_arms(os.path.join(d, 'arms.csv'))
        imposed = read_imposed(os.path.join(d, 'imposed.csv'))
    except InputError as e:
        analysis['error'] = str(e)
        return 1, analysis
    if cal is None:
        cal = calibrate()
    analysis['calibration'] = cal
    params, comps = check_parameters(arms, cal)
    analysis['python_parameters'] = params
    py_base = py_imp = None
    if run_dynamics:
        py_base, c2 = check_base_ap(arms, params, check_threshold)
        py_imp, c3 = check_imposed(imposed)
        comps += c2 + c3
        analysis['python_base_ap'] = py_base
        analysis['python_imposed'] = py_imp
    analysis['comparisons'] = comps
    disc = [c for c in comps if not c['ok']]
    analysis['discrepancies'] = disc
    cross_ok = not disc and run_dynamics
    judgments, validity = decide(arms, imposed, cross_ok, py_base, py_imp)
    if not run_dynamics:
        validity['reasons'].append('dynamics not re-run (parameters only)')
    analysis['judgments'] = judgments
    analysis['validity'] = validity
    analysis['descriptive'] = {arm: arms[arm] for arm in ARMS_ROWS}
    analysis['runtime_s'] = time.time() - t_start
    return (0 if not disc else 1), analysis


def _clean(o):
    if isinstance(o, float):
        return o if math.isfinite(o) else None
    if isinstance(o, dict):
        return {str(k): _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    return o


def summary(code, a):
    lines = []
    if 'error' in a:
        return 'MALFORMED INPUT: %s' % a['error']
    for k, j in a.get('judgments', {}).items():
        val = j.get('value', j.get('values'))
        lines.append('%-18s %-14s (by window: %s) value=%s' % (k, j['status'], j['status_by_window'], val))
    v = a['validity']
    lines.append('step halving ok: %s; cross-validation ok: %s' % (v['step_halving_ok'], v['cross_validation_ok']))
    for c in a['discrepancies']:
        lines.append('DISCREPANCY %s: rust=%s python=%s rel=%s' % (c['field'], c['rust'], c['python'], c['rel_diff']))
    lines.append('comparisons: %d, discrepancies: %d, runtime %.1f s' % (
        len(a['comparisons']), len(a['discrepancies']), a.get('runtime_s', 0)))
    lines.append('exit %d' % code)
    return '\n'.join(lines)


def main(argv):
    if len(argv) != 2:
        print('usage: python reference/validate_calyx_spike.py <dir>')
        return 1
    d = argv[1]
    code, a = validate(d)
    a['exit_code'] = code
    if os.path.isdir(d):
        with open(os.path.join(d, 'analysis.json'), 'w') as fh:
            json.dump(_clean(a), fh, indent=2)
    print(summary(code, a))
    return code


if __name__ == '__main__':
    sys.exit(main(sys.argv))
