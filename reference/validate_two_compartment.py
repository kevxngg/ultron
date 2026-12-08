"""Independent validator for study K (v0.28, two-compartment calyx spike).

Written only from the frozen preregistration
docs/science-superpowers/preregistrations/v0.28-two-compartment-spike.md
(plus the study J preregistration and its Python validator,
reference/validate_calyx_spike.py, for the Yang 2014 Na 5-state chain, GHK,
the Borst & Sakmann Ca m^2 channel and the ionic conditions). No Rust code was
read to write this file.

Usage:
    python reference/validate_two_compartment.py <dir> [--jobs N] [--dt-grid S] [--reuse-python] [--central-only]

    --central-only computes only central and central_half (the validity
    cross-check of the registration); the grid and arms are then compared
    with nothing and the Python K3 counts only central. Used in CI.

Always writes <dir>/python_results.json (Python's own model, calibrations,
measures and K1-K3 decisions). If <dir>/summary.csv exists (columns
config,key,value written by the Rust example), it also writes
<dir>/analysis.json with the cross-validation (1 % rule), the Rust step-halving
check and the registered decisions K1-K3 applied to the Rust outputs.
Exit 0 if there is no summary.csv or if Rust and Python agree; 1 on a
discrepancy or malformed input. Pure Python (standard library only).

Model (SI units; rate formulas take mV and give ms^-1, converted here)
---------------------------------------------------------------------
H (heminode): Yang 2014 Na 5-state (as in J), INaP (G_P p (V - E_Na)),
    Kv1 (P w GHK_K), leak.  C (calyx): Kv3 (P n^3 GHK_K), Ca m^2, leak.
    C_H dV_H/dt = -I_ion,H - (V_H - V_C)/R_ax + I_stim
    C_C dV_C/dt = -I_ion,C + (V_H - V_C)/R_ax
State order: V_H, Na C1 C2 C3 O I, p, w, V_C, n, m.

Ambiguities of the registry and how they are resolved here (also listed in
AMBIGUITIES, which is copied into the JSON outputs)
-----------------------------------------------------------------------------
A1  Calibration rise times (kappa3, kappa1) are first-order gates at fixed V,
    so the 10-90 % rise has a closed form; kappa is found by bisection on that
    closed form (registry: "bisection") and checked against an RK4 simulation
    at dt = 1e-8 s (implementation check, <= 1 %).
A2  Kv1 "subida 10-90 %" is the rise of w (I proportional to w at fixed V).
    Kv3 is the rise of n^3, as written.
A3  P_Kv3 calibration is linear (Kv3 is in the clamped C): P = 13.6 nA /
    (n(10 ms)^3 GHK_K(+47 mV; 32.5/2.5 mM; 299.15 K)), with n from the exact
    first-order solution at 26 C kinetics from n_inf(-80 mV).
A4  In the Kv1 calibration H contains only Kv1 (registry: "En H solo hay
    Kv1"); in the Na calibration H contains only transient Na + INaP
    (TTX-sensitive set; K+ channels treated as blocked). C channels are
    irrelevant because C is ideally clamped and only the axial current is
    used. "Channel absent" = passive H with no leak (calibrations are without
    leak); its axial current is the exact RC solution
    (V_C1 - V_H0) / R_ax * (-exp(-t/(R_ax C_H))).
A5  Signs: the axial current I_ax = (V_H - V_C)/R_ax flows H -> C. Inward
    (TTX) current = max over [0, 10 ms] of +(I_ax,with - I_ax,without);
    outward Kv1 current at 10 ms = -(I_ax,with - I_ax,without).
A6  INaP during the Na calibration uses E_Na of the calibration solutions
    (Nernst 10/153.25 mM at 23 C); in the model, Nernst 4/153.25 mM at 22 C as
    written. The alternative (model E_Na in the calibration) is reported for
    `central` as a sensitivity (p_na_alt_model_ena).
A7  Calibration integration steps are not registered. Na: RK4 dt 1e-8 s for
    0-1 ms, 1e-7 s for 1-10 ms (the Na chain is stiff at -100 mV; at -30 mV
    1e-7 s is far inside stability). Kv1: 1e-8 s for 0-0.1 ms, 1e-7 s after.
    For `central` the Na and Kv1 calibrations are repeated at uniform
    dt = 1e-8 s (check reported in checks).
A8  Bisections for densities: bracket by doubling from the study-J density,
    then bisection to 1e-7 relative. "Unreachable by the clamp" if the target
    is not reached at 1000 x the J density (J densities recomputed with
    validate_calyx_spike.calibrate()).
A9  Leak: g_l (S/F) common, g_X = g_l C_X; E_l,X = -80 mV + I_ss,X(-80 mV)/g_X,
    with I_ss,X the steady channel current of compartment X at model
    conditions (22 C, K 150/2.5, Na 4/153.25). Slope seen from C: C clamped at
    -80 +/- 0.1 mV, V_H at its steady state (Newton), all gates steady.
    If slope(g_l = 0) >= 5.236 nS: g_l = 0 and holding currents
    I_hold,X = I_ss,X(-80 mV) (incoherence flag).
A10 Threshold: bisection on [0, 20 nA] until hi - lo <= 1 pA; the reported
    threshold is hi (smallest tested amplitude that crosses 0 mV). The
    stimulus is on for the whole RK4 steps with index in
    [round(1 ms/dt), round(1.1 ms/dt)) (same convention as J).
A11 Measures as in J: V0 = V_C at the stimulus start, amplitude = Vmax - V0,
    half width by linear interpolation, dV/dt max = max of dV_C/dt evaluated
    by the RHS at the grid points; AHP = min V_C in the 2 ms after the peak.
A12 Step halving (dt 5e-9): the threshold is re-searched at 5e-9 and the AP
    is run at 1.5 x that threshold (calibrations unchanged).
A13 kv1_ishikawa: delta1 = -42 mV - V1/2,L (the registry formula with the new
    V1/2); kappa1 from 1.2 ms at +20 mV; P_Kv1 and leak recalibrated.
    ina_berret: only the target changes (4.2 nA); the protocol (-100 -> -30 mV,
    Na 10/153.25, 23 C) is kept, since no other conditions are registered.
    no_inap: G_P = 0 in the model and in the Na calibration. q10_2: Q10 = 2
    only in the 22 C K+ kinetics (calibrations at 26 C unchanged).
A14 Temperature: tau_22 = tau_26 * Q10^0.4 for Kv3 and Kv1 only. Na and Ca
    use the 22 C rates of J; INaP tau_p = 0.27 ms constant.
"""
import csv
import json
import math
import multiprocessing as mp
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import validate_calyx_spike as vj  # noqa: E402  (J: Yang Na, GHK, Ca m^2, measures)

F, R = vj.F, vj.R
T_MODEL = 295.15
T_KV_CAL = 299.15
T_NA_CAL = 296.15
TOL = 0.01

K_IN, K_OUT = 150.0, 2.5
NA_IN, NA_OUT = 4.0, 153.25
K_IN_CAL, K_OUT_CAL = 32.5, 2.5
NA_IN_CAL, NA_OUT_CAL = 10.0, 153.25
G_CA, E_CA = vj.G_CA, vj.E_CA

# geometry
DIAM = 2.16e-6
CM = 1e-2                 # 1 uF/cm^2 in F/m^2
C_TOTAL = 16.7e-12
V_REST = -80e-3
G_INPUT = 1.0 / 191e6

# Kv3 (Nakamura & Takahashi 2007; tau shape Wang 1998 ht.mod)
KV3_VH, KV3_K = -2.9, 7.8
W3_A, W3_S, W3_B = 0.2719, 0.04, 0.1974
V_HALF_N = KV3_VH - KV3_K * math.log(7.0)
V_HALF_W = math.log(W3_B / W3_A) / W3_S
DELTA3 = V_HALF_N - V_HALF_W
# Kv1 (lt.mod)
L_A, L_SA, L_B, L_SB = 1.2, 0.03512, 0.2248, 0.0319
V_HALF_L = math.log(L_B / L_A) / (L_SA + L_SB)
# INaP
G_P = 4.13e-9
P_VH, P_K = -50.9, 9.8
TAU_P = 0.27e-3

KV3_RISE_MS, KV3_RISE_V = 0.5, 40.0
KV1_RISE_MS, KV1_RISE_V = 2.0, 0.0
I_KV3, I_KV1, I_NA = 13.6e-9, 6.2e-9, 12.2e-9
V_KCAL = 47e-3
V_NA_HOLD, V_NA_STEP = -100e-3, -30e-3

T_STIM, STIM_DUR, T_END = 1e-3, 0.1e-3, 6e-3
DT, DT_HALF = 1e-8, 5e-9
AHP_WINDOW = 2e-3
THR_HI, THR_RES = 20e-9, 1e-12
UNREACH_FACTOR = 1000.0

K1_HW = {'supported': (159e-6, 223e-6), 'same_order': (95.5e-6, 382e-6)}
K2_AMP = {'supported': (118e-3, 134e-3)}
K2_DVDT = {'supported': (1068.0, 1148.0), 'same_order': (554.0, 2216.0)}

GRID_L = (12, 20, 36)
GRID_RA = (50, 100, 200)
ARMS = ('kv1_ishikawa', 'q10_2', 'ina_berret', 'no_inap')
SUMMARY_KEYS = ['kappa3', 'kappa1', 'delta3_v', 'delta1_v', 'r_ax_ohm', 'c_h_f', 'c_c_f', 'p_kv3_m3_s',
                'p_kv1_m3_s', 'p_na_m3_s', 'g_l_s_per_f', 'threshold_a', 'amplitude_v', 'half_width_s',
                'dvdt_max_v_s', 'reachable']
VALIDITY_KEYS = ['kappa3', 'kappa1', 'p_kv3_m3_s', 'p_kv1_m3_s', 'p_na_m3_s', 'g_l_s_per_f', 'threshold_a',
                 'amplitude_v', 'half_width_s', 'dvdt_max_v_s']
STEP_KEYS = ['half_width_s', 'amplitude_v', 'dvdt_max_v_s']

AMBIGUITIES = [line.strip() for line in __doc__.split('Ambiguities')[1].split('\n')
               if line.strip().startswith('A') and line.strip()[1:2].isdigit()]


class InputError(Exception):
    pass


# ---------------------------------------------------------------- configs
def grid_name(L, ra):
    return 'L%d_Ra%d' % (L, ra)


def config_spec(name):
    s = {'name': name, 'L_um': 20.0, 'ra_ohm_cm': 100.0, 'q10': 3.0, 'kv1_vh': -20.1, 'kv1_k': 12.8,
         'kv1_rise_ms': KV1_RISE_MS, 'kv1_rise_v': KV1_RISE_V, 'i_na': I_NA, 'g_p': G_P, 'dt': DT}
    if name == 'central':
        pass
    elif name == 'central_half':
        s['dt'] = DT_HALF
    elif name.startswith('L') and '_Ra' in name:
        a, b = name[1:].split('_Ra')
        s['L_um'], s['ra_ohm_cm'] = float(a), float(b)
    elif name == 'kv1_ishikawa':
        s.update(kv1_vh=-42.0, kv1_k=2.3, kv1_rise_ms=1.2, kv1_rise_v=20.0)
    elif name == 'q10_2':
        s['q10'] = 2.0
    elif name == 'ina_berret':
        s['i_na'] = 4.2e-9
    elif name == 'no_inap':
        s['g_p'] = 0.0
    else:
        raise InputError('unknown config %r' % name)
    return s


def geometry(L_um, ra_ohm_cm):
    L = L_um * 1e-6
    c_h = CM * math.pi * DIAM * L
    ra = ra_ohm_cm * 1e-2
    r_ax = 4.0 * ra * (L / 2.0) / (math.pi * DIAM * DIAM)
    return {'c_h_f': c_h, 'c_c_f': C_TOTAL - c_h, 'r_ax_ohm': r_ax}


# ---------------------------------------------------------------- K+ gates
def n_inf(vm):
    return (1.0 + math.exp(-(vm - KV3_VH) / KV3_K)) ** (-1.0 / 3.0)


def tau_w_ms(vm):
    return 1.0 / (W3_A * math.exp(W3_S * vm) + W3_B)


def w_inf(vm, vh=-20.1, k=12.8):
    return 1.0 / (1.0 + math.exp(-(vm - vh) / k))


def tau_l_ms(vm):
    return 1.0 / (L_A * math.exp(L_SA * vm) + L_B * math.exp(-L_SB * vm))


def delta1(vh):
    return vh - V_HALF_L


def first_order_rise(x0, xinf, tau, power):
    """10-90 % rise time of x^power for x(t) = xinf + (x0 - xinf) exp(-t/tau)."""
    y0, y1 = x0 ** power, xinf ** power

    def t_at(frac):
        y = y0 + frac * (y1 - y0)
        return -tau * math.log((xinf - y ** (1.0 / power)) / (xinf - x0))
    return t_at(0.9) - t_at(0.1)


def kv3_rise_ms(kappa):
    return first_order_rise(n_inf(-80.0), n_inf(KV3_RISE_V), kappa * tau_w_ms(KV3_RISE_V - DELTA3), 3)


def kv1_rise_ms(kappa, vh=-20.1, k=12.8, v_step=0.0):
    return first_order_rise(w_inf(-80.0, vh, k), w_inf(v_step, vh, k), kappa * tau_l_ms(v_step - delta1(vh)), 1)


def bisect_increasing(f, target, lo, hi, rel=1e-12, it=200):
    """Geometric bisection for an increasing f on (lo, hi), lo > 0."""
    for _ in range(it):
        mid = math.sqrt(lo * hi)
        if f(mid) < target:
            lo = mid
        else:
            hi = mid
        if hi / lo - 1.0 < rel:
            break
    return 0.5 * (lo + hi)


def calibrate_kappa3():
    return bisect_increasing(kv3_rise_ms, KV3_RISE_MS, 1e-4, 1e4)


def calibrate_kappa1(vh=-20.1, k=12.8, rise_ms=KV1_RISE_MS, v_step=KV1_RISE_V):
    return bisect_increasing(lambda q: kv1_rise_ms(q, vh, k, v_step), rise_ms, 1e-4, 1e4)


def simulate_gate_rise(xinf_fn, tau_s, v_from, v_to, power, dt=DT, t_end=None):
    """RK4 of dx/dt = (xinf - x)/tau at fixed V (s); 10-90 % rise of x^power (interpolated)."""
    x = xinf_fn(v_from)
    xi = xinf_fn(v_to)
    if t_end is None:
        t_end = 12.0 * tau_s
    n = int(round(t_end / dt))
    y0, y1 = x ** power, xi ** power
    lv = (y0 + 0.1 * (y1 - y0), y0 + 0.9 * (y1 - y0))
    times = [None, None]
    prev = y0

    def f(z):
        return (xi - z) / tau_s
    for i in range(1, n + 1):
        k1 = f(x)
        k2 = f(x + 0.5 * dt * k1)
        k3 = f(x + 0.5 * dt * k2)
        k4 = f(x + dt * k3)
        x += dt / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4)
        y = x ** power
        for j in (0, 1):
            if times[j] is None and (y - lv[j]) * (prev - lv[j]) <= 0 and y != prev:
                times[j] = (i - 1) * dt + dt * (lv[j] - prev) / (y - prev)
        prev = y
        if times[1] is not None:
            break
    return times[1] - times[0]


# ---------------------------------------------------------------- generic RK4
def rk4_schedule(f, y, schedule, observe):
    """Fixed-step RK4 over a piecewise schedule [(t_until, dt), ...]; observe(t, y)."""
    t = 0.0
    n_y = len(y)
    rng = range(n_y)
    for t_until, dt in schedule:
        n = int(round((t_until - t) / dt))
        h2, h6 = dt / 2.0, dt / 6.0
        t0 = t
        for i in range(1, n + 1):
            k1 = f(y)
            k2 = f([y[j] + h2 * k1[j] for j in rng])
            k3 = f([y[j] + h2 * k2[j] for j in rng])
            k4 = f([y[j] + dt * k3[j] for j in rng])
            y = [y[j] + h6 * (k1[j] + 2.0 * k2[j] + 2.0 * k3[j] + k4[j]) for j in rng]
            observe(t0 + i * dt, y)
        t = t0 + n * dt
    return y


def ghk_x(v, temp):
    """Return (F*u/(1-e^-u), e^-u) with u = F v/(R T)."""
    u = F * v / (R * temp)
    e = math.exp(-u)
    if -1e-6 < u < 1e-6:
        return F * (1.0 + 0.5 * u + u * u / 12.0), e
    return F * u / (1.0 - e), e


# ---------------------------------------------------------------- clamp calibrations
def calibrate_p_kv3(kappa3):
    """A3: linear, Kv3 in the clamped compartment."""
    tau = kappa3 * tau_w_ms(V_KCAL * 1e3 - DELTA3) * 1e-3
    n0, ni = n_inf(-80.0), n_inf(V_KCAL * 1e3)
    n10 = ni + (n0 - ni) * math.exp(-10e-3 / tau)
    ghk = vj.ghk_factor(V_KCAL, K_IN_CAL, K_OUT_CAL, T_KV_CAL)
    return I_KV3 / (n10 ** 3 * ghk), {'n_10ms': n10, 'ghk': ghk}


def kv1_clamp_current(p, geo, kappa1, vh, k, schedule=None):
    """A4/A5: outward Kv1-attributed clamp current at 10 ms (C: -80 -> +47 mV)."""
    if schedule is None:
        schedule = [(1e-4, 1e-8), (10e-3, 1e-7)]
    c_h, r_ax = geo['c_h_f'], geo['r_ax_ohm']
    d1 = delta1(vh)
    vc = V_KCAL
    exp = math.exp

    def f(y):
        v, w = y
        x, e = ghk_x(v, T_KV_CAL)
        vm = v * 1e3
        rate = (L_A * exp(L_SA * (vm - d1)) + L_B * exp(-L_SB * (vm - d1))) * 1e3 / kappa1
        winf = 1.0 / (1.0 + exp(-(vm - vh) / k))
        return [(-p * w * x * (K_IN_CAL - K_OUT_CAL * e) - (v - vc) / r_ax) / c_h, (winf - w) * rate]
    y = rk4_schedule(f, [V_REST, w_inf(-80.0, vh, k)], schedule, lambda t, y: None)
    i_with = (y[0] - vc) / r_ax
    tau = r_ax * c_h
    i_without = (V_REST - vc) / r_ax * math.exp(-10e-3 / tau)
    return -(i_with - i_without)


def na_clamp_current(p_na, geo, g_p, e_na_inap=None, schedule=None):
    """A4/A5/A6: peak inward TTX-sensitive clamp current in 10 ms (C: -100 -> -30 mV)."""
    if schedule is None:
        schedule = [(1e-3, 1e-8), (10e-3, 1e-7)]
    if e_na_inap is None:
        e_na_inap = vj.nernst(NA_IN_CAL, NA_OUT_CAL, T_NA_CAL)
    c_h, r_ax = geo['c_h_f'], geo['r_ax_ohm']
    tau = r_ax * c_h
    vc = V_NA_STEP
    exp = math.exp
    na = [(1e3 * vj.NA_RATES[q][0], 1.0 / vj.NA_RATES[q][1]) for q in ('alpha', 'beta', 'gamma', 'delta', 'theta', 'eps')]

    def f(y):
        v, c1, c2, c3, o, ii, pp = y
        vm = v * 1e3
        a = na[0][0] * exp(vm * na[0][1])
        b = na[1][0] * exp(vm * na[1][1])
        g = na[2][0] * exp(vm * na[2][1])
        d = na[3][0] * exp(vm * na[3][1])
        th = na[4][0] * exp(vm * na[4][1])
        ep = na[5][0] * exp(vm * na[5][1])
        x, e = ghk_x(v, T_NA_CAL)
        i_ion = p_na * o * x * (NA_IN_CAL - NA_OUT_CAL * e) + g_p * pp * (v - e_na_inap)
        pinf = 1.0 / (1.0 + exp(-(vm - P_VH) / P_K))
        return [(-i_ion - (v - vc) / r_ax) / c_h,
                -2 * a * c1 + b * c2,
                2 * a * c1 - (a + b) * c2 + 2 * b * c3,
                a * c2 - (2 * b + g) * c3 + d * o,
                g * c3 - (d + th) * o + ep * ii,
                th * o - ep * ii,
                (pinf - pp) / TAU_P]
    best = [0.0, 0.0]

    def obs(t, y):
        dlt = (y[0] - vc) / r_ax - (V_NA_HOLD - vc) / r_ax * exp(-t / tau)
        if dlt > best[0]:
            best[0], best[1] = dlt, t
    y0 = [V_NA_HOLD] + vj.na_ss(V_NA_HOLD) + [1.0 / (1.0 + math.exp(-(V_NA_HOLD * 1e3 - P_VH) / P_K))]
    rk4_schedule(f, y0, schedule, obs)
    return best[0], best[1]


def calibrate_density(fn, target, p_j):
    """A8. Returns (p or None if unreachable, info)."""
    p_max = UNREACH_FACTOR * p_j
    hi = p_j
    evals = 0
    while True:
        val = fn(hi)
        evals += 1
        if val >= target:
            break
        if hi >= p_max:
            return None, {'evals': evals, 'value_at_max': val, 'p_max': p_max}
        hi = min(2.0 * hi, p_max)
    lo = hi / 2.0 if hi > p_j else 0.0   # f(lo) < target by construction (f(0) = 0)
    while (hi - lo) > 1e-7 * hi:
        mid = 0.5 * (lo + hi)
        evals += 1
        if fn(mid) >= target:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi), {'evals': evals, 'p_max': p_max}


# ---------------------------------------------------------------- steady state / leak
def i_ss_h(v, par):
    vm = v * 1e3
    o = vj.na_ss(v)[3]
    pinf = 1.0 / (1.0 + math.exp(-(vm - P_VH) / P_K))
    return (par['p_na_m3_s'] * o * vj.ghk_factor(v, NA_IN, NA_OUT, T_MODEL)
            + par['g_p'] * pinf * (v - par['e_na'])
            + par['p_kv1_m3_s'] * w_inf(vm, par['kv1_vh'], par['kv1_k']) * vj.ghk_factor(v, K_IN, K_OUT, T_MODEL))


def i_ss_c(v, par):
    vm = v * 1e3
    m = vj.m_inf(v)
    return (par['p_kv3_m3_s'] * n_inf(vm) ** 3 * vj.ghk_factor(v, K_IN, K_OUT, T_MODEL)
            + par['g_ca'] * m * m * (v - E_CA))


def clamp_ss_current(vc, par, g_l):
    """Steady clamp current at C = vc (A9), leak written as g(V - Vr) - I_ss(Vr) [== g(V - E_l)]."""
    gh, gc = g_l * par['c_h_f'], g_l * par['c_c_f']
    ih0, ic0 = i_ss_h(V_REST, par), i_ss_c(V_REST, par)
    r = par['r_ax_ohm']

    def fh(vh):
        return i_ss_h(vh, par) - ih0 + gh * (vh - V_REST) + (vh - vc) / r
    vh = vc
    for _ in range(100):
        f0 = fh(vh)
        dv = 1e-7
        der = (fh(vh + dv) - fh(vh - dv)) / (2 * dv)
        step = f0 / der
        vh -= step
        if abs(step) < 1e-15:
            break
    return i_ss_c(vc, par) - ic0 + gc * (vc - V_REST) - (vh - vc) / r


def input_slope(par, g_l):
    dv = 0.1e-3
    return (clamp_ss_current(V_REST + dv, par, g_l) - clamp_ss_current(V_REST - dv, par, g_l)) / (2 * dv)


def calibrate_leak(par):
    s0 = input_slope(par, 0.0)
    out = {'slope_g0_s': s0}
    if s0 >= G_INPUT:
        out.update(g_l_s_per_f=0.0, design_incoherence=True)
    else:
        lo, hi = 0.0, G_INPUT / C_TOTAL
        while input_slope(par, hi) < G_INPUT:
            lo, hi = hi, 2 * hi
        while hi - lo > 1e-12 * hi:
            mid = 0.5 * (lo + hi)
            if input_slope(par, mid) < G_INPUT:
                lo = mid
            else:
                hi = mid
        out.update(g_l_s_per_f=0.5 * (lo + hi), design_incoherence=False)
    g = out['g_l_s_per_f']
    ih0, ic0 = i_ss_h(V_REST, par), i_ss_c(V_REST, par)
    gh, gc = g * par['c_h_f'], g * par['c_c_f']
    out['g_leak_h_s'], out['g_leak_c_s'] = gh, gc
    out['i_ss_h_rest_a'], out['i_ss_c_rest_a'] = ih0, ic0
    if g > 0:
        out.update(e_leak_h_v=V_REST + ih0 / gh, e_leak_c_v=V_REST + ic0 / gc, i_hold_h_a=0.0, i_hold_c_a=0.0)
    else:
        out.update(e_leak_h_v=float('nan'), e_leak_c_v=float('nan'), i_hold_h_a=ih0, i_hold_c_a=ic0)
    out['slope_final_s'] = input_slope(par, g)
    return out


# ---------------------------------------------------------------- full model
def initial_state(par):
    v = V_REST
    vm = v * 1e3
    return ([v] + vj.na_ss(v) + [1.0 / (1.0 + math.exp(-(vm - P_VH) / P_K)),
                                  w_inf(vm, par['kv1_vh'], par['kv1_k']),
             v, n_inf(vm), vj.m_inf(v)])


def make_rhs(par):
    exp = math.exp
    c_h, c_c = par['c_h_f'], par['c_c_f']
    inv_r = 1.0 / par['r_ax_ohm']
    p_na, p_kv1, p_kv3 = par['p_na_m3_s'], par['p_kv1_m3_s'], par['p_kv3_m3_s']
    g_p, e_na, g_ca = par['g_p'], par['e_na'], par['g_ca']
    gh, gc = par['g_leak_h_s'], par['g_leak_c_s']
    elh = par['e_leak_h_v'] if gh > 0 else 0.0
    elc = par['e_leak_c_v'] if gc > 0 else 0.0
    ihh, ihc = par['i_hold_h_a'], par['i_hold_c_a']
    tf = par['q10'] ** ((26.0 - 22.0) / 10.0)
    k1s = 1e3 / (par['kappa1'] * tf)     # (alpha+beta)[ms^-1] * k1s = 1/tau [s^-1]
    k3s = 1e3 / (par['kappa3'] * tf)
    d1, d3 = par['delta1_v'] * 1e3, par['delta3_v'] * 1e3
    wvh, wk = par['kv1_vh'], par['kv1_k']
    fr = F / (R * T_MODEL)
    na = [(1e3 * vj.NA_RATES[q][0], 1.0 / vj.NA_RATES[q][1]) for q in ('alpha', 'beta', 'gamma', 'delta', 'theta', 'eps')]
    (na_a, na_sa), (na_b, na_sb), (na_g, na_sg), (na_d, na_sd), (na_t, na_st), (na_e, na_se) = na
    caa, casa = 1e3 * vj.CA_RATES['alpha'][0], 1.0 / vj.CA_RATES['alpha'][1]
    cab, casb = 1e3 * vj.CA_RATES['beta'][0], 1.0 / vj.CA_RATES['beta'][1]
    third = -1.0 / 3.0

    def rhs(y, i_stim):
        vh, c1, c2, c3, o, ii, p, w, vc, n, m = y
        vmh = vh * 1e3
        vmc = vc * 1e3
        a = na_a * exp(vmh * na_sa)
        b = na_b * exp(vmh * na_sb)
        g = na_g * exp(vmh * na_sg)
        d = na_d * exp(vmh * na_sd)
        th = na_t * exp(vmh * na_st)
        ep = na_e * exp(vmh * na_se)
        u = fr * vh
        e = exp(-u)
        x = F * (1.0 + 0.5 * u + u * u / 12.0) if -1e-6 < u < 1e-6 else F * u / (1.0 - e)
        uc = fr * vc
        ec = exp(-uc)
        xc = F * (1.0 + 0.5 * uc + uc * uc / 12.0) if -1e-6 < uc < 1e-6 else F * uc / (1.0 - ec)
        i_ax = (vh - vc) * inv_r
        i_h = (p_na * o * x * (NA_IN - NA_OUT * e) + g_p * p * (vh - e_na)
               + p_kv1 * w * x * (K_IN - K_OUT * e) + gh * (vh - elh) - ihh)
        i_c = (p_kv3 * n * n * n * xc * (K_IN - K_OUT * ec) + g_ca * m * m * (vc - E_CA)
               + gc * (vc - elc) - ihc)
        pinf = 1.0 / (1.0 + exp(-(vmh - P_VH) / P_K))
        winf = 1.0 / (1.0 + exp(-(vmh - wvh) / wk))
        rw = (L_A * exp(L_SA * (vmh - d1)) + L_B * exp(-L_SB * (vmh - d1))) * k1s
        ninf = (1.0 + exp(-(vmc - KV3_VH) / KV3_K)) ** third
        rn = (W3_A * exp(W3_S * (vmc - d3)) + W3_B) * k3s
        am = caa * exp(vmc * casa)
        bm = cab * exp(vmc * casb)
        return (
            (i_stim - i_h - i_ax) / c_h,
            -2 * a * c1 + b * c2,
            2 * a * c1 - (a + b) * c2 + 2 * b * c3,
            a * c2 - (2 * b + g) * c3 + d * o,
            g * c3 - (d + th) * o + ep * ii,
            th * o - ep * ii,
            (pinf - p) / TAU_P,
            (winf - w) * rw,
            (i_ax - i_c) / c_c,
            (ninf - n) * rn,
            am * (1.0 - m) - bm * m,
        )
    return rhs


def simulate_ap(par, stim, dt=DT, t_end=T_END, stop_above=None):
    rhs = make_rhs(par)
    y = initial_state(par)
    n = int(round(t_end / dt))
    on0 = int(round(T_STIM / dt))
    on1 = int(round((T_STIM + STIM_DUR) / dt))
    h2, h6 = dt / 2.0, dt / 6.0
    g_ca = par['g_ca']
    vc_l, vh_l, ica_l = [y[8]], [y[0]], [g_ca * y[10] * y[10] * (y[8] - E_CA)]
    dvdt_max = -float('inf')
    rng = range(11)
    for i in range(n):
        s = stim if on0 <= i < on1 else 0.0
        k1 = rhs(y, s)
        if k1[8] > dvdt_max:
            dvdt_max = k1[8]
        k2 = rhs([y[j] + h2 * k1[j] for j in rng], s)
        k3 = rhs([y[j] + h2 * k2[j] for j in rng], s)
        k4 = rhs([y[j] + dt * k3[j] for j in rng], s)
        y = [y[j] + h6 * (k1[j] + 2.0 * k2[j] + 2.0 * k3[j] + k4[j]) for j in rng]
        vc_l.append(y[8])
        vh_l.append(y[0])
        ica_l.append(g_ca * y[10] * y[10] * (y[8] - E_CA))
        if stop_above is not None and y[8] > stop_above:
            break
    dvdt_max = max(dvdt_max, rhs(y, 0.0)[8])
    return {'vc': vc_l, 'vh': vh_l, 'ica': ica_l, 'dvdt_max': dvdt_max, 'i_stim_start': on0}


def crosses_zero(par, stim, dt):
    return max(simulate_ap(par, stim, dt=dt, stop_above=0.0)['vc']) > 0.0


def find_threshold(par, dt):
    """A10."""
    if not crosses_zero(par, THR_HI, dt):
        return float('nan')
    lo, hi = 0.0, THR_HI
    while hi - lo > THR_RES:
        mid = 0.5 * (lo + hi)
        if crosses_zero(par, mid, dt):
            hi = mid
        else:
            lo = mid
    return hi


def classify(value, windows):
    if value is None or not math.isfinite(value):
        return 'not_supported'
    for label in ('supported', 'same_order'):
        if label in windows:
            lo, hi = windows[label]
            if lo <= value <= hi:
                return label
    return 'not_supported'


# ---------------------------------------------------------------- one configuration
def build_parameters(spec, j_dens, kappa3):
    geo = geometry(spec['L_um'], spec['ra_ohm_cm'])
    d1 = delta1(spec['kv1_vh'])
    kappa1 = calibrate_kappa1(spec['kv1_vh'], spec['kv1_k'], spec['kv1_rise_ms'], spec['kv1_rise_v'])
    par = dict(geo)
    par.update(kappa3=kappa3, kappa1=kappa1, delta3_v=DELTA3 * 1e-3, delta1_v=d1 * 1e-3,
               q10=spec['q10'], kv1_vh=spec['kv1_vh'], kv1_k=spec['kv1_k'], g_p=spec['g_p'],
               g_ca=G_CA, e_na=vj.nernst(NA_IN, NA_OUT, T_MODEL))
    p3, info3 = calibrate_p_kv3(kappa3)
    par['p_kv3_m3_s'] = p3
    p1, info1 = calibrate_density(
        lambda p: kv1_clamp_current(p, geo, kappa1, spec['kv1_vh'], spec['kv1_k']), I_KV1, j_dens['kv1'])
    pn, infon = calibrate_density(lambda p: na_clamp_current(p, geo, spec['g_p'])[0], spec['i_na'], j_dens['na'])
    par['p_kv1_m3_s'] = p1 if p1 is not None else float('nan')
    par['p_na_m3_s'] = pn if pn is not None else float('nan')
    par['reachable'] = int(p1 is not None and pn is not None)
    par['calibration_info'] = {'kv3': info3, 'kv1': info1, 'na': infon,
                               'kv1_unreachable': p1 is None, 'na_unreachable': pn is None}
    if pn is not None:
        par['calibration_info']['na_peak_time_s'] = na_clamp_current(pn, geo, spec['g_p'])[1]
    return par


def run_config(task):
    name, j_dens, kappa3, extra_checks = task
    t0 = time.time()
    spec = config_spec(name)
    par = build_parameters(spec, j_dens, kappa3)
    out = {k: par[k] for k in ('kappa3', 'kappa1', 'delta3_v', 'delta1_v', 'r_ax_ohm', 'c_h_f', 'c_c_f',
                               'p_kv3_m3_s', 'p_kv1_m3_s', 'p_na_m3_s', 'reachable')}
    out['spec'] = spec
    out['calibration_info'] = par['calibration_info']
    if not par['reachable']:
        out.update(g_l_s_per_f=float('nan'), threshold_a=float('nan'), amplitude_v=float('nan'),
                   half_width_s=float('nan'), dvdt_max_v_s=float('nan'))
        out['runtime_s'] = time.time() - t0
        return name, out
    leak = calibrate_leak(par)
    par.update(leak)
    out.update({k: leak[k] for k in leak})
    dt = spec['dt']
    thr = find_threshold(par, dt)
    out['threshold_a'] = thr
    out['dt_s'] = dt
    if math.isfinite(thr):
        stim = 1.5 * thr
        out['stim_a'] = stim
        sim = simulate_ap(par, stim, dt=dt)
        m = vj.ap_measures(sim['vc'], dt, sim['i_stim_start'], sim['dvdt_max'])
        q = vj.ica_measures(sim['ica'], dt)
        out.update(m)
        out['vh_max_v'] = max(sim['vh'])
        out.update({k: q[k] for k in ('ica_peak_a', 'ica_fwhm_s', 'ica_charge_c')})
        out['ica_delay_s'] = q['t_peak_s'] - m['t_peak_s']
    else:
        out.update(amplitude_v=float('nan'), half_width_s=float('nan'), dvdt_max_v_s=float('nan'))
    if extra_checks:
        geo = {k: par[k] for k in ('c_h_f', 'r_ax_ohm')}
        uni_na = [(10e-3, 1e-8)]
        uni_k = [(10e-3, 1e-8)]
        i_na_u = na_clamp_current(par['p_na_m3_s'], geo, spec['g_p'], schedule=uni_na)[0]
        i_k1_u = kv1_clamp_current(par['p_kv1_m3_s'], geo, par['kappa1'], spec['kv1_vh'], spec['kv1_k'],
                                   schedule=uni_k)
        alt, _ = calibrate_density(
            lambda p: na_clamp_current(p, geo, spec['g_p'], e_na_inap=vj.nernst(NA_IN, NA_OUT, T_MODEL))[0],
            spec['i_na'], j_dens['na'])
        out['checks'] = {
            'na_cal_current_uniform_dt1e-8_a': i_na_u,
            'na_cal_rel_err_uniform': abs(i_na_u - spec['i_na']) / spec['i_na'],
            'kv1_cal_current_uniform_dt1e-8_a': i_k1_u,
            'kv1_cal_rel_err_uniform': abs(i_k1_u - I_KV1) / I_KV1,
            'p_na_alt_model_ena': alt,
            'p_na_alt_rel_to_primary': (alt - par['p_na_m3_s']) / par['p_na_m3_s'] if alt else None,
        }
    out['runtime_s'] = time.time() - t0
    return name, out


# ---------------------------------------------------------------- driver
def all_config_names():
    names = ['central', 'central_half']
    for L in GRID_L:
        for ra in GRID_RA:
            if (L, ra) != (20, 100):
                names.append(grid_name(L, ra))
    return names + list(ARMS)


def implementation_checks(kappa3, kappa1):
    r3 = simulate_gate_rise(lambda v: n_inf(v * 1e3), kappa3 * tau_w_ms(KV3_RISE_V - DELTA3) * 1e-3,
                            -80e-3, KV3_RISE_V * 1e-3, 3)
    r1 = simulate_gate_rise(lambda v: w_inf(v * 1e3), kappa1 * tau_l_ms(KV1_RISE_V - delta1(-20.1)) * 1e-3,
                            -80e-3, KV1_RISE_V * 1e-3, 1)
    return {'kv3_rise_sim_s': r3, 'kv3_rise_rel_err': abs(r3 - 0.5e-3) / 0.5e-3,
            'kv1_rise_sim_s': r1, 'kv1_rise_rel_err': abs(r1 - 2.0e-3) / 2.0e-3,
            'ok': abs(r3 - 0.5e-3) / 0.5e-3 <= TOL and abs(r1 - 2.0e-3) / 2.0e-3 <= TOL}


def rel_diff(a, b):
    if a == b:
        return 0.0
    if a is None or b is None or not (math.isfinite(a) and math.isfinite(b)):
        return float('inf')
    return abs(a - b) / max(abs(b), 1e-300)


def decisions(c, grid_vals, unverified=False):
    """K1-K3 from a dict of central values and {grid name: (reachable, hw)}."""
    reach = bool(c.get('reachable', 0))
    out = {}
    if reach:
        k1 = classify(c['half_width_s'], K1_HW)
        k2a = classify(c['amplitude_v'], K2_AMP)
        k2d = classify(c['dvdt_max_v_s'], K2_DVDT)
    else:
        k1 = k2a = k2d = 'not_supported'
    out['K1_half_width'] = {'value': c.get('half_width_s'), 'status_by_window': k1,
                            'cause': None if reach else 'central unreachable by the clamp'}
    out['K2_amplitude'] = {'value': c.get('amplitude_v'), 'status_by_window': k2a}
    out['K2_dvdt_max'] = {'value': c.get('dvdt_max_v_s'), 'status_by_window': k2d}
    inside = sorted(k for k, (r, hw) in grid_vals.items()
                    if r and hw is not None and math.isfinite(hw) and K1_HW['supported'][0] <= hw <= K1_HW['supported'][1])
    out['K3_grid_supported_count'] = {'value': len(inside), 'configs': inside,
                                      'reachable': sorted(k for k, (r, _) in grid_vals.items() if r)}
    for k in ('K1_half_width', 'K2_amplitude', 'K2_dvdt_max'):
        out[k]['status'] = 'unverified' if unverified else out[k]['status_by_window']
    return out


def grid_view(res):
    g = {}
    for L in GRID_L:
        for ra in GRID_RA:
            nm = grid_name(L, ra)
            r = res.get(nm)
            if r is None:
                continue
            g[nm] = (bool(r.get('reachable')), r.get('half_width_s'))
    return g


def run_python(jobs, dt_grid, central_only=False):
    t0 = time.time()
    j = vj.calibrate()
    j_dens = {'na': j['na']['p'], 'kv1': j['kv1']['p']}
    kappa3 = calibrate_kappa3()
    names = all_config_names()
    if central_only:
        names = [n for n in names if n in ('central', 'central_half')]
    tasks = []
    for nm in names:
        tasks.append((nm, j_dens, kappa3, nm == 'central'))
    if dt_grid is not None and dt_grid != DT:
        raise SystemExit('a control dt for the grid is not implemented in this version (all at 1e-8)')
    if jobs > 1:
        with mp.Pool(min(jobs, len(tasks))) as pool:
            res = dict(pool.map(run_config, tasks, chunksize=1))
    else:
        res = dict(run_config(t) for t in tasks)
    res['L20_Ra100'] = dict(res['central'])
    res['L20_Ra100']['alias_of'] = 'central'
    c, ch = res['central'], res['central_half']
    step = []
    for k in STEP_KEYS + ['threshold_a']:
        d = rel_diff(ch.get(k), c.get(k))
        step.append({'measure': k, 'dt_1e-8': c.get(k), 'dt_5e-9': ch.get(k), 'rel_change': d, 'ok': d <= TOL})
    step_ok = all(s['ok'] for s in step if s['measure'] in STEP_KEYS)
    impl = implementation_checks(kappa3, c['kappa1'])
    dec = decisions(c, grid_view(res), unverified=not step_ok)
    return {
        'study': 'K v0.28 two-compartment spike (Python validator)',
        'j_densities': j_dens,
        'constants': {'v_half_n_mv': V_HALF_N, 'v_half_w_mv': V_HALF_W, 'delta3_mv': DELTA3,
                      'v_half_l_mv': V_HALF_L, 'delta1_mv': delta1(-20.1),
                      'e_na_model_v': vj.nernst(NA_IN, NA_OUT, T_MODEL),
                      'e_na_cal_v': vj.nernst(NA_IN_CAL, NA_OUT_CAL, T_NA_CAL)},
        'implementation_check': impl,
        'configs': res,
        'step_halving': step, 'step_halving_ok': step_ok,
        'decisions': dec,
        'ambiguities': AMBIGUITIES,
        'central_only': central_only,
        'runtime_s': time.time() - t0,
    }


# ---------------------------------------------------------------- comparison with Rust
def read_summary(path):
    with open(path, newline='') as fh:
        rows = [r for r in csv.reader(fh) if r and any(x.strip() for x in r)]
    if not rows:
        raise InputError('empty %s' % path)
    if [x.strip() for x in rows[0]] == ['config', 'key', 'value']:
        rows = rows[1:]
    out = {}
    for r in rows:
        if len(r) != 3:
            raise InputError('summary.csv row with %d fields: %r' % (len(r), r))
        cfg, key, val = (x.strip() for x in r)
        s = val.lower()
        try:
            v = float('nan') if s in ('', 'nan') else float(val)
        except ValueError:
            raise InputError('summary.csv non-numeric value %r for %s.%s' % (val, cfg, key))
        if key in out.setdefault(cfg, {}):
            raise InputError('duplicate %s.%s' % (cfg, key))
        out[cfg][key] = v
    need = ['central', 'central_half'] + [grid_name(L, ra) for L in GRID_L for ra in GRID_RA] + list(ARMS)
    for cfg in need:
        if cfg not in out:
            raise InputError('summary.csv missing config %s' % cfg)
        miss = [k for k in SUMMARY_KEYS if k not in out[cfg]]
        if miss:
            raise InputError('summary.csv config %s missing keys %s' % (cfg, ', '.join(miss)))
    return out


def analyse(rust, py):
    comps = []
    c_r, c_p = rust['central'], py['configs']['central']
    for k in SUMMARY_KEYS:
        if k == 'reachable':
            ok = int(c_r[k]) == int(c_p[k])
            d = 0.0 if ok else float('inf')
        else:
            d = rel_diff(c_p[k], c_r[k])
            both_nan = not math.isfinite(c_r[k]) and not math.isfinite(c_p[k] if c_p[k] is not None else float('nan'))
            ok = d <= TOL or both_nan
        comps.append({'field': 'central.' + k, 'rust': c_r[k], 'python': c_p[k], 'rel_diff': d, 'ok': bool(ok),
                      'validity': k in VALIDITY_KEYS or k == 'reachable'})
    descr = []
    for cfg, vals in rust.items():
        if cfg == 'central' or cfg not in py['configs']:
            continue
        for k in SUMMARY_KEYS:
            pv = py['configs'][cfg].get(k)
            if pv is None:
                continue
            d = rel_diff(pv, vals.get(k)) if k != 'reachable' else (0.0 if int(pv) == int(vals[k]) else float('inf'))
            descr.append({'field': '%s.%s' % (cfg, k), 'rust': vals.get(k), 'python': pv, 'rel_diff': d,
                          'ok': bool(d <= TOL or (not math.isfinite(vals.get(k, 0.0)) and not math.isfinite(pv)))})
    cross_ok = all(c['ok'] for c in comps if c['validity'])
    impl = py['implementation_check']
    step = []
    for k in STEP_KEYS:
        d = rel_diff(rust['central_half'][k], c_r[k])
        step.append({'measure': k, 'dt_1e-8': c_r[k], 'dt_5e-9': rust['central_half'][k], 'rel_change': d,
                     'ok': d <= TOL})
    step_ok = all(s['ok'] for s in step)
    reasons = []
    if not step_ok:
        reasons.append('Rust step halving changes a K1-K2 measure by more than 1 %')
    if not cross_ok:
        reasons.append('Python validator differs from Rust by more than 1 % on a registered quantity')
    if not impl['ok']:
        reasons.append('implementation check of the K+ rise times fails (Python)')
    unverified = bool(reasons)
    gv = {grid_name(L, ra): (bool(rust[grid_name(L, ra)]['reachable']), rust[grid_name(L, ra)]['half_width_s'])
          for L in GRID_L for ra in GRID_RA}
    dec = decisions(c_r, gv, unverified)
    dec_py = py['decisions']
    for k in ('K1_half_width', 'K2_amplitude', 'K2_dvdt_max'):
        dec[k]['python_value'] = dec_py[k]['value']
        dec[k]['python_status_by_window'] = dec_py[k]['status_by_window']
    dec['K3_grid_supported_count']['python_value'] = dec_py['K3_grid_supported_count']['value']
    return {'comparisons_central': comps, 'comparisons_descriptive': descr,
            'discrepancies': [c for c in comps if c['validity'] and not c['ok']],
            'descriptive_differences_over_1pct': [c for c in descr if not c['ok']],
            'validity': {'step_halving': step, 'step_halving_ok': step_ok, 'cross_validation_ok': cross_ok,
                         'implementation_check_ok': impl['ok'], 'unverified': unverified, 'reasons': reasons},
            'decisions': dec}


def _clean(o):
    if isinstance(o, float):
        return o if math.isfinite(o) else None
    if isinstance(o, dict):
        return {str(k): _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    return o


def _unclean(o):
    if o is None:
        return float('nan')
    if isinstance(o, dict):
        return {k: (_unclean(v) if k not in ('cause', 'alias_of', 'configs', 'reachable') else v) for k, v in o.items()}
    if isinstance(o, list):
        return [_unclean(v) for v in o]
    return o


def print_summary(py, an=None):
    lines = []
    keys = SUMMARY_KEYS[:-1]
    c = py['configs']['central']
    lines.append('central:')
    for k in keys:
        lines.append('  %-14s %s' % (k, c.get(k)))
    lines.append('  reachable      %s' % c.get('reachable'))
    lines.append('config           reach  P_Na        P_Kv1       thr(nA)  amp(mV)  hw(us)   dVdt(V/s)')
    for nm, r in py['configs'].items():
        def f(k, s=1.0, fmt='%.3f'):
            v = r.get(k)
            return fmt % (v * s) if v is not None and isinstance(v, float) and math.isfinite(v) else 'nan'
        lines.append('%-16s %-6s %-11s %-11s %-8s %-8s %-8s %s' % (
            nm, r.get('reachable'), f('p_na_m3_s', 1, '%.4g'), f('p_kv1_m3_s', 1, '%.4g'), f('threshold_a', 1e9),
            f('amplitude_v', 1e3, '%.2f'), f('half_width_s', 1e6, '%.1f'), f('dvdt_max_v_s', 1, '%.0f')))
    for k, d in py['decisions'].items():
        lines.append('python %s: %s' % (k, {x: d[x] for x in d if x in ('value', 'status', 'configs')}))
    lines.append('python step halving ok: %s; implementation check ok: %s' % (
        py['step_halving_ok'], py['implementation_check']['ok']))
    if an is not None:
        for k, d in an['decisions'].items():
            lines.append('RUST %s: %s' % (k, {x: d[x] for x in d if x in ('value', 'status', 'status_by_window')}))
        lines.append('cross-validation ok: %s; rust step halving ok: %s' % (
            an['validity']['cross_validation_ok'], an['validity']['step_halving_ok']))
        for c in an['discrepancies']:
            lines.append('DISCREPANCY %s rust=%s python=%s rel=%.3g' % (c['field'], c['rust'], c['python'], c['rel_diff']))
    lines.append('runtime %.0f s' % py.get('runtime_s', 0))
    return '\n'.join(lines)


def main(argv):
    args = argv[1:]
    jobs = os.cpu_count() or 1
    dt_grid = None
    reuse = False
    central_only = False
    pos = []
    i = 0
    while i < len(args):
        a = args[i]
        if a == '--jobs':
            jobs = int(args[i + 1])
            i += 1
        elif a == '--dt-grid':
            dt_grid = float(args[i + 1])
            i += 1
        elif a == '--reuse-python':
            reuse = True
        elif a == '--central-only':
            central_only = True
        else:
            pos.append(a)
        i += 1
    if len(pos) != 1:
        print('usage: python reference/validate_two_compartment.py <dir> [--jobs N] [--reuse-python] [--central-only]')
        return 1
    d = pos[0]
    os.makedirs(d, exist_ok=True)
    pr_path = os.path.join(d, 'python_results.json')
    if reuse and os.path.isfile(pr_path):
        with open(pr_path) as fh:
            py = _unclean(json.load(fh))
    else:
        py = run_python(jobs, dt_grid, central_only)
        with open(pr_path, 'w') as fh:
            json.dump(_clean(py), fh, indent=2)
    sp = os.path.join(d, 'summary.csv')
    if not os.path.isfile(sp):
        print(print_summary(py))
        print('no summary.csv: wrote %s only' % pr_path)
        return 0
    try:
        rust = read_summary(sp)
    except InputError as e:
        with open(os.path.join(d, 'analysis.json'), 'w') as fh:
            json.dump({'error': str(e)}, fh, indent=2)
        print('MALFORMED INPUT: %s' % e)
        return 1
    an = analyse(rust, py)
    an['study'] = 'K v0.28 two-compartment spike'
    an['ambiguities'] = AMBIGUITIES
    code = 0 if an['validity']['cross_validation_ok'] else 1
    an['exit_code'] = code
    with open(os.path.join(d, 'analysis.json'), 'w') as fh:
        json.dump(_clean(an), fh, indent=2)
    print(print_summary(py, an))
    return code


if __name__ == '__main__':
    sys.exit(main(sys.argv))
