"""Independent validator for study N (v0.28, series resistance in the calyx calibrations).

Written only from the frozen preregistrations
docs/science-superpowers/preregistrations/v0.28-series-resistance.md (study N) and
docs/science-superpowers/preregistrations/v0.28-two-compartment-spike.md (study K, whose model N
reuses), plus the Python study-K validator (reference/validate_two_compartment.py), whose model
functions are imported. No Rust code was read to write this file.

Usage:
    python reference/validate_series_resistance.py <dir> [--arms central,ideal|all] [--jobs N]
        [--step-check] [--reuse-python] [--reuse-params]

    --arms          arms computed in Python (default central,ideal; 'all' = the 8 registered arms).
    --step-check    also compute `central_half` in Python (calibrations at dt 5e-8, AP at 5e-9).
    --reuse-python  reuse <dir>/python_results.json instead of recomputing.
    --reuse-params  calibrations are recomputed fully, but the AP/TEA of each arm is run with the
                    calibrated parameters read from <dir>/summary.csv (Rust) instead of Python's.
                    Faster only in the sense of decoupling; reported in the JSON.

Always writes <dir>/python_results.json. If <dir>/summary.csv exists (columns arm,key,value), it
also writes <dir>/analysis.json (cross-validation at 1e-3 relative, validity rules, decisions
N1-N4 applied to the Rust values). Exit 1 on a discrepancy or malformed input, else 0.

Clamp model (SI units)
----------------------
Pipette current into C: I_p = (V_cmd - V_C)/Rs_res.
    C_C dV_C/dt = I_p - I_ion,C + (V_H - V_C)/R_ax
    C_H dV_H/dt = -I_ion,H - (V_H - V_C)/R_ax
Rs_res = 0: V_C is fixed at V_cmd (study K ideal clamp) and the record is
I_ion,C(V_C) - (V_H - V_C)/R_ax.
Optional first-order 5 kHz filter: tau_f dI_f/dt = I_rec - I_f, integrated in the same RK4.
Traynelis: I_corr = I (V_cmd - V_rev)/(V_cmd - V_rev - I Rs_res), V_rev = -66 mV.

Ambiguities of the registry and how they are resolved here (copied into the JSON outputs)
------------------------------------------------------------------------------------------
A1  Sign. The registry says I_reg = -I_p "with the outward-positive cell convention", which is
    self-contradictory (outward ionic current makes I_p > 0). The record used is I_p itself
    (outward K+ positive, Na+ inward negative); the Traynelis formula is only consistent with this
    sign (it must enlarge |I|, 14.1 -> 24.7 nA in Nakamura & Takahashi). Agreed with the Rust
    implementation (coordinator note A1).
A2  Pre-step state: exact steady state at the holding command. With Rs: V_C solves
    (V_hold - V_C)/Rs = I_ion,C,ss(V_C) - (V_H,ss(V_C) - V_C)/R_ax; V_H,ss by bisection; gates at
    steady state of their compartment voltage. Rs = 0: V_C = V_hold, V_H at its steady state. The
    filter state starts at the pre-step record. The step is applied at sample 0; samples 0..n.
A3  Calibrations are without leak (as in K; the leak depends on the calibrated densities). The
    registry's "the subtraction cancels the leak" is read as describing the real recordings.
A4  Na calibration: H has transient Na + INaP (E_Na of the calibration solutions, 10/153.25 mM,
    23 C, as the K validator), C has no channels (no K+, no Ca2+). Component = record(with) -
    record(without); measure = max over samples in [0, 10 ms] of -(component) (inward peak).
A5  Na integration step: the registry says dt = 1e-7 for all calibrations, but RK4 at 1e-7 is
    unstable for the Yang Na chain while V_H < ~-75 mV (beta(-100 mV) ~ 1.1e8 s^-1). Used:
    dt/10 for 0-1 ms and dt after (dt = 1e-7; control 5e-8). K+ protocols: uniform dt.
A6  K+ calibration channel sets: control = Kv3 (C) + Kv1 (H); "without Kv3" P_Kv3 = 0; "without
    Kv1" P_Kv1 = 0; no Na, INaP, Ca. K+ kinetics at 26 C without temperature factor, GHK with
    K 32.5/2.5 mM at 299.15 K. Amplitudes: each record at 10 ms corrected by Traynelis
    (V_cmd = +47 mV) before subtraction.
A7  Rise: component = record(with) - record(without), uncorrected (filtered in filter5k); levels
    0.1 and 0.9 x the component at the last sample (10 ms); first upward crossing from sample 0
    with linear interpolation.
A8  Root finding: the registry's geometric bisection (P_Kv3, kappa3, P_Kv1, kappa1 on
    [1e-2, 1e2] x study-K value; P_Na on [1e-3, 1e3] x study-J value) is replaced by a
    bracketed Illinois regula falsi in ln(x) to ~1e-12, starting from a local bracket around the
    current value and expanding to the registered bounds (unreachable if the target is not
    bracketed by the bounds). Its root lies within the bisection's 1e-8 tolerance, so the
    results agree to ~1e-8; the cycle count may differ by one in borderline cases (compared
    with tolerance +/-1). Cycles stop when all four parameters change <= 1e-7 relative over a
    cycle (max 60; otherwise unreachable); cycles = number of cycles run.
A9  Study-K reference values (bounds and the ideal validity rule) are recomputed with the
    study-K Python validator (closed-form kappa3/kappa1, linear P_Kv3, clamp P_Kv1 and P_Na). The
    study-K reference half width is 719.0915 us (K results); if summary.csv has an arm study_k,
    its values are also compared.
A10 Arms with Rs = 0 for one ion (na_only K+, k_only Na+, ideal) use the N procedure with the
    ideal clamp, not K's closed forms (coordinator note A3).
A11 AP: K's model with the calibrated P_Na, P_Kv3, kappa3, P_Kv1, kappa1; leak recalibrated for
    5.236 nS (K procedure); threshold bisection [0, 20 nA] to 1 pA (reported = hi); stimulus
    1.5 x threshold, 0.1 ms at 1 ms in H, RK4 dt 1e-8 to 6 ms; measures on V_C as in K.
A12 TEA: P_Kv3 = 0 on the calibrated model; leak conductances and reversal potentials unchanged;
    same initial state (-80 mV, steady gates); same absolute stimulus. Changes =
    value_TEA/value_control - 1.
A13 Decisions when `central` is unreachable: N1-N4 are not_supported with that cause. Window
    edges: N1 <= 300 us supported, (300, 450] same_order; N2 >= 2 supported, [1.3, 2) same_order;
    N3 >= 1 supported; N4 edges inclusive. N1 is flagged non-interpretable when N1 is supported
    and N4 not_supported.
A14 Comparison: relative tolerance 1e-3; NaN equals NaN; the TEA changes use an absolute floor of
    1e-6; cycles must agree within +/-1.
"""
import csv
import json
import math
import multiprocessing as mp
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import validate_calyx_spike as vj  # noqa: E402
import validate_two_compartment as vt  # noqa: E402

F, R = vj.F, vj.R
TOL = 1e-3
STEP_TOL = 0.01

V_REV_TRAY = -66e-3
TAU_FILTER = 1.0 / (2.0 * math.pi * 5000.0)
DT_CAL, DT_CAL_CTRL = 1e-7, 5e-8
DT_AP, DT_AP_CTRL = 1e-8, 5e-9
T_CAL = 10e-3
V_K_HOLD = -80e-3
V_AMP, V_RISE3, V_RISE1 = 47e-3, 40e-3, 0.0
I_KV3, I_KV1, I_NA = vt.I_KV3, vt.I_KV1, vt.I_NA
RISE3, RISE1 = 0.5e-3, 2.0e-3
K_RANGE, NA_RANGE = 1e2, 1e3
CYCLE_TOL, CYCLE_MAX = 1e-7, 60

ARM_SPECS = {
    'central':      {'rs_na': 2.125e6, 'rs_k': 2.1e6, 'traynelis': True, 'filter': False},
    'rs_low':       {'rs_na': 0.5e6, 'rs_k': 1.2e6, 'traynelis': True, 'filter': False},
    'rs_high':      {'rs_na': 3.75e6, 'rs_k': 3.0e6, 'traynelis': True, 'filter': False},
    'filter5k':     {'rs_na': 2.125e6, 'rs_k': 2.1e6, 'traynelis': True, 'filter': True},
    'no_traynelis': {'rs_na': 2.125e6, 'rs_k': 2.1e6, 'traynelis': False, 'filter': False},
    'na_only':      {'rs_na': 2.125e6, 'rs_k': 0.0, 'traynelis': True, 'filter': False},
    'k_only':       {'rs_na': 0.0, 'rs_k': 2.1e6, 'traynelis': True, 'filter': False},
    'ideal':        {'rs_na': 0.0, 'rs_k': 0.0, 'traynelis': True, 'filter': False},
}
ALL_ARMS = ['central', 'rs_low', 'rs_high', 'filter5k', 'no_traynelis', 'na_only', 'k_only', 'ideal']
PARAM_KEYS = ['p_na_m3_s', 'p_kv3_m3_s', 'kappa3', 'p_kv1_m3_s', 'kappa1']
SUMMARY_KEYS = PARAM_KEYS + ['cycles', 'threshold_a', 'half_width_s', 'amplitude_v', 'dvdt_max_v_s',
                             'vh_max_v', 'tea_half_width_change', 'tea_amplitude_change']
CHANGE_KEYS = ('tea_half_width_change', 'tea_amplitude_change')

K_REF_HALF_WIDTH = 7.190915e-4    # study K central half width (TWO_COMPARTMENT_SPIKE.md, 719 us)

N1_HW = (300e-6, 450e-6)
N2_RATIO = (1.3, 2.0)
N4_SUPPORTED = {'hw': (0.55, 0.81), 'amp': (0.01, 0.19)}
N4_SAME_ORDER_HW = (0.34, 1.36)

AMBIGUITIES = [line.strip() for line in __doc__.split('Ambiguities')[1].split('\n')
               if line.strip()[:1] == 'A' and line.strip()[1:2].isdigit()]


class InputError(Exception):
    pass


# ---------------------------------------------------------------- helpers
def traynelis(i, v_cmd, rs, v_rev=V_REV_TRAY):
    """Traynelis correction of a current recorded through a residual series resistance."""
    if rs == 0.0:
        return i
    return i * (v_cmd - v_rev) / (v_cmd - v_rev - i * rs)


def rise_10_90(trace, dt):
    """10-90 % rise with levels taken on the last sample; first upward crossings from sample 0."""
    final = trace[-1]
    out = []
    for frac in (0.1, 0.9):
        lv = frac * final
        t = None
        if trace[0] >= lv:
            t = 0.0
        else:
            for i in range(1, len(trace)):
                if trace[i] >= lv:
                    t = (i - 1) * dt + dt * (lv - trace[i - 1]) / (trace[i] - trace[i - 1])
                    break
        if t is None:
            return float('nan')
        out.append(t)
    return out[1] - out[0]


def _ghk_k_cal(v):
    """GHK K+ current per unit permeability at the K+ calibration conditions."""
    return vj.ghk_factor(v, vt.K_IN_CAL, vt.K_OUT_CAL, vt.T_KV_CAL)


def _bisect(fn, lo, hi, it=200):
    """Root of a function that is negative at lo and positive at hi."""
    flo = fn(lo)
    for _ in range(it):
        mid = 0.5 * (lo + hi)
        fm = fn(mid)
        if (fm < 0) == (flo < 0):
            lo, flo = mid, fm
        else:
            hi = mid
        if hi - lo < 1e-16:
            break
    return 0.5 * (lo + hi)


def steady_k(geo, p3, p1, rs, v_hold):
    """A2: steady pre-step state of the K+ protocol (V_H, w, V_C, n)."""
    r = geo['r_ax_ohm']

    def i_h(vh):
        return p1 * vt.w_inf(vh * 1e3) * _ghk_k_cal(vh)

    def i_c(vc):
        return p3 * vt.n_inf(vc * 1e3) ** 3 * _ghk_k_cal(vc)

    def vh_ss(vc):
        return _bisect(lambda vh: i_h(vh) + (vh - vc) / r, vc - 0.05, vc + 0.05)

    if rs > 0:
        vc = _bisect(lambda vc: i_c(vc) - (vh_ss(vc) - vc) / r - (v_hold - vc) / rs, v_hold - 0.05, v_hold + 0.05)
    else:
        vc = v_hold
    vh = vh_ss(vc)
    return [vh, vt.w_inf(vh * 1e3), vc, vt.n_inf(vc * 1e3)]


def steady_na(geo, p_na, g_p, e_na, rs, v_hold):
    """A2: steady pre-step state of the Na+ protocol (V_H, C1..I, p, V_C)."""
    r = geo['r_ax_ohm']

    def i_h(vh):
        return (p_na * vj.na_ss(vh)[3] * vj.ghk_factor(vh, vt.NA_IN_CAL, vt.NA_OUT_CAL, vt.T_NA_CAL)
                + g_p * _pinf(vh) * (vh - e_na))

    def vh_ss(vc):
        return _bisect(lambda vh: i_h(vh) + (vh - vc) / r, vc - 0.05, vc + 0.05)

    if rs > 0:
        # C has no channels: (V_hold - V_C)/Rs = -(V_H - V_C)/R_ax
        vc = _bisect(lambda vc: -(vh_ss(vc) - vc) / r - (v_hold - vc) / rs, v_hold - 0.05, v_hold + 0.05)
    else:
        vc = v_hold
    vh = vh_ss(vc)
    return [vh] + vj.na_ss(vh) + [_pinf(vh), vc]


def _pinf(v):
    return 1.0 / (1.0 + math.exp(-(v * 1e3 - vt.P_VH) / vt.P_K))


# ---------------------------------------------------------------- clamp records
def k_record(geo, p3, k3, p1, k1, rs, v_cmd, dt=DT_CAL, t_end=T_CAL, filt=False, v_hold=V_K_HOLD):
    """K+ protocol record (list over samples 0..n): I_p, or its filtered version."""
    c_h, c_c, r_ax = geo['c_h_f'], geo['c_c_f'], geo['r_ax_ohm']
    exp = math.exp
    fr = F / (R * vt.T_KV_CAL)
    kin, kout = vt.K_IN_CAL, vt.K_OUT_CAL
    d1 = vt.delta1(-20.1)
    d3 = vt.DELTA3
    s1 = 1e3 / k1
    s3 = 1e3 / k3
    third = -1.0 / 3.0
    ideal = rs == 0.0
    inv_rs = 0.0 if ideal else 1.0 / rs
    inv_tf = 1.0 / TAU_FILTER

    def ghk(v):
        u = fr * v
        e = exp(-u)
        x = F * (1.0 + 0.5 * u + u * u / 12.0) if -1e-6 < u < 1e-6 else F * u / (1.0 - e)
        return x * (kin - kout * e)

    def rec(vh, vc, n, vcmd):
        if ideal:
            return p3 * n * n * n * ghk(vc) - (vh - vc) / r_ax
        return (vcmd - vc) * inv_rs

    def f(vh, w, vc, n, fl):
        vmh = vh * 1e3
        vmc = vc * 1e3
        i_ax = (vh - vc) / r_ax
        i_h = p1 * w * ghk(vh)
        winf = 1.0 / (1.0 + exp(-(vmh + 20.1) / 12.8))
        rw = (vt.L_A * exp(vt.L_SA * (vmh - d1)) + vt.L_B * exp(-vt.L_SB * (vmh - d1))) * s1
        ninf = (1.0 + exp(-(vmc - vt.KV3_VH) / vt.KV3_K)) ** third
        rn = (vt.W3_A * exp(vt.W3_S * (vmc - d3)) + vt.W3_B) * s3
        if ideal:
            dvc = 0.0
            irec = p3 * n * n * n * ghk(vc) - i_ax
        else:
            irec = (v_cmd - vc) * inv_rs
            dvc = (irec - p3 * n * n * n * ghk(vc) + i_ax) / c_c
        return ((-i_h - i_ax) / c_h, (winf - w) * rw, dvc, (ninf - n) * rn,
                (irec - fl) * inv_tf if filt else 0.0)

    vh, w, vc, n = steady_k(geo, p3, p1, rs, v_hold)
    fl = rec(vh, vc, n, v_hold)          # pre-step record (filter state)
    if ideal:
        vc = v_cmd                       # ideal clamp: V_C jumps with the command
    out = [fl if filt else rec(vh, vc, n, v_cmd)]
    nst = int(round(t_end / dt))
    h2, h6 = 0.5 * dt, dt / 6.0
    for _ in range(nst):
        a = f(vh, w, vc, n, fl)
        b = f(vh + h2 * a[0], w + h2 * a[1], vc + h2 * a[2], n + h2 * a[3], fl + h2 * a[4])
        c = f(vh + h2 * b[0], w + h2 * b[1], vc + h2 * b[2], n + h2 * b[3], fl + h2 * b[4])
        d = f(vh + dt * c[0], w + dt * c[1], vc + dt * c[2], n + dt * c[3], fl + dt * c[4])
        vh += h6 * (a[0] + 2 * b[0] + 2 * c[0] + d[0])
        w += h6 * (a[1] + 2 * b[1] + 2 * c[1] + d[1])
        vc += h6 * (a[2] + 2 * b[2] + 2 * c[2] + d[2])
        n += h6 * (a[3] + 2 * b[3] + 2 * c[3] + d[3])
        fl += h6 * (a[4] + 2 * b[4] + 2 * c[4] + d[4])
        out.append(fl if filt else rec(vh, vc, n, v_cmd))
    return out


def na_record(geo, p_na, g_p, rs, dt=DT_CAL, filt=False, t_end=T_CAL):
    """Na+ protocol record (-100 -> -30 mV) on the A5 schedule; list over samples."""
    c_h, c_c, r_ax = geo['c_h_f'], geo['c_c_f'], geo['r_ax_ohm']
    exp = math.exp
    fr = F / (R * vt.T_NA_CAL)
    nin, nout = vt.NA_IN_CAL, vt.NA_OUT_CAL
    e_na = vj.nernst(nin, nout, vt.T_NA_CAL)
    na = [(1e3 * vj.NA_RATES[q][0], 1.0 / vj.NA_RATES[q][1]) for q in ('alpha', 'beta', 'gamma', 'delta', 'theta', 'eps')]
    v_hold, v_cmd = vt.V_NA_HOLD, vt.V_NA_STEP
    ideal = rs == 0.0
    inv_rs = 0.0 if ideal else 1.0 / rs
    inv_tf = 1.0 / TAU_FILTER
    rng = range(9)

    def f(y):
        v, c1, c2, c3, o, ii, pp, vc, fl = y
        vm = v * 1e3
        a = na[0][0] * exp(vm * na[0][1])
        b = na[1][0] * exp(vm * na[1][1])
        g = na[2][0] * exp(vm * na[2][1])
        d = na[3][0] * exp(vm * na[3][1])
        th = na[4][0] * exp(vm * na[4][1])
        ep = na[5][0] * exp(vm * na[5][1])
        u = fr * v
        e = exp(-u)
        x = F * (1.0 + 0.5 * u + u * u / 12.0) if -1e-6 < u < 1e-6 else F * u / (1.0 - e)
        i_ion = p_na * o * x * (nin - nout * e) + g_p * pp * (v - e_na)
        i_ax = (v - vc) / r_ax
        if ideal:
            irec, dvc = -i_ax, 0.0
        else:
            irec = (v_cmd - vc) * inv_rs
            dvc = (irec + i_ax) / c_c
        pinf = 1.0 / (1.0 + exp(-(vm - vt.P_VH) / vt.P_K))
        return [(-i_ion - i_ax) / c_h,
                -2 * a * c1 + b * c2,
                2 * a * c1 - (a + b) * c2 + 2 * b * c3,
                a * c2 - (2 * b + g) * c3 + d * o,
                g * c3 - (d + th) * o + ep * ii,
                th * o - ep * ii,
                (pinf - pp) / vt.TAU_P,
                dvc,
                (irec - fl) * inv_tf if filt else 0.0]

    def rec(y, vcmd):
        if ideal:
            return -(y[0] - y[7]) / r_ax
        return (vcmd - y[7]) * inv_rs

    y = steady_na(geo, p_na, g_p, e_na, rs, v_hold)
    y.append(rec(y, v_hold))
    if ideal:
        y[7] = v_cmd
    out = [y[8] if filt else rec(y, v_cmd)]
    t = 0.0
    for t_until, h in ((min(1e-3, t_end), dt / 10.0), (t_end, dt)):
        nst = int(round((t_until - t) / h))
        h2, h6 = 0.5 * h, h / 6.0
        for _ in range(nst):
            k1 = f(y)
            k2 = f([y[j] + h2 * k1[j] for j in rng])
            k3 = f([y[j] + h2 * k2[j] for j in rng])
            k4 = f([y[j] + h * k3[j] for j in rng])
            y = [y[j] + h6 * (k1[j] + 2.0 * k2[j] + 2.0 * k3[j] + k4[j]) for j in rng]
            out.append(y[8] if filt else rec(y, v_cmd))
        t = t_until
    return out


# ---------------------------------------------------------------- root finding (A8)
def solve_log(fn, target, x0, lo, hi, xtol=1e-12):
    """Increasing fn; returns x in [lo, hi] with fn(x) = target, or None if not bracketed.

    Illinois regula falsi on ln(x), starting from a +/-2 % bracket around x0 and expanding
    geometrically to the bounds."""
    ulo, uhi = math.log(lo), math.log(hi)
    u0 = min(max(math.log(x0), ulo), uhi)

    def g(u):
        return fn(math.exp(u)) - target
    width = math.log(1.02)
    a, b = max(ulo, u0 - width), min(uhi, u0 + width)
    ga, gb = g(a), g(b)
    while ga > 0:
        if a <= ulo:
            return None
        b, gb = a, ga
        width *= 4.0
        a = max(ulo, a - width)
        ga = g(a)
    while gb < 0:
        if b >= uhi:
            return None
        a, ga = b, gb
        width *= 4.0
        b = min(uhi, b + width)
        gb = g(b)
    if ga == 0:
        return math.exp(a)
    if gb == 0:
        return math.exp(b)
    side = 0
    for _ in range(200):
        c = (a * gb - b * ga) / (gb - ga)
        gc = g(c)
        if gc == 0 or b - a < xtol:
            return math.exp(c)
        if gc < 0:
            a, ga = c, gc
            if side == -1:
                gb *= 0.5
            side = -1
        else:
            b, gb = c, gc
            if side == 1:
                ga *= 0.5
            side = 1
        if b - a < xtol:
            break
    return math.exp(0.5 * (a + b))


# ---------------------------------------------------------------- calibrations
class KCalibrator:
    """Cyclic calibration of P_Kv3, kappa3, P_Kv1, kappa1 with caching of records."""

    def __init__(self, geo, rs, traynelis_on, filt, dt=DT_CAL):
        self.geo, self.rs, self.tray, self.filt, self.dt = geo, rs, traynelis_on, filt, dt
        self.cache = {}
        self.nsim = 0

    def record(self, v_cmd, p3, k3, p1, k1):
        if p3 == 0.0:
            k3 = 1.0
        if p1 == 0.0:
            k1 = 1.0
        key = (v_cmd, p3, k3, p1, k1)
        r = self.cache.get(key)
        if r is None:
            self.nsim += 1
            r = k_record(self.geo, p3, k3, p1, k1, self.rs, v_cmd, dt=self.dt, filt=self.filt)
            if v_cmd == V_AMP:
                r = r[-1]          # amplitude protocol: only the 10 ms sample is used
            self.cache[key] = r
            if len(self.cache) > 64:
                self.cache.pop(next(iter(self.cache)))
        return r

    def corr(self, i):
        return traynelis(i, V_AMP, self.rs) if self.tray else i

    def kv3_amp(self, x):
        p3, k3, p1, k1 = x
        return self.corr(self.record(V_AMP, p3, k3, p1, k1)) - self.corr(self.record(V_AMP, 0.0, k3, p1, k1))

    def kv1_amp(self, x):
        p3, k3, p1, k1 = x
        return self.corr(self.record(V_AMP, p3, k3, p1, k1)) - self.corr(self.record(V_AMP, p3, k3, 0.0, k1))

    def kv3_rise(self, x):
        p3, k3, p1, k1 = x
        a = self.record(V_RISE3, p3, k3, p1, k1)
        b = self.record(V_RISE3, 0.0, k3, p1, k1)
        return rise_10_90([u - v for u, v in zip(a, b)], self.dt)

    def kv1_rise(self, x):
        p3, k3, p1, k1 = x
        a = self.record(V_RISE1, p3, k3, p1, k1)
        b = self.record(V_RISE1, p3, k3, 0.0, k1)
        return rise_10_90([u - v for u, v in zip(a, b)], self.dt)

    def run(self, k_ref):
        x = list(k_ref)
        steps = [(0, self.kv3_amp, I_KV3), (1, self.kv3_rise, RISE3),
                 (2, self.kv1_amp, I_KV1), (3, self.kv1_rise, RISE1)]
        history = []
        for cyc in range(1, CYCLE_MAX + 1):
            old = list(x)
            for idx, fn, target in steps:
                def h(val, idx=idx, fn=fn):
                    y = list(x)
                    y[idx] = val
                    return fn(y)
                r = solve_log(h, target, x[idx], k_ref[idx] / K_RANGE, k_ref[idx] * K_RANGE)
                if r is None:
                    return {'reachable': False, 'cycles': cyc, 'failed_parameter': idx, 'x': x,
                            'history': history, 'nsim': self.nsim}
                x[idx] = r
            ch = max(abs(x[i] - old[i]) / abs(old[i]) for i in range(4))
            history.append({'cycle': cyc, 'x': list(x), 'max_rel_change': ch})
            if ch <= CYCLE_TOL:
                return {'reachable': True, 'cycles': cyc, 'x': x, 'history': history, 'nsim': self.nsim,
                        'achieved': {'kv3_amp_a': self.kv3_amp(x), 'kv3_rise_s': self.kv3_rise(x),
                                     'kv1_amp_a': self.kv1_amp(x), 'kv1_rise_s': self.kv1_rise(x)}}
        return {'reachable': False, 'cycles': CYCLE_MAX, 'x': x, 'history': history, 'nsim': self.nsim,
                'cause': 'no convergence in 60 cycles'}


def na_peak(geo, p_na, rs, filt, dt=DT_CAL, without=None):
    with_ = na_record(geo, p_na, vt.G_P, rs, dt=dt, filt=filt)
    if without is None:
        without = na_record(geo, 0.0, 0.0, rs, dt=dt, filt=filt)
    best, ib = 0.0, 0
    for i, (a, b) in enumerate(zip(with_, without)):
        if b - a > best:
            best, ib = b - a, i
    return best, ib


def calibrate_na(geo, rs, filt, p_j, p_guess, dt=DT_CAL):
    without = na_record(geo, 0.0, 0.0, rs, dt=dt, filt=filt)
    p = solve_log(lambda q: na_peak(geo, q, rs, filt, dt, without)[0], I_NA, p_guess,
                  p_j / NA_RANGE, p_j * NA_RANGE)
    if p is None:
        return None, {}
    pk, ib = na_peak(geo, p, rs, filt, dt, without)
    return p, {'peak_a': pk, 'peak_sample': ib}


# ---------------------------------------------------------------- study K reference
def k_reference():
    """A9: study K central parameters from the study-K Python validator (and J densities)."""
    j = vj.calibrate()
    geo = vt.geometry(20.0, 100.0)
    k3 = vt.calibrate_kappa3()
    k1 = vt.calibrate_kappa1()
    p3 = vt.calibrate_p_kv3(k3)[0]
    p1, _ = vt.calibrate_density(lambda p: vt.kv1_clamp_current(p, geo, k1, -20.1, 12.8), vt.I_KV1, j['kv1']['p'])
    return {'p_kv3_m3_s': p3, 'kappa3': k3, 'p_kv1_m3_s': p1, 'kappa1': k1,
            'p_j_na': j['na']['p'], 'p_j_kv1': j['kv1']['p']}


def k_reference_na(p_j_na):
    geo = vt.geometry(20.0, 100.0)
    p, _ = vt.calibrate_density(lambda p: vt.na_clamp_current(p, geo, vt.G_P)[0], vt.I_NA, p_j_na)
    return p


# ---------------------------------------------------------------- AP
def model_parameters(cal):
    par = dict(vt.geometry(20.0, 100.0))
    par.update(kappa3=cal['kappa3'], kappa1=cal['kappa1'], delta3_v=vt.DELTA3 * 1e-3,
               delta1_v=vt.delta1(-20.1) * 1e-3, q10=3.0, kv1_vh=-20.1, kv1_k=12.8, g_p=vt.G_P,
               g_ca=vt.G_CA, e_na=vj.nernst(vt.NA_IN, vt.NA_OUT, vt.T_MODEL),
               p_kv3_m3_s=cal['p_kv3_m3_s'], p_kv1_m3_s=cal['p_kv1_m3_s'], p_na_m3_s=cal['p_na_m3_s'])
    par.update(vt.calibrate_leak(par))
    return par


def run_ap(cal, dt=DT_AP):
    par = model_parameters(cal)
    out = {'g_l_s_per_f': par['g_l_s_per_f'], 'leak_incoherent': par['design_incoherence']}
    thr = vt.find_threshold(par, dt)
    out['threshold_a'] = thr
    if not math.isfinite(thr):
        out.update({k: float('nan') for k in SUMMARY_KEYS[6:]})
        return out
    stim = 1.5 * thr
    sim = vt.simulate_ap(par, stim, dt=dt)
    m = vj.ap_measures(sim['vc'], dt, sim['i_stim_start'], sim['dvdt_max'])
    out.update(half_width_s=m['half_width_s'], amplitude_v=m['amplitude_v'], dvdt_max_v_s=m['dvdt_max_v_s'],
               vh_max_v=max(sim['vh']), v0_v=m['v0_v'], vmax_v=m['vmax_v'], stim_a=stim)
    tea = dict(par)
    tea['p_kv3_m3_s'] = 0.0
    st = vt.simulate_ap(tea, stim, dt=dt)
    mt = vj.ap_measures(st['vc'], dt, st['i_stim_start'], st['dvdt_max'])
    out.update(tea_half_width_s=mt['half_width_s'], tea_amplitude_v=mt['amplitude_v'],
               tea_half_width_change=mt['half_width_s'] / m['half_width_s'] - 1.0,
               tea_amplitude_change=mt['amplitude_v'] / m['amplitude_v'] - 1.0)
    return out


# ---------------------------------------------------------------- one arm
def run_arm(task):
    name, kref, reuse_cal = task
    t0 = time.time()
    if name == 'k_reference_na':
        return name, {'p_na_m3_s': k_reference_na(kref['p_j_na']), 'runtime_s': time.time() - t0}
    base = 'central' if name == 'central_half' else name
    spec = ARM_SPECS[base]
    dt_cal = DT_CAL_CTRL if name == 'central_half' else DT_CAL
    dt_ap = DT_AP_CTRL if name == 'central_half' else DT_AP
    geo = vt.geometry(20.0, 100.0)
    out = {'spec': spec, 'dt_cal_s': dt_cal, 'dt_ap_s': dt_ap}
    p_na, na_info = calibrate_na(geo, spec['rs_na'], spec['filter'], kref['p_j_na'],
                                 kref.get('p_na_m3_s', kref['p_j_na']), dt_cal)
    out['na_info'] = na_info
    out['na_runtime_s'] = time.time() - t0
    kc = KCalibrator(geo, spec['rs_k'], spec['traynelis'], spec['filter'], dt_cal)
    k_ref = [kref['p_kv3_m3_s'], kref['kappa3'], kref['p_kv1_m3_s'], kref['kappa1']]
    kres = kc.run(k_ref)
    out['k_info'] = kres
    out['cycles'] = kres['cycles']
    reach = p_na is not None and kres['reachable']
    out['reachable'] = reach
    if not reach:
        out.update({k: float('nan') for k in SUMMARY_KEYS if k != 'cycles'})
        out['cause'] = 'Na unreachable' if p_na is None else kres.get('cause', 'K+ target unreachable')
        out['runtime_s'] = time.time() - t0
        return name, out
    cal = {'p_na_m3_s': p_na, 'p_kv3_m3_s': kres['x'][0], 'kappa3': kres['x'][1],
           'p_kv1_m3_s': kres['x'][2], 'kappa1': kres['x'][3]}
    out.update(cal)
    out['cal_runtime_s'] = time.time() - t0
    ap_cal = cal
    if reuse_cal is not None:
        ap_cal = reuse_cal
        out['ap_parameters_from_rust'] = True
    out.update(run_ap(ap_cal, dt_ap))
    if name == 'ideal' and reuse_cal is None:
        matched = dict(cal, kappa1=kref['kappa1'])
        params = model_parameters(matched)
        threshold = vt.find_threshold(params, dt_ap)
        width = float('nan')
        if math.isfinite(threshold):
            sim = vt.simulate_ap(params, 1.5 * threshold, dt=dt_ap)
            width = vj.ap_measures(sim['vc'], dt_ap, sim['i_stim_start'], sim['dvdt_max'])['half_width_s']
        out['matched_kv1_half_width_s'] = width
    out['runtime_s'] = time.time() - t0
    return name, out


# ---------------------------------------------------------------- decisions
def rel_diff(a, b):
    if a is None or b is None:
        return float('inf')
    if not (math.isfinite(a) and math.isfinite(b)):
        return 0.0 if (not math.isfinite(a) and not math.isfinite(b)) else float('inf')
    if a == b:
        return 0.0
    return abs(a - b) / max(abs(b), 1e-300)


def _fin(x):
    return x is not None and isinstance(x, (int, float)) and math.isfinite(x)


def decide(arms):
    """N1-N4 from {arm: values}; status_by_window (validity applied by the caller)."""
    c = arms.get('central', {})
    i = arms.get('ideal', {})
    out = {}
    reach = _fin(c.get('half_width_s')) and _fin(c.get('p_na_m3_s'))
    cause = None if reach else 'central unreachable'
    hw = c.get('half_width_s')
    if not reach:
        n1 = 'not_supported'
    elif hw <= N1_HW[0]:
        n1 = 'supported'
    elif hw <= N1_HW[1]:
        n1 = 'same_order'
    else:
        n1 = 'not_supported'
    out['N1_half_width'] = {'value': hw, 'status_by_window': n1, 'cause': cause}
    r2 = c.get('p_na_m3_s') / i['p_na_m3_s'] if reach and _fin(i.get('p_na_m3_s')) else float('nan')
    n2 = ('supported' if r2 >= N2_RATIO[1] else 'same_order' if r2 >= N2_RATIO[0] else 'not_supported') \
        if math.isfinite(r2) else 'not_supported'
    out['N2_p_na_ratio'] = {'value': r2, 'status_by_window': n2, 'cause': cause}
    r3 = c.get('kappa3') / i['kappa3'] if reach and _fin(i.get('kappa3')) else float('nan')
    n3 = ('supported' if r3 >= 1.0 else 'not_supported') if math.isfinite(r3) else 'not_supported'
    out['N3_kappa3_ratio'] = {'value': r3, 'status_by_window': n3, 'cause': cause}
    dh, da = c.get('tea_half_width_change'), c.get('tea_amplitude_change')
    if reach and _fin(dh) and _fin(da):
        if (N4_SUPPORTED['hw'][0] <= dh <= N4_SUPPORTED['hw'][1]
                and N4_SUPPORTED['amp'][0] <= da <= N4_SUPPORTED['amp'][1]):
            n4 = 'supported'
        elif N4_SAME_ORDER_HW[0] <= dh <= N4_SAME_ORDER_HW[1]:
            n4 = 'same_order'
        else:
            n4 = 'not_supported'
    else:
        n4 = 'not_supported'
    out['N4_tea'] = {'value_half_width_change': dh, 'value_amplitude_change': da, 'status_by_window': n4,
                     'cause': cause}
    out['N1_half_width']['interpretable'] = not (n1 == 'supported' and n4 == 'not_supported')
    return out


def apply_validity(dec, unverified):
    for k in dec:
        dec[k]['status'] = 'unverified' if unverified else dec[k]['status_by_window']
    return dec


def ideal_vs_k(ideal, kref, k_hw=K_REF_HALF_WIDTH):
    rows = []
    for k in ('p_na_m3_s', 'p_kv3_m3_s', 'kappa3'):
        d = rel_diff(ideal.get(k), kref.get(k))
        rows.append({'key': k, 'ideal': ideal.get(k), 'study_k': kref.get(k), 'rel_diff': d, 'ok': d <= TOL})
    d = rel_diff(ideal.get('half_width_s'), k_hw)
    rows.append({'key': 'half_width_s', 'ideal': ideal.get('half_width_s'), 'study_k': k_hw, 'rel_diff': d,
                 'ok': d <= STEP_TOL})
    for k in ('p_kv1_m3_s', 'kappa1'):   # reported, not a validity condition
        rows.append({'key': k, 'ideal': ideal.get(k), 'study_k': kref.get(k),
                     'rel_diff': rel_diff(ideal.get(k), kref.get(k)), 'ok': True, 'informative': True})
    return rows, all(r['ok'] for r in rows)


def step_check(c, ch):
    rows = []
    for k in PARAM_KEYS + ['half_width_s']:
        d = rel_diff(ch.get(k), c.get(k))
        rows.append({'key': k, 'base': c.get(k), 'control': ch.get(k), 'rel_change': d, 'ok': d <= STEP_TOL})
    return rows, all(r['ok'] for r in rows)


# ---------------------------------------------------------------- Python run
def run_python(arms, jobs, step, reuse_cal_by_arm=None, partial_dir=None):
    t0 = time.time()
    kref = k_reference()
    names = list(arms) + (['central_half'] if step else []) + ['k_reference_na']
    tasks = [(n, kref, (reuse_cal_by_arm or {}).get(n)) for n in names]
    res = {}

    def done(name, out):
        res[name] = out
        print('[%6.0f s] finished %s' % (time.time() - t0, name), flush=True)
        if partial_dir is not None:     # progress files, so a long run can be inspected
            with open(os.path.join(partial_dir, 'python_partial_%s.json' % name), 'w') as fh:
                json.dump(_clean(out), fh, indent=2)
    if jobs > 1:
        with mp.Pool(min(jobs, len(tasks))) as pool:
            for name, out in pool.imap_unordered(run_arm, tasks, chunksize=1):
                done(name, out)
    else:
        for t in tasks:
            done(*run_arm(t))
    kref['p_na_m3_s'] = res.pop('k_reference_na')['p_na_m3_s']
    py = {'study': 'N v0.28 series resistance (Python validator)', 'k_reference': kref, 'arms': res,
          'ambiguities': AMBIGUITIES, 'runtime_s': time.time() - t0}
    if 'ideal' in res:
        for a, v in res.items():
            v['ratios_vs_ideal'] = {k: (v.get(k) / res['ideal'][k] if _fin(v.get(k)) and _fin(res['ideal'].get(k))
                                        else float('nan')) for k in PARAM_KEYS}
        py['ideal_vs_k'], ok_k = ideal_vs_k(res['ideal'], kref)
    else:
        ok_k = None
    ok_step = None
    if 'central_half' in res and 'central' in res:
        py['step_check'], ok_step = step_check(res['central'], res['central_half'])
    py['ideal_vs_k_ok'], py['step_check_ok'] = ok_k, ok_step
    if 'central' in res and 'ideal' in res:
        py['decisions'] = apply_validity(decide(res), ok_k is False or ok_step is False)
    return py


# ---------------------------------------------------------------- Rust comparison
def read_summary(path):
    with open(path, newline='') as fh:
        rows = [r for r in csv.reader(fh) if r and any(x.strip() for x in r)]
    if not rows:
        raise InputError('empty %s' % path)
    if [x.strip() for x in rows[0]] == ['arm', 'key', 'value']:
        rows = rows[1:]
    out = {}
    for r in rows:
        if len(r) != 3:
            raise InputError('summary.csv row with %d fields: %r' % (len(r), r))
        arm, key, val = (x.strip() for x in r)
        try:
            v = float('nan') if val.lower() in ('', 'nan') else float(val)
        except ValueError:
            raise InputError('summary.csv non-numeric value %r for %s.%s' % (val, arm, key))
        if key in out.setdefault(arm, {}):
            raise InputError('duplicate %s.%s' % (arm, key))
        out[arm][key] = v
    for arm in ('central', 'ideal'):
        if arm not in out:
            raise InputError('summary.csv missing arm %s' % arm)
    for arm in ALL_ARMS:
        if arm in out:
            miss = [k for k in SUMMARY_KEYS if k not in out[arm]]
            if miss:
                raise InputError('summary.csv arm %s missing keys %s' % (arm, ', '.join(miss)))
    return out


def compare_value(key, rust, py):
    if key == 'cycles':
        if _fin(rust) and _fin(py):
            d = abs(rust - py)
            return d, d <= 1
        return float('inf'), (not _fin(rust) and not _fin(py))
    d = rel_diff(py, rust)
    if key in CHANGE_KEYS and _fin(py) and _fin(rust) and abs(py - rust) <= 1e-6:
        return d, True
    return d, d <= TOL


def matched_kv1_control(rust, py):
    key = 'matched_kv1_half_width_s'
    r, p = rust['ideal'].get(key), py['arms'].get('ideal', {}).get(key)
    finite = all(v is not None and math.isfinite(v) and v > 0 for v in (r, p))
    errors = dict(rust_vs_k=rel_diff(r, K_REF_HALF_WIDTH),
                  python_vs_k=rel_diff(p, K_REF_HALF_WIDTH),
                  rust_vs_python=rel_diff(r, p))
    passed = finite and errors['rust_vs_k'] <= 0.01 and errors['python_vs_k'] <= 0.01 \
        and errors['rust_vs_python'] <= 0.001
    return dict(rust_s=r, python_s=p, k_s=K_REF_HALF_WIDTH, errors=errors,
                status='verified' if passed else 'unverified' if finite else 'not_evaluable')


def analyse(rust, py):
    comps = []
    for arm, vals in py['arms'].items():
        if arm not in rust:
            comps.append({'field': arm, 'ok': False, 'note': 'arm missing in summary.csv'})
            continue
        for k in SUMMARY_KEYS:
            if arm == 'central_half' and k not in rust[arm]:
                continue
            pv = vals.get(k)
            d, ok = compare_value(k, rust[arm].get(k), pv)
            comps.append({'field': '%s.%s' % (arm, k), 'rust': rust[arm].get(k), 'python': pv,
                          'diff': d, 'ok': bool(ok)})
    kref = py['k_reference']
    if 'study_k' in rust:
        for k in PARAM_KEYS:
            if k in rust['study_k']:
                d = rel_diff(kref.get(k), rust['study_k'][k])
                comps.append({'field': 'study_k.' + k, 'rust': rust['study_k'][k], 'python': kref.get(k),
                              'diff': d, 'ok': d <= TOL})
    cross_ok = all(c['ok'] for c in comps)
    # validity on Rust values
    ivk, ivk_ok = ideal_vs_k(rust['ideal'], rust.get('study_k', kref))
    if 'central_half' in rust:
        stp, stp_ok = step_check(rust['central'], rust['central_half'])
    else:
        stp, stp_ok = [], None
    reasons = []
    if not ivk_ok:
        reasons.append('ideal does not reproduce study K (P_Na, P_Kv3, kappa3 <= 1e-3; half width <= 1 %)')
    if stp_ok is False:
        reasons.append('central changes more than 1 % with the control steps')
    if stp_ok is None:
        reasons.append('step control not checkable: no central_half in summary.csv')
    if not cross_ok:
        reasons.append('Python validator does not reproduce Rust within 1e-3')
    unverified = bool(reasons)
    dec = apply_validity(decide(rust), unverified)
    if 'decisions' in py:
        for k in dec:
            dec[k]['python_status_by_window'] = py['decisions'][k]['status_by_window']
    return {'comparisons': comps, 'discrepancies': [c for c in comps if not c['ok']],
            'validity': {'ideal_vs_study_k': ivk, 'ideal_vs_study_k_ok': ivk_ok, 'step_control': stp,
                         'step_control_ok': stp_ok, 'cross_validation_ok': cross_ok,
                         'unverified': unverified, 'reasons': reasons},
            'decisions': dec}


# ---------------------------------------------------------------- IO
def _clean(o):
    if isinstance(o, bool) or o is None:
        return o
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
        return {k: _unclean(v) for k, v in o.items()}
    if isinstance(o, list):
        return [_unclean(v) for v in o]
    return o


def print_summary(py, an=None):
    lines = ['arm            ' + ' '.join('%-13s' % k[:13] for k in SUMMARY_KEYS)]
    for arm, v in py['arms'].items():
        lines.append('%-14s ' % arm + ' '.join('%-13.6g' % v[k] if _fin(v.get(k)) else '%-13s' % 'nan'
                                               for k in SUMMARY_KEYS))
    lines.append('study K ref: %s' % {k: py['k_reference'].get(k) for k in PARAM_KEYS})
    if 'decisions' in py:
        for k, d in py['decisions'].items():
            lines.append('python %s: %s' % (k, d['status']))
    lines.append('python ideal vs K ok: %s; step check ok: %s' % (py.get('ideal_vs_k_ok'), py.get('step_check_ok')))
    if an is not None:
        for k, d in an['decisions'].items():
            lines.append('RUST %s: %s (window %s)' % (k, d['status'], d['status_by_window']))
        lines.append('cross-validation ok: %s; reasons: %s' % (an['validity']['cross_validation_ok'],
                                                              an['validity']['reasons']))
        for c in an['discrepancies']:
            lines.append('DISCREPANCY %s rust=%s python=%s diff=%s' % (c['field'], c.get('rust'), c.get('python'),
                                                                       c.get('diff')))
    lines.append('runtime %.0f s' % py.get('runtime_s', 0))
    return '\n'.join(lines)


def main(argv):
    args = argv[1:]
    require_matched = '--require-matched-kv1' in args
    if require_matched:
        args.remove('--require-matched-kv1')
    jobs = os.cpu_count() or 1
    arms = ['central', 'ideal']
    step = reuse = reuse_params = False
    pos = []
    i = 0
    while i < len(args):
        a = args[i]
        if a == '--jobs':
            jobs = int(args[i + 1])
            i += 1
        elif a == '--arms':
            arms = ALL_ARMS if args[i + 1] == 'all' else args[i + 1].split(',')
            i += 1
        elif a == '--step-check':
            step = True
        elif a == '--reuse-python':
            reuse = True
        elif a == '--reuse-params':
            reuse_params = True
        else:
            pos.append(a)
        i += 1
    if len(pos) != 1 or any(a not in ARM_SPECS for a in arms):
        print(__doc__.split('Clamp model')[0])
        return 1
    d = pos[0]
    os.makedirs(d, exist_ok=True)
    sp = os.path.join(d, 'summary.csv')
    rust = None
    if os.path.isfile(sp):
        try:
            rust = read_summary(sp)
        except InputError as e:
            with open(os.path.join(d, 'analysis.json'), 'w') as fh:
                json.dump({'error': str(e)}, fh, indent=2)
            print('MALFORMED INPUT: %s' % e)
            return 1
    elif require_matched:
        error = '--require-matched-kv1 needs summary.csv for independent Rust/Python verification'
        with open(os.path.join(d, 'analysis.json'), 'w') as fh:
            json.dump({'error': error, 'matched_kv1_control': {'status': 'not_evaluable'},
                       'exit_code': 1}, fh, indent=2)
        print(error)
        return 1
    pr = os.path.join(d, 'python_results.json')
    if reuse and os.path.isfile(pr):
        with open(pr) as fh:
            py = _unclean(json.load(fh))
    else:
        reuse_cal = None
        if reuse_params:
            if rust is None:
                print('--reuse-params needs summary.csv')
                return 1
            reuse_cal = {a: {k: rust[a][k] for k in PARAM_KEYS} for a in arms if a in rust}
            if step and 'central_half' in rust:
                reuse_cal['central_half'] = {k: rust['central_half'][k] for k in PARAM_KEYS}
        py = run_python(arms, jobs, step, reuse_cal, partial_dir=d)
        py['reuse_params'] = reuse_params
        with open(pr, 'w') as fh:
            json.dump(_clean(py), fh, indent=2)
    if rust is None:
        print(print_summary(py))
        print('no summary.csv: wrote %s only' % pr)
        return 0
    an = analyse(rust, py)
    an['study'] = 'N v0.28 series resistance'
    an['ambiguities'] = AMBIGUITIES
    an['python_arms'] = list(py['arms'])
    an['reuse_params'] = bool(py.get('reuse_params'))
    an['matched_kv1_control'] = matched_kv1_control(rust, py)
    matched_ok = an['matched_kv1_control']['status'] == 'verified'
    code = 0 if an['validity']['cross_validation_ok'] and (not require_matched or matched_ok) else 1
    an['exit_code'] = code
    with open(os.path.join(d, 'analysis.json'), 'w') as fh:
        json.dump(_clean(an), fh, indent=2)
    print(print_summary(py, an))
    return code


if __name__ == '__main__':
    sys.exit(main(sys.argv))
