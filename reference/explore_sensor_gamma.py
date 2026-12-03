"""Exploratory check (not a preregistered study), recorded as U-2026-018.

Release probability of three five-site Ca2+ sensors driven by the same local
Ca2+ transient: a Gaussian with the peak and half-width that Kochubey et al.
2009 (J Physiol 587:3009, PMC2718258, Fig. 5-6, P12-15, 21-24 C) measured at
the sensor, 35.1 uM and 320 us. The Gaussian shape is our assumption.

- Lou, Scheuss & Schneggenburger 2005 (Nature 435:497): kon 1e8 /M/s,
  koff 4000 /s, b 0.5, allosteric fusion l+ f^i with l+ 2e-4 /s, f 31.3.
- Kochubey et al. 2009, P12-15 fit: kon 1.15e8 /M/s, koff 7900 /s, b 0.26,
  fusion gamma 6960 /s from the fully bound state only.
- Same, with the fusion rate printed in Nakamura et al. 2015 (Neuron 85:145),
  Table S2: 0.696 /ms = 696 /s, which cites Kochubey 2009.

Independent of the Rust code: plain RK4 with a step-halving check.
Usage: python reference/explore_sensor_gamma.py [dt_s]
"""
import math
import sys

PEAK_M = 35.1e-6
FWHM_S = 320e-6
REST_M = 0.05e-6

SENSORS = {
    'lou_2005': dict(kon=1e8, koff=4000.0, b=0.5, fuse=lambda i: 2e-4 * 31.3 ** i),
    'kochubey_2009': dict(kon=1.15e8, koff=7900.0, b=0.26, fuse=lambda i: 6960.0 if i == 5 else 0.0),
    'nakamura_table_s2': dict(kon=1.15e8, koff=7900.0, b=0.26, fuse=lambda i: 696.0 if i == 5 else 0.0),
}


def ca_transient(t, t0=1e-3):
    sigma = FWHM_S / (2 * math.sqrt(2 * math.log(2)))
    return REST_M + PEAK_M * math.exp(-0.5 * ((t - t0) / sigma) ** 2)


def rhs(x, ca, kon, koff, b, fuse):
    """x[0..5]: fraction with i Ca2+ bound; x[6]: fused (absorbing)."""
    d = [0.0] * 7
    for i in range(6):
        if i < 5:
            r = (5 - i) * kon * ca * x[i]
            d[i] -= r
            d[i + 1] += r
        if i > 0:
            r = i * koff * b ** (i - 1) * x[i]
            d[i] -= r
            d[i - 1] += r
        f = fuse(i) * x[i]
        d[i] -= f
        d[6] += f
    return d


def fusion_probability(kon, koff, b, fuse, dt=4e-8, t_end=3e-3):
    x = [1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
    n = int(round(t_end / dt))
    for k in range(n):
        t = k * dt
        k1 = rhs(x, ca_transient(t), kon, koff, b, fuse)
        k2 = rhs([a + dt / 2 * v for a, v in zip(x, k1)], ca_transient(t + dt / 2), kon, koff, b, fuse)
        k3 = rhs([a + dt / 2 * v for a, v in zip(x, k2)], ca_transient(t + dt / 2), kon, koff, b, fuse)
        k4 = rhs([a + dt * v for a, v in zip(x, k3)], ca_transient(t + dt), kon, koff, b, fuse)
        x = [a + dt / 6 * (p + 2 * q + 2 * r + s) for a, p, q, r, s in zip(x, k1, k2, k3, k4)]
    if abs(sum(x) - 1.0) > 1e-9 or min(x) < -1e-12:
        raise ValueError('occupancy not conserved')
    return x[6]


def main():
    dt = float(sys.argv[1]) if len(sys.argv) > 1 else 4e-8
    for name, p in SENSORS.items():
        a = fusion_probability(**p, dt=dt)
        h = fusion_probability(**p, dt=dt / 2)
        print(f'{name:18s} P_fusion {a:.5f}  half-step {h:.5f}  rel.diff {abs(a - h) / a:.1e}')


if __name__ == '__main__':
    main()
