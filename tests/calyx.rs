use neurogenesis_atomic_core::calyx::{
    kv1_yang_2014, kv3_yang_2014, sodium_yang_2014, Rate, YANG_2014_FIT_TEMPERATURE_K,
};

#[test]
fn published_units_convert_to_si() {
    let r = Rate::from_ms_mv(1.78, 1.0 / 23.3);
    assert_eq!(r.a_per_s, 1780.0);
    assert!((r.at(-0.010) - 1780.0 * (-10.0f64 / 23.3).exp()).abs() < 1e-9);
    assert!((YANG_2014_FIT_TEMPERATURE_K - 295.15).abs() < 1e-12);
}

#[test]
fn rates_match_the_published_tables_at_minus_20_mv() {
    let v = -0.020;
    let (f, b) = sodium_yang_2014().rates(v);
    let mv = -20.0f64;
    assert!((f[0] - 2.0 * 48.9e3 * (mv / 128.4).exp()).abs() < 1e-6);
    assert!((b[1] - 2.0 * 1.46e3 * (-mv / 8.9).exp()).abs() < 1e-6);
    assert!((f[3] - 7.8e3 * (mv / 35.9).exp()).abs() < 1e-6);
    assert!((b[3] - 0.01e3 * (-mv / 18.0).exp()).abs() < 1e-9);
    let (f, b) = kv3_yang_2014().rates(v);
    assert!((f[0] - 4.0 * 1.097e3 * (mv / 57.404).exp()).abs() < 1e-6);
    assert!((b[3] - 4.0 * 0.794e3 * (-mv / 79.264).exp()).abs() < 1e-6);
    assert_eq!((f[4], b[4]), (33.750e3, 74.360e3));
    let (f, b) = kv1_yang_2014().rates(v);
    assert!((f[3] - 1.204e3 * (mv / 37.574).exp()).abs() < 1e-6);
    assert!((b[0] - 0.360e3 * (-mv / 230.0).exp()).abs() < 1e-6);
    assert_eq!((f[4], b[4]), (245.488e3, 132.566e3));
}

#[test]
fn integration_converges_to_the_detailed_balance_steady_state() {
    for ch in [sodium_yang_2014(), kv3_yang_2014(), kv1_yang_2014()] {
        for &v in &[-0.080, -0.040, 0.0, 0.030] {
            let mut x = vec![0.0; ch.states()];
            x[0] = 1.0;
            // Na C2->C1 at -80 mV is 2 beta ~ 2.3e7 /s: explicit RK4 needs dt
            // well below 1e-7 s there (stiffness of the scheme at rest).
            for _ in 0..2_000_000 {
                ch.step_rk4(&mut x, v, 1e-8);
            }
            let s: f64 = x.iter().sum();
            // Round-off over 2e6 steps accumulates to ~5e-12.
            assert!((s - 1.0).abs() < 1e-10, "v {v} sum {s} {:?}", x);
            let ss = ch.steady_state(v);
            // Exact stationarity of the detailed-balance solution.
            let (f, _) = ch.rates(v);
            let scale = f.iter().cloned().fold(1.0, f64::max);
            for d in ch.derivatives(&ss, v) {
                assert!(d.abs() < 1e-12 * scale, "v {v}: residual {d}");
            }
            for (a, b) in x.iter().zip(&ss) {
                assert!((a - b).abs() < 1e-4, "v {v}: {a} vs {b}");
            }
        }
    }
}

#[test]
fn sodium_opens_transiently_and_inactivates() {
    let na = sodium_yang_2014();
    let mut x = na.steady_state(-0.080);
    let mut peak: f64 = 0.0;
    let mut t_peak = 0.0;
    for k in 0..20_000 {
        na.step_rk4(&mut x, 0.0, 1e-7);
        if na.open(&x) > peak {
            peak = na.open(&x);
            t_peak = k as f64 * 1e-7;
        }
    }
    let late = na.open(&x);
    assert!(peak > 0.2, "peak {peak}");
    assert!(t_peak < 1e-3, "time to peak {t_peak}");
    assert!(late < 0.2 * peak, "late {late} vs peak {peak}");
}

#[test]
fn kv1_activates_at_more_negative_voltages_than_kv3() {
    let half = |ch: &neurogenesis_atomic_core::calyx::ChainChannel| {
        let top = ch.open(&ch.steady_state(0.060));
        (-1000..600)
            .map(|k| k as f64 * 1e-4)
            .find(|&v| ch.open(&ch.steady_state(v)) >= 0.5 * top)
            .unwrap()
    };
    assert!(half(&kv1_yang_2014()) < half(&kv3_yang_2014()));
}

#[test]
fn temperature_scaling_is_explicit() {
    let na = sodium_yang_2014();
    assert_eq!(na.rate_scale, 1.0);
    let warm = na.at_celsius(32.0, 3.0);
    assert!((warm.rate_scale - 3.0f64).abs() < 1e-12);
    let (f0, _) = na.rates(0.0);
    let (f1, _) = warm.rates(0.0);
    assert!((f1[2] / f0[2] - 3.0).abs() < 1e-12);
    // Equal scaling of all rates leaves the steady state unchanged.
    let a = na.steady_state(-0.03);
    let b = warm.steady_state(-0.03);
    assert!(a.iter().zip(&b).all(|(x, y)| (x - y).abs() < 1e-14));
}

use neurogenesis_atomic_core::calyx::{
    ghk_monovalent_a, inward_pulse, template_voltage, width_at_half, CalyxTerminal, StepDatum,
    TemplateShape, RESTING_CONDUCTANCE_KIM_2010_S,
};

#[test]
fn ghk_reverses_at_nernst_and_is_continuous_at_zero() {
    let t = 295.15;
    let f_rt = 96485.33212 / (8.314462618 * t);
    let e_k = (2.5f64 / 150.0).ln() / f_rt;
    let at_e = ghk_monovalent_a(1e-12, e_k, 150.0, 2.5, t);
    let above = ghk_monovalent_a(1e-12, e_k + 0.01, 150.0, 2.5, t);
    assert!(above > 0.0);
    assert!(at_e.abs() < 1e-6 * above, "{at_e} vs {above}");
    let a = ghk_monovalent_a(1e-12, 1e-9, 150.0, 2.5, t);
    let b = ghk_monovalent_a(1e-12, 2e-7, 150.0, 2.5, t);
    assert!((a - b).abs() / a.abs() < 1e-3);
    // Inward Na+ current at -30 mV with high external Na+.
    assert!(ghk_monovalent_a(1e-12, -0.03, 10.0, 153.25, t) < 0.0);
}

#[test]
fn calibration_reproduces_its_own_datum() {
    let kv3 = kv3_yang_2014();
    let d = StepDatum::nakamura_takahashi_2007(13.6e-9);
    let p = d.permeability(&kv3, 1e-7);
    let mut x = kv3.steady_state(-0.080);
    for _ in 0..100_000 {
        kv3.step_rk4(&mut x, 0.047, 1e-7);
    }
    let i = p * kv3.open(&x) * ghk_monovalent_a(1.0, 0.047, 32.5, 2.5, 299.15);
    assert!((i - 13.6e-9).abs() < 1e-15, "{i}");
}

#[test]
fn leak_makes_rest_a_fixed_point_with_the_measured_conductance() {
    let t = CalyxTerminal::study_j(16.7e-12, -0.080, 1.0);
    let h = 1e-4;
    let total = |v: f64| {
        let leak = if t.g_leak_s > 0.0 {
            t.g_leak_s * (v - t.e_leak_v)
        } else {
            0.0
        };
        t.channel_current_steady_a(v) + leak - t.i_hold_a
    };
    assert!(total(-0.080).abs() < 1e-15);
    let g = (total(-0.080 + h) - total(-0.080 - h)) / (2.0 * h);
    if t.g_leak_s > 0.0 {
        assert!((g - RESTING_CONDUCTANCE_KIM_2010_S).abs() < 1e-3 * RESTING_CONDUCTANCE_KIM_2010_S);
    }
    // At rest with no stimulus the state does not drift.
    let tr = t.run(0.0, 1e-3, 1e-4, 1e-4, 1e-8);
    assert!((tr.v.last().unwrap() + 0.080).abs() < 1e-9);
}

#[test]
fn template_has_the_preregistered_shape() {
    for shape in [TemplateShape::HalfCosine, TemplateShape::Linear] {
        let dt = 1e-8;
        let v: Vec<f64> = (0..300_000)
            .map(|k| template_voltage(shape, k as f64 * dt, 1e-3))
            .collect();
        let peak = (0..v.len()).max_by(|&a, &b| v[a].total_cmp(&v[b])).unwrap();
        assert!((v[peak] - 0.036).abs() < 1e-6);
        let hw = width_at_half(&v, -0.080, peak, dt).unwrap();
        assert!((hw - 0.49e-3).abs() < 2e-8, "{hw}");
        let slope = v.windows(2).map(|w| (w[1] - w[0]) / dt).fold(0.0, f64::max);
        assert!((slope - 654.0).abs() < 0.5, "{slope}");
    }
}

#[test]
fn inward_pulse_measures_a_known_gaussian() {
    let dt = 1e-7;
    let sigma = 2e-4;
    let i: Vec<f64> = (0..20_000)
        .map(|k| -1e-9 * (-0.5 * ((k as f64 * dt - 1e-3) / sigma).powi(2)).exp())
        .collect();
    let p = inward_pulse(&i, dt).unwrap();
    assert!((p.peak_a + 1e-9).abs() < 1e-15);
    assert!((p.fwhm_s - 2.0 * (2.0f64 * 2f64.ln()).sqrt() * sigma).abs() < 1e-8);
    assert!((p.charge_c - 1e-9 * sigma * (2.0 * std::f64::consts::PI).sqrt()).abs() < 1e-16);
    assert!(inward_pulse(&[0.0, 1.0], dt).is_none());
}
