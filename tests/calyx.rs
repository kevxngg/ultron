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
