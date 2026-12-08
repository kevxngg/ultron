use neurogenesis_atomic_core::two_compartment::{
    KConfig, KGate, TwoCompartment, HEMINODE_DIAMETER_LEAO_2005_M, WANG_HT_ALPHA, WANG_HT_BETA,
};

fn rel(a: f64, b: f64) -> f64 {
    ((a - b) / b).abs()
}

#[test]
fn kv3_inf_cubed_is_the_measured_boltzmann() {
    let g = KGate::kv3_nakamura_2007();
    for mv in [-60.0, -20.0, -2.9, 10.0, 40.0] {
        let v = mv * 1e-3;
        let b = 1.0 / (1.0 + (-(v + 0.0029) / 0.0078f64).exp());
        assert!(rel(g.open(g.inf(v)), b) < 1e-12);
    }
    // n_inf = 0.5 at -2.9 - 7.8 ln 7 mV.
    let v = -0.0029 - 0.0078 * 7f64.ln();
    assert!((g.inf(v) - 0.5).abs() < 1e-12);
}

#[test]
fn wang_midpoints_match_the_mod_files() {
    let v = KGate::wang_half_v(WANG_HT_ALPHA, WANG_HT_BETA);
    assert!((v * 1e3 - (0.1974f64 / 0.2719).ln() / 0.04).abs() < 1e-9);
    assert!((v * 1e3 + 8.0).abs() < 0.01);
}

/// Integrate the gate ODE with RK4 and measure the 10-90 % rise of x^p.
fn simulated_rise(g: &KGate, v_from: f64, v_to: f64) -> f64 {
    let dt = 1e-8;
    let p = g.power;
    let (y0, y1) = (g.inf(v_from).powi(p), g.inf(v_to).powi(p));
    let (l10, l90) = (y0 + 0.1 * (y1 - y0), y0 + 0.9 * (y1 - y0));
    let (inf, tau) = (g.inf(v_to), g.tau_s(v_to));
    let f = |x: f64| (inf - x) / tau;
    let mut x = g.inf(v_from);
    let (mut t, mut t10, mut t90) = (0.0, f64::NAN, f64::NAN);
    let mut prev = x.powi(p);
    while t90.is_nan() {
        let k1 = f(x);
        let k2 = f(x + 0.5 * dt * k1);
        let k3 = f(x + 0.5 * dt * k2);
        let k4 = f(x + dt * k3);
        x += dt / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
        let y = x.powi(p);
        if t10.is_nan() && y >= l10 {
            t10 = t + dt * (l10 - prev) / (y - prev);
        }
        if y >= l90 {
            t90 = t + dt * (l90 - prev) / (y - prev);
        }
        prev = y;
        t += dt;
    }
    t90 - t10
}

#[test]
fn calibrated_gates_reproduce_the_measured_rise_times() {
    assert!(
        rel(
            simulated_rise(&KGate::kv3_nakamura_2007(), -0.080, 0.040),
            0.5e-3
        ) < 1e-4
    );
    assert!(
        rel(
            simulated_rise(&KGate::kv1_nakamura_2007(), -0.080, 0.0),
            2.0e-3
        ) < 1e-4
    );
    assert!(
        rel(
            simulated_rise(&KGate::kv1_ishikawa_2003(), -0.080, 0.020),
            1.2e-3
        ) < 1e-4
    );
}

#[test]
fn q10_slows_the_gate_at_22_degrees() {
    let g = KGate::kv3_nakamura_2007();
    let c = g.at_celsius(22.0, 3.0);
    assert!(rel(c.tau_s(0.01) / g.tau_s(0.01), 3f64.powf(0.4)) < 1e-12);
}

#[test]
fn central_geometry() {
    let t = TwoCompartment::geometry(KConfig::central());
    let d = HEMINODE_DIAMETER_LEAO_2005_M;
    assert!(
        rel(
            t.r_ax_ohm,
            4.0 * 1.0 * 10e-6 / (std::f64::consts::PI * d * d)
        ) < 1e-12
    );
    assert!((t.r_ax_ohm - 2.729e6).abs() < 0.01e6);
    assert!(rel(t.c_h_f + t.c_c_f, 16.7e-12) < 1e-12);
    assert!((t.c_h_f - 1.357e-12).abs() < 0.002e-12);
}

#[test]
fn kv1_clamp_calibration_reaches_its_datum() {
    let t = TwoCompartment::geometry(KConfig::central());
    let dt = 1e-7;
    let p = t.calibrate_kv1(dt).expect("reachable");
    assert!(rel(t.kv1_clamp_current_a(p, dt), 6.2e-9) < 1e-6);
}

#[test]
fn kv3_calibration_is_exact_in_the_clamped_compartment() {
    let t = TwoCompartment::geometry(KConfig::central());
    let p = t.calibrate_kv3();
    // 13.6 nA = p * n(10 ms)^3 * |GHK| with the gate at 26 deg C.
    let g = KGate::kv3_nakamura_2007();
    let (x0, x1) = (g.inf(-0.080), g.inf(0.047));
    let x = x1 + (x0 - x1) * (-10e-3 / g.tau_s(0.047)).exp();
    let unit = neurogenesis_atomic_core::calyx::ghk_monovalent_a(1.0, 0.047, 32.5, 2.5, 299.15);
    assert!(rel(p * x.powi(3) * unit, 13.6e-9) < 1e-12);
}
