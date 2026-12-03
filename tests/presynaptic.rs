use neurogenesis_atomic_core::presynaptic::{
    calcium_gate_rates, ghk_single_channel_a, nanodomain_space_constant_m, MobileBuffer,
    PresynapticTerminal, SensorParameters, TerminalParameters, FARADAY,
};

fn close(a: f64, b: f64, rel: f64) -> bool {
    (a - b).abs() <= rel * b.abs().max(1e-300)
}

#[test]
fn gating_rates_follow_the_calyx_m2_model() {
    // alpha = 1.78 exp(V/23.3 mV) ms^-1, beta = 0.14 exp(-V/15 mV) ms^-1.
    let (a, b) = calcium_gate_rates(0.0);
    assert!(close(a, 1780.0, 1e-12) && close(b, 140.0, 1e-12));
    let (a, b) = calcium_gate_rates(-0.0233);
    assert!(close(a, 1780.0 / std::f64::consts::E, 1e-12));
    assert!(close(b, 140.0 * (0.0233f64 / 0.015).exp(), 1e-12));
    // Half activation where alpha = beta, about -23 mV.
    let v_half = -(1780.0f64 / 140.0).ln() / (1.0 / 0.0233 + 1.0 / 0.015);
    let (a, b) = calcium_gate_rates(v_half);
    assert!(close(a, b, 1e-10));
    assert!(v_half > -0.025 && v_half < -0.021);
}

#[test]
fn ghk_current_is_inward_and_continuous_at_zero() {
    let p = 1e-19;
    let (ci, co, t) = (5e-5, 2.0, 279.45);
    let zero = ghk_single_channel_a(p, 0.0, ci, co, t);
    assert!(close(zero, p * 2.0 * FARADAY * (ci - co), 1e-12));
    for v in [1e-9, -1e-9, 1e-7] {
        assert!(close(ghk_single_channel_a(p, v, ci, co, t), zero, 1e-5));
    }
    assert!(ghk_single_channel_a(p, 0.04, ci, co, t) < 0.0);
    // Reversal is near the Nernst potential RT/2F ln(co/ci).
    let e = 8.31446261815324 * t / (2.0 * FARADAY) * (co / ci).ln();
    assert!(ghk_single_channel_a(p, e, ci, co, t).abs() < 1e-30);
}

#[test]
fn buffer_space_constant_orders_bapta_below_egta() {
    let d: f64 = 2.2e-10;
    let egta = MobileBuffer::egta(10.0);
    let bapta = MobileBuffer::bapta(10.0);
    let ca = 5e-5;
    let le = nanodomain_space_constant_m(d, &[egta], ca);
    let lb = nanodomain_space_constant_m(d, &[bapta], ca);
    // lambda = sqrt(D / (kon B_free)); free fraction of 10 mM is ~1 at 50 nM.
    let free = 10.0 * egta.dissociation_mol_m3() / (egta.dissociation_mol_m3() + ca);
    assert!(close(le, (d / (egta.kon_m3_mol_s * free)).sqrt(), 1e-12));
    assert!(lb < le / 5.0);
    assert!(nanodomain_space_constant_m(d, &[], ca).is_infinite());
}

#[test]
fn sensor_without_release_relaxes_to_detailed_balance() {
    let mut p = TerminalParameters::reference(2.0);
    p.sensor.l_plus_s = 0.0;
    let ca = 1e-3; // 1 uM held by clamping and silent channels
    p.clamp_residual = true;
    p.ca_rest_mol_m3 = ca;
    let mut t = PresynapticTerminal::new(p.clone(), -0.08).unwrap();
    for _ in 0..200_000 {
        t.step(1e-6, -0.08, -0.08).unwrap();
    }
    let x = t.sensor_states();
    let s = p.sensor;
    for i in 0..5 {
        let ratio = (5 - i) as f64 * s.kon_m3_mol_s * t.sensor_calcium_mol_m3()
            / ((i + 1) as f64 * s.koff_s * s.b.powi(i as i32));
        assert!(close(x[i + 1] / x[i], ratio, 1e-6), "state {i}");
    }
}

#[test]
fn maximal_fusion_rate_is_lplus_f5() {
    let s = TerminalParameters::reference(2.0).sensor;
    assert!(close(s.l_plus_s * s.f.powi(5), 6004.0, 1e-3));
}

#[test]
fn sites_and_calcium_are_conserved_during_an_action_potential() {
    let p = TerminalParameters::reference(2.0);
    let mut t = PresynapticTerminal::new(p.clone(), -0.065).unwrap();
    let total0 = t.total_calcium_mol();
    // Square depolarization standing in for a spike.
    for i in 0..3000 {
        let v = if (500..1500).contains(&i) {
            0.02
        } else {
            -0.065
        };
        t.step(1e-6, v, v).unwrap();
        let sites: f64 = t.sensor_states().iter().sum::<f64>() + t.empty_sites();
        assert!((sites - 1.0).abs() < 1e-12);
    }
    let r = t.report();
    assert!(r.entered_mol > 0.0 && r.released_sites > 0.0);
    let balance = total0 + r.entered_mol - r.extruded_mol - t.total_calcium_mol();
    assert!(balance.abs() < 1e-9 * r.entered_mol, "{balance}");
}

#[test]
fn clamped_residual_stays_at_rest_and_bad_input_is_rejected() {
    let mut p = TerminalParameters::reference(2.0);
    p.clamp_residual = true;
    let mut t = PresynapticTerminal::new(p.clone(), -0.065).unwrap();
    for _ in 0..1000 {
        t.step(1e-6, 0.02, 0.02).unwrap();
    }
    assert_eq!(t.residual_calcium_mol_m3(), p.ca_rest_mol_m3);
    let before = t.clone();
    assert!(t.step(-1e-6, 0.0, 0.0).is_err());
    assert!(t.step(1e-6, f64::NAN, 0.0).is_err());
    assert_eq!(format!("{t:?}"), format!("{before:?}"));
    let mut bad = TerminalParameters::reference(2.0);
    bad.coupling_distance_m = 0.0;
    assert!(PresynapticTerminal::new(bad, -0.065).is_err());
}

#[test]
fn kochubey_sensor_fuses_only_when_fully_bound() {
    let k = SensorParameters::kochubey_2009_p12_15();
    assert_eq!((k.kon_m3_mol_s, k.koff_s, k.b), (1.15e5, 7900.0, 0.26));
    for i in 0..5 {
        assert_eq!(k.fusion_rate_s(i), 0.0);
    }
    assert_eq!(k.fusion_rate_s(5), 6960.0);
    // Lou 2005 is unchanged by the new field.
    let lou = SensorParameters::default();
    assert_eq!(lou.fusion_full_s, 0.0);
    assert!((lou.fusion_rate_s(5) - 2e-4 * 31.3f64.powi(5)).abs() < 1e-9);
    // A terminal accepts it and stays at rest without Ca2+ entry.
    let mut p = TerminalParameters::calyx_p14_corrected(2.0, 1, 1e-19);
    p.sensor = k;
    let mut t = PresynapticTerminal::new(p, -0.080).unwrap();
    for _ in 0..1000 {
        t.step(1e-6, -0.080, -0.080).unwrap();
    }
    assert!(t.report().released_sites < 1e-6);
}
