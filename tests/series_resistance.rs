use neurogenesis_atomic_core::series_resistance::*;
use neurogenesis_atomic_core::two_compartment::{KConfig, TwoCompartment};

fn base() -> TwoCompartment {
    let mut t = TwoCompartment::geometry(KConfig::central());
    t.p_kv3_m3_s = t.calibrate_kv3();
    t
}

#[test]
fn traynelis_inverts_the_series_resistance_drop_of_an_ohmic_current() {
    // Ohmic g at V_cmd with V_m = V_cmd - I Rs: I = g (V_cmd - I Rs - Vrev).
    let (g, rs, v) = (300e-9, 2.1e6, 0.047);
    let i = g * (v - TRAYNELIS_VREV_NAKAMURA_2007_V) / (1.0 + g * rs);
    let true_i = g * (v - TRAYNELIS_VREV_NAKAMURA_2007_V);
    assert!((traynelis_a(i, v, rs) / true_i - 1.0).abs() < 1e-12);
}

#[test]
fn rise_of_an_exponential_is_tau_ln9() {
    let tau = 0.3e-3;
    let dt = 1e-7;
    let x: Vec<f64> = (0..=100_000)
        .map(|k| 1.0 - (-(k as f64) * dt / tau).exp())
        .collect();
    assert!((rise_10_90_s(&x, dt) / (tau * 9f64.ln()) - 1.0).abs() < 1e-6);
}

#[test]
fn ideal_record_matches_the_study_k_sodium_clamp() {
    let b = base();
    let p = 1.388_108_700_711_61e-15;
    let r = Recalibration {
        base: &b,
        config: NConfig {
            rs_na_ohm: 0.0,
            rs_k_ohm: 0.0,
            filter: false,
            traynelis: true,
        },
        dt_s: 1e-7,
    };
    // Study K uses a 10 ns step. The sodium peak is in N's first millisecond,
    // so both integrations must use that resolution for the comparison.
    let k = b.na_clamp_peak_a(p, 1e-8);
    assert!(
        (r.na_peak_a(p) / k - 1.0).abs() < 1e-12,
        "{} vs {}",
        r.na_peak_a(p),
        k
    );
}

#[test]
fn small_series_resistance_converges_to_the_ideal_clamp() {
    let b = base();
    let ideal = b.clamp_record(-0.08, 0.047, 2e-3, 1e-8, 0.0, None);
    let small = b.clamp_record(-0.08, 0.047, 2e-3, 1e-9, 1e3, None);
    let (a, s) = (*ideal.last().unwrap(), *small.last().unwrap());
    assert!((s / a - 1.0).abs() < 1e-3, "{s} vs {a}");
}

#[test]
fn ideal_clamp_reproduces_the_kv3_rise_datum_and_rs_changes_it() {
    let b = base();
    let ideal = Recalibration {
        base: &b,
        config: NConfig {
            rs_na_ohm: 0.0,
            rs_k_ohm: 0.0,
            filter: false,
            traynelis: true,
        },
        dt_s: 1e-7,
    };
    let rs = Recalibration {
        base: &b,
        config: NConfig::central(),
        dt_s: 1e-7,
    };
    let (p3, k3) = (b.p_kv3_m3_s, b.kv3.kappa);
    let ri = ideal.kv3_rise_s(p3, k3, 0.0, b.kv1.kappa);
    let rr = rs.kv3_rise_s(p3, k3, 0.0, b.kv1.kappa);
    // Ideal clamp reproduces the K closed form (0.5 ms).
    assert!((ri / 0.5e-3 - 1.0).abs() < 1e-3, "{ri}");
    // The direction of the change is a result of study N (N3), not a test.
    assert!((rr / ri - 1.0).abs() > 1e-3, "{rr} vs {ri}");
}
