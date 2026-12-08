//! Study N (docs/science-superpowers/preregistrations/v0.28-series-resistance.md):
//! study K terminal recalibrated through simulated recordings with residual
//! series resistance, then the AP and the TEA validation.
//!
//! Usage: series_resistance <output dir>
use neurogenesis_atomic_core::series_resistance::{
    build_terminal, study_k_central, NConfig, NParameters, Recalibration,
};
use neurogenesis_atomic_core::two_compartment::TwoCompartment;
use std::fmt::Write as _;
use std::fs;
use std::path::Path;

const ONSET_S: f64 = 1e-3;
const WIDTH_S: f64 = 0.1e-3;
const END_S: f64 = 6e-3;
const CAL_DT_S: f64 = 1e-7;
const AP_DT_S: f64 = 1e-8;

struct Ap {
    threshold_a: f64,
    half_width_s: f64,
    amplitude_v: f64,
    dvdt_max_v_s: f64,
    vh_max_v: f64,
    tea_half_width_change: f64,
    tea_amplitude_change: f64,
}

fn spike(t: &TwoCompartment, dt: f64) -> Option<Ap> {
    let thr = t.threshold_a(ONSET_S, WIDTH_S, END_S, dt)?;
    let tr = t.run(1.5 * thr, ONSET_S, WIDTH_S, END_S, dt);
    let s = tr.calyx_shape()?;
    let mut tea = t.clone();
    tea.p_kv3_m3_s = 0.0;
    let st = tea
        .run(1.5 * thr, ONSET_S, WIDTH_S, END_S, dt)
        .calyx_shape()?;
    Some(Ap {
        threshold_a: thr,
        half_width_s: s.half_width_s,
        amplitude_v: s.amplitude_v,
        dvdt_max_v_s: s.dvdt_max_v_s,
        vh_max_v: tr.v_h.iter().cloned().fold(f64::MIN, f64::max),
        tea_half_width_change: st.half_width_s / s.half_width_s - 1.0,
        tea_amplitude_change: st.amplitude_v / s.amplitude_v - 1.0,
    })
}

fn keys(name: &str, p: Option<NParameters>, ap: Option<Ap>) -> String {
    let nan = f64::NAN;
    let p = p.unwrap_or(NParameters {
        p_na_m3_s: nan,
        p_kv3_m3_s: nan,
        kappa3: nan,
        p_kv1_m3_s: nan,
        kappa1: nan,
        cycles: 0,
    });
    let a = ap.unwrap_or(Ap {
        threshold_a: nan,
        half_width_s: nan,
        amplitude_v: nan,
        dvdt_max_v_s: nan,
        vh_max_v: nan,
        tea_half_width_change: nan,
        tea_amplitude_change: nan,
    });
    let mut s = String::new();
    for (k, v) in [
        ("p_na_m3_s", p.p_na_m3_s),
        ("p_kv3_m3_s", p.p_kv3_m3_s),
        ("kappa3", p.kappa3),
        ("p_kv1_m3_s", p.p_kv1_m3_s),
        ("kappa1", p.kappa1),
        ("cycles", p.cycles as f64),
        ("threshold_a", a.threshold_a),
        ("half_width_s", a.half_width_s),
        ("amplitude_v", a.amplitude_v),
        ("dvdt_max_v_s", a.dvdt_max_v_s),
        ("vh_max_v", a.vh_max_v),
        ("tea_half_width_change", a.tea_half_width_change),
        ("tea_amplitude_change", a.tea_amplitude_change),
    ] {
        let _ = writeln!(s, "{name},{k},{v:.17e}");
    }
    let _ = &name;
    s
}

fn evaluate(name: &str, base: &TwoCompartment, cfg: NConfig, cal_dt: f64, ap_dt: f64) -> String {
    let p = Recalibration {
        base,
        config: cfg,
        dt_s: cal_dt,
    }
    .run();
    let ap = p
        .as_ref()
        .and_then(|p| spike(&build_terminal(base, p), ap_dt));
    match (&p, &ap) {
        (Some(p), Some(a)) => println!(
            "{name:16} P_Na {:.3e} P3 {:.3e} k3 {:.4} P1 {:.3e} k1 {:.4} ({} cycles) | hw {:.1} us amp {:.1} mV dV/dt {:.0} | TEA hw {:+.1} % amp {:+.1} %",
            p.p_na_m3_s,
            p.p_kv3_m3_s,
            p.kappa3,
            p.p_kv1_m3_s,
            p.kappa1,
            p.cycles,
            a.half_width_s * 1e6,
            a.amplitude_v * 1e3,
            a.dvdt_max_v_s,
            100.0 * a.tea_half_width_change,
            100.0 * a.tea_amplitude_change
        ),
        (Some(_), None) => println!("{name:16} calibrated, no measurable spike"),
        _ => println!("{name:16} unreachable by the clamp"),
    }
    let mut rows = keys(name, p, ap);
    if name == "ideal" {
        let width = p
            .map(|mut p| {
                p.kappa1 = base.kv1.kappa;
                build_terminal(base, &p)
            })
            .and_then(|t| {
                let threshold = t.threshold_a(ONSET_S, WIDTH_S, END_S, ap_dt)?;
                t.run(1.5 * threshold, ONSET_S, WIDTH_S, END_S, ap_dt)
                    .calyx_shape()
            })
            .map_or(f64::NAN, |shape| shape.half_width_s);
        let _ = writeln!(rows, "ideal,matched_kv1_half_width_s,{width:.17e}");
    }
    rows
}

fn main() {
    let dir = std::env::args()
        .nth(1)
        .expect("usage: series_resistance <dir>");
    let out = Path::new(&dir);
    fs::create_dir_all(out).expect("output dir");
    let k = study_k_central(AP_DT_S);
    let c = NConfig::central();
    let arms: Vec<(&str, NConfig, f64, f64)> = vec![
        ("central", c, CAL_DT_S, AP_DT_S),
        (
            "rs_low",
            NConfig {
                rs_na_ohm: 0.5e6,
                rs_k_ohm: 1.2e6,
                ..c
            },
            CAL_DT_S,
            AP_DT_S,
        ),
        (
            "rs_high",
            NConfig {
                rs_na_ohm: 3.75e6,
                rs_k_ohm: 3.0e6,
                ..c
            },
            CAL_DT_S,
            AP_DT_S,
        ),
        ("filter5k", NConfig { filter: true, ..c }, CAL_DT_S, AP_DT_S),
        (
            "no_traynelis",
            NConfig {
                traynelis: false,
                ..c
            },
            CAL_DT_S,
            AP_DT_S,
        ),
        ("na_only", NConfig { rs_k_ohm: 0.0, ..c }, CAL_DT_S, AP_DT_S),
        (
            "k_only",
            NConfig {
                rs_na_ohm: 0.0,
                ..c
            },
            CAL_DT_S,
            AP_DT_S,
        ),
        (
            "ideal",
            NConfig {
                rs_na_ohm: 0.0,
                rs_k_ohm: 0.0,
                ..c
            },
            CAL_DT_S,
            AP_DT_S,
        ),
        ("central_half", c, 0.5 * CAL_DT_S, 0.5 * AP_DT_S),
    ];
    let rows: Vec<String> = std::thread::scope(|s| {
        let hs: Vec<_> = arms
            .iter()
            .map(|(name, cfg, cd, ad)| {
                let k = &k;
                s.spawn(move || evaluate(name, k, *cfg, *cd, *ad))
            })
            .collect();
        hs.into_iter().map(|h| h.join().expect("arm")).collect()
    });
    let mut csv = String::from("arm,key,value\n");
    for (k_, v) in [
        ("p_na_m3_s", k.p_na_m3_s),
        ("p_kv3_m3_s", k.p_kv3_m3_s),
        ("kappa3", k.kv3.kappa),
        ("p_kv1_m3_s", k.p_kv1_m3_s),
        ("kappa1", k.kv1.kappa),
    ] {
        let _ = writeln!(csv, "study_k,{k_},{v:.17e}");
    }
    for r in rows {
        csv.push_str(&r);
    }
    fs::write(out.join("summary.csv"), csv).expect("write summary");
}
