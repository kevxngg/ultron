//! Study K (docs/science-superpowers/preregistrations/v0.28-two-compartment-spike.md):
//! calyx AP from a heminode + calyx model whose densities come from simulated
//! voltage-clamp protocols. Nothing is fitted to the AP shape.
//!
//! Usage: two_compartment_spike <output dir>
use neurogenesis_atomic_core::calyx::inward_pulse;
use neurogenesis_atomic_core::two_compartment::{
    KConfig, KGate, TwoCompartment, INA_BERRET_2016_A,
};
use std::fmt::Write as _;
use std::fs;
use std::path::Path;

const ONSET_S: f64 = 1e-3;
const WIDTH_S: f64 = 0.1e-3;
const END_S: f64 = 6e-3;

/// 10-90 % rise of x^p from an RK4 integration of the gate (check).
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

fn evaluate(name: &str, cfg: KConfig, dt: f64, out: &Path) -> Vec<(String, f64)> {
    let t = TwoCompartment::build(cfg, dt);
    let mut kv: Vec<(String, f64)> = vec![
        ("kappa3".into(), t.kv3.kappa),
        ("kappa1".into(), t.kv1.kappa),
        ("delta3_v".into(), t.kv3.delta_v),
        ("delta1_v".into(), t.kv1.delta_v),
        ("temp_factor".into(), t.kv3.temp_factor),
        ("r_ax_ohm".into(), t.r_ax_ohm),
        ("c_h_f".into(), t.c_h_f),
        ("c_c_f".into(), t.c_c_f),
        ("p_kv3_m3_s".into(), t.p_kv3_m3_s),
        ("p_kv1_m3_s".into(), t.p_kv1_m3_s),
        ("p_na_m3_s".into(), t.p_na_m3_s),
        ("reachable".into(), f64::from(u8::from(t.reachable))),
    ];
    if !t.reachable {
        println!("{name:14} unreachable by the clamp");
        for k in [
            "g_l_s_per_f",
            "threshold_a",
            "amplitude_v",
            "half_width_s",
            "dvdt_max_v_s",
        ] {
            kv.push((k.into(), f64::NAN));
        }
        return kv;
    }
    kv.extend([
        ("g_l_s_per_f".into(), t.g_l_s_per_f),
        ("e_leak_h_v".into(), t.e_leak_h_v),
        ("e_leak_c_v".into(), t.e_leak_c_v),
        (
            "leak_incoherent".into(),
            f64::from(u8::from(t.leak_incoherent)),
        ),
        ("input_conductance_s".into(), t.input_conductance_s()),
    ]);
    let Some(thr) = t.threshold_a(ONSET_S, WIDTH_S, END_S, dt) else {
        println!("{name:14} no spike with 20 nA");
        kv.push(("threshold_a".into(), f64::NAN));
        return kv;
    };
    let tr = t.run(1.5 * thr, ONSET_S, WIDTH_S, END_S, dt);
    kv.push(("threshold_a".into(), thr));
    let vh_max = tr.v_h.iter().cloned().fold(f64::MIN, f64::max);
    kv.push(("vh_max_v".into(), vh_max));
    if name == "central" {
        let mut csv = String::from("time_s,v_h,v_c,i_ca\n");
        for k in (0..tr.v_c.len()).step_by(10) {
            let _ = writeln!(
                csv,
                "{:e},{:e},{:e},{:e}",
                k as f64 * dt,
                tr.v_h[k],
                tr.v_c[k],
                tr.i_ca[k]
            );
        }
        fs::write(out.join("trace_central.csv"), csv).expect("write trace");
    }
    match tr.calyx_shape() {
        Some(s) => {
            kv.extend([
                ("v0_v".into(), s.v0_v),
                ("vmax_v".into(), s.vmax_v),
                ("amplitude_v".into(), s.amplitude_v),
                ("half_width_s".into(), s.half_width_s),
                ("dvdt_max_v_s".into(), s.dvdt_max_v_s),
                ("ahp_min_v".into(), s.ahp_min_v),
            ]);
            println!(
                "{name:14} thr {:.3} nA  amp {:.1} mV  hw {:.1} us  dV/dt {:.0} V/s  VH max {:.1} mV",
                thr * 1e9,
                s.amplitude_v * 1e3,
                s.half_width_s * 1e6,
                s.dvdt_max_v_s,
                vh_max * 1e3
            );
        }
        None => println!("{name:14} spike shape not measurable"),
    }
    if let Some(p) = inward_pulse(&tr.i_ca, dt) {
        kv.extend([
            ("ica_peak_a".into(), p.peak_a),
            ("ica_fwhm_s".into(), p.fwhm_s),
            ("ica_charge_c".into(), p.charge_c),
        ]);
    }
    kv
}

fn main() -> Result<(), String> {
    let dir = std::env::args()
        .nth(1)
        .ok_or("usage: two_compartment_spike <output dir>")?;
    let out = Path::new(&dir);
    fs::create_dir_all(out).map_err(|e| e.to_string())?;
    let c = KConfig::central();
    let mut configs: Vec<(String, KConfig, f64)> = vec![
        ("central".into(), c, 1e-8),
        ("central_half".into(), c, 5e-9),
    ];
    for l in [12.0, 20.0, 36.0] {
        for ra in [50.0, 100.0, 200.0] {
            configs.push((
                format!("L{l}_Ra{ra}"),
                KConfig {
                    length_m: l * 1e-6,
                    ra_ohm_m: ra * 1e-2,
                    ..c
                },
                1e-8,
            ));
        }
    }
    configs.extend([
        (
            "kv1_ishikawa".to_string(),
            KConfig {
                kv1_ishikawa: true,
                ..c
            },
            1e-8,
        ),
        ("q10_2".to_string(), KConfig { q10: 2.0, ..c }, 1e-8),
        (
            "ina_berret".to_string(),
            KConfig {
                ina_target_a: INA_BERRET_2016_A,
                ..c
            },
            1e-8,
        ),
        ("no_inap".to_string(), KConfig { inap_s: 0.0, ..c }, 1e-8),
    ]);
    let results: Vec<(String, Vec<(String, f64)>)> = std::thread::scope(|s| {
        let handles: Vec<_> = configs
            .iter()
            .map(|(n, cfg, dt)| s.spawn(move || (n.clone(), evaluate(n, *cfg, *dt, out))))
            .collect();
        handles
            .into_iter()
            .map(|h| h.join().expect("thread"))
            .collect()
    });
    let mut csv = String::from("config,key,value\n");
    for (n, kv) in &results {
        for (k, v) in kv {
            let _ = writeln!(csv, "{n},{k},{v:e}");
        }
    }
    let checks = [
        (
            "kv3_rise_check_s",
            simulated_rise(&KGate::kv3_nakamura_2007(), -0.080, 0.040),
        ),
        (
            "kv1_rise_check_s",
            simulated_rise(&KGate::kv1_nakamura_2007(), -0.080, 0.0),
        ),
        (
            "kv1_ishikawa_rise_check_s",
            simulated_rise(&KGate::kv1_ishikawa_2003(), -0.080, 0.020),
        ),
    ];
    for (k, v) in checks {
        let _ = writeln!(csv, "check,{k},{v:e}");
        println!("{k}: {:.4} ms", v * 1e3);
    }
    fs::write(out.join("summary.csv"), csv).map_err(|e| e.to_string())?;
    Ok(())
}
