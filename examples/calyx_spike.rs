//! Study J (docs/science-superpowers/preregistrations/v0.28-calyx-spike.md):
//! calyx action potential from measured kinetics and voltage-clamp-derived
//! conductances, and the Ca2+ current under the imposed Borst & Sakmann 1998
//! template.
//!
//! Usage: calyx_spike <output dir>
use neurogenesis_atomic_core::calyx::{
    imposed_calcium_current, inward_pulse, spike_shape, CalyxTerminal, TemplateShape,
};
use std::fmt::Write as _;
use std::fs;
use std::path::Path;

const ONSET_S: f64 = 1e-3;
const WIDTH_S: f64 = 0.1e-3;
const END_S: f64 = 6e-3;

fn num(x: f64) -> String {
    if x.is_finite() {
        format!("{x:e}")
    } else {
        String::from("nan")
    }
}

fn arm_row(name: &str, t: &CalyxTerminal, dt: f64, out: &Path) -> Result<String, String> {
    let thr = t
        .threshold_a(ONSET_S, WIDTH_S, END_S, dt)
        .ok_or_else(|| format!("{name}: no spike with 20 nA"))?;
    let stim = 1.5 * thr;
    let tr = t.run(stim, ONSET_S, WIDTH_S, END_S, dt);
    let s = spike_shape(&tr).ok_or_else(|| format!("{name}: spike not measurable"))?;
    let ica: Vec<f64> = tr.currents.iter().map(|c| c.ca).collect();
    let p = inward_pulse(&ica, dt).ok_or_else(|| format!("{name}: no Ca2+ current"))?;
    if name == "base" {
        let mut csv = String::from("time_s,v,i_na,i_kv3,i_kv1,i_ca,i_leak,i_stim\n");
        for k in (0..tr.v.len()).step_by(10) {
            let c = tr.currents[k];
            let _ = writeln!(
                csv,
                "{},{},{},{},{},{},{},{}",
                num(k as f64 * dt),
                num(tr.v[k]),
                num(c.na),
                num(c.kv3),
                num(c.kv1),
                num(c.ca),
                num(c.leak),
                num(tr.stim[k])
            );
        }
        fs::write(out.join("trace_base.csv"), csv).map_err(|e| e.to_string())?;
    }
    let fields = [
        dt,
        t.capacitance_f,
        t.rest_v,
        t.p_na_m3_s,
        t.p_kv3_m3_s,
        t.p_kv1_m3_s,
        t.g_channels_rest_s,
        t.g_leak_s,
        t.e_leak_v,
        t.i_hold_a,
        thr,
        stim,
        s.v0_v,
        s.vmax_v,
        s.amplitude_v,
        s.half_width_s,
        s.dvdt_max_v_s,
        s.ahp_min_v,
        p.peak_a,
        p.fwhm_s,
        p.charge_c,
        (p.peak_index as f64 - s.peak_index as f64) * dt,
    ];
    let row: Vec<String> = fields.iter().map(|x| num(*x)).collect();
    println!(
        "{name:9} thr {:.3} nA  amp {:.1} mV  hw {:.1} us  dV/dt {:.0} V/s  ICa {:.3} nA",
        thr * 1e9,
        s.amplitude_v * 1e3,
        s.half_width_s * 1e6,
        s.dvdt_max_v_s,
        p.peak_a * 1e9
    );
    Ok(format!("{name},{}\n", row.join(",")))
}

fn main() -> Result<(), String> {
    let dir = std::env::args()
        .nth(1)
        .ok_or("usage: calyx_spike <output dir>")?;
    let out = Path::new(&dir);
    fs::create_dir_all(out).map_err(|e| e.to_string())?;
    let k_total = (13.6 + 6.2 + 2.7) / (13.6 + 6.2);
    let arms = [
        ("base", CalyxTerminal::study_j(16.7e-12, -0.080, 1.0), 1e-8),
        ("cap20", CalyxTerminal::study_j(20e-12, -0.080, 1.0), 1e-8),
        (
            "rest88",
            CalyxTerminal::study_j(16.7e-12, -0.088, 1.0),
            1e-8,
        ),
        (
            "ktotal",
            CalyxTerminal::study_j(16.7e-12, -0.080, k_total),
            1e-8,
        ),
        (
            "base_half",
            CalyxTerminal::study_j(16.7e-12, -0.080, 1.0),
            5e-9,
        ),
    ];
    let mut csv = String::from(
        "arm,dt_s,capacitance_f,rest_v,p_na_m3_s,p_kv3_m3_s,p_kv1_m3_s,g_channels_rest_s,\
g_leak_s,e_leak_v,i_hold_a,threshold_a,stim_a,v0_v,vmax_v,amplitude_v,half_width_s,\
dvdt_max_v_s,ahp_min_v,ica_peak_a,ica_fwhm_s,ica_charge_c,ica_delay_s\n",
    );
    for (name, t, dt) in &arms {
        csv.push_str(&arm_row(name, t, *dt, out)?);
    }
    fs::write(out.join("arms.csv"), csv).map_err(|e| e.to_string())?;

    let mut imp = String::from("shape,dt_s,ica_peak_a,ica_fwhm_s,ica_charge_c\n");
    for (name, shape, dt) in [
        ("cosine", TemplateShape::HalfCosine, 1e-8),
        ("cosine", TemplateShape::HalfCosine, 5e-9),
        ("linear", TemplateShape::Linear, 1e-8),
    ] {
        let i = imposed_calcium_current(shape, dt);
        let p = inward_pulse(&i, dt).ok_or("imposed template: no Ca2+ current")?;
        println!(
            "imposed {name} dt {dt:e}: peak {:.3} nA  FWHM {:.3} ms  charge {:.3} pC",
            p.peak_a * 1e9,
            p.fwhm_s * 1e3,
            p.charge_c * 1e12
        );
        let _ = writeln!(
            imp,
            "{name},{},{},{},{}",
            num(dt),
            num(p.peak_a),
            num(p.fwhm_s),
            num(p.charge_c)
        );
    }
    fs::write(out.join("imposed.csv"), imp).map_err(|e| e.to_string())?;
    Ok(())
}
