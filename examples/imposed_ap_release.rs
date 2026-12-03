//! Study L (docs/science-superpowers/preregistrations/v0.28-imposed-ap-release.md):
//! release at the corrected P14 calyx terminal driven by the imposed
//! Taschenberger & von Gersdorff 2000 P12-14 AP template, with the Kochubey
//! 2009 sensor (original fusion rate), the Lou 2005 sensor and the misprinted
//! fusion rate as a control.
//!
//! Usage: imposed_ap_release <dir> [seeds=2000] [traced=3] [first_seed=6000]
use neurogenesis_atomic_core::calyx::{ApTemplate, TemplateShape};
use neurogenesis_atomic_core::presynaptic::{
    PresynapticTerminal, SensorParameters, TerminalParameters,
};
use std::error::Error;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::Path;

const ONSET_S: f64 = 1e-3;
const END_S: f64 = 6e-3;

fn voltage(shape: TemplateShape, dt: f64) -> Vec<f64> {
    let n = (END_S / dt).round() as usize;
    let ap = ApTemplate::taschenberger_2000_p12_14();
    (0..=n)
        .map(|k| ap.voltage(shape, k as f64 * dt, ONSET_S))
        .collect()
}

struct Run {
    released: Vec<f64>,
    sensor_ca: Vec<f64>,
}

fn run(
    p: &TerminalParameters,
    v: &[f64],
    dt: f64,
    trace: Option<&Path>,
) -> Result<Run, Box<dyn Error>> {
    let mut t = PresynapticTerminal::new(p.clone(), v[0])?;
    let mut out = match trace {
        Some(path) => {
            let mut f = BufWriter::new(File::create(path)?);
            writeln!(f, "time_s,v,m,ca_res,ca_sensor,x0,x1,x2,x3,x4,x5,empty,released,entered,extruded,open")?;
            Some(f)
        }
        None => None,
    };
    let mut r = Run {
        released: Vec::with_capacity(v.len()),
        sensor_ca: Vec::with_capacity(v.len()),
    };
    for k in 0..v.len() {
        if k > 0 {
            t.step(dt, v[k - 1], v[k])?;
        }
        let rep = t.report();
        if let Some(f) = out.as_mut() {
            let x = t.sensor_states();
            writeln!(
                f,
                "{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{}",
                k as f64 * dt, v[k], rep.open_probability.sqrt(), rep.residual_ca_mol_m3, rep.sensor_ca_mol_m3,
                x[0], x[1], x[2], x[3], x[4], x[5], t.empty_sites(), rep.released_sites,
                rep.entered_mol, rep.extruded_mol, t.open_cluster_channels()
            )?;
        }
        r.released.push(rep.released_sites);
        r.sensor_ca.push(rep.sensor_ca_mol_m3);
    }
    Ok(r)
}

/// Width at half maximum of a positive excursion above x[0].
fn half_width(x: &[f64], dt: f64) -> f64 {
    let base = x[0];
    let (peak, top) = x
        .iter()
        .enumerate()
        .fold((0, f64::MIN), |a, (i, &y)| if y > a.1 { (i, y) } else { a });
    let half = base + 0.5 * (top - base);
    let mut i = peak;
    while i > 0 && x[i - 1] > half {
        i -= 1;
    }
    let mut j = peak;
    while j + 1 < x.len() && x[j + 1] > half {
        j += 1;
    }
    if i == 0 || j + 1 >= x.len() {
        return f64::NAN;
    }
    let up = (i - 1) as f64 + (half - x[i - 1]) / (x[i] - x[i - 1]);
    let down = j as f64 + (half - x[j]) / (x[j + 1] - x[j]);
    (down - up) * dt
}

fn quantile(sorted: &[f64], q: f64) -> f64 {
    let pos = q * (sorted.len() - 1) as f64;
    let (lo, hi) = (pos.floor() as usize, pos.ceil() as usize);
    sorted[lo] + (pos - lo as f64) * (sorted[hi] - sorted[lo])
}

fn main() -> Result<(), Box<dyn Error>> {
    let args: Vec<String> = std::env::args().collect();
    let dir = args
        .get(1)
        .ok_or("usage: imposed_ap_release <dir> [seeds] [traced] [first_seed]")?;
    let seeds: u64 = args.get(2).map_or(Ok(2000), |s| s.parse())?;
    let traced: u64 = args.get(3).map_or(Ok(3), |s| s.parse())?;
    let first: u64 = args.get(4).map_or(Ok(6000), |s| s.parse())?;
    let root = Path::new(dir);
    fs::create_dir_all(root)?;

    let mut s2 = SensorParameters::kochubey_2009_p12_15();
    s2.fusion_full_s = 696.0;
    let arms = [
        (
            "cos_kochubey",
            TemplateShape::HalfCosine,
            SensorParameters::kochubey_2009_p12_15(),
        ),
        (
            "cos_lou",
            TemplateShape::HalfCosine,
            SensorParameters::default(),
        ),
        ("cos_s2", TemplateShape::HalfCosine, s2),
        (
            "lin_kochubey",
            TemplateShape::Linear,
            SensorParameters::kochubey_2009_p12_15(),
        ),
    ];
    let mut meta = BufWriter::new(File::create(root.join("terminal.csv"))?);
    writeln!(
        meta,
        "config,dt_s,first_seed,seeds,traced,temperature_k,ca_out,ca_rest,p_channel,cluster_channels,\
bouton_channels,coupling_m,distances,diffusion_m2_s,buffers,volume_m3,fixed_ratio,extrusion_s,refill_s,\
kon,koff,b,f,l_plus,fusion_full,clamp,stochastic,shape"
    )?;
    let mut summary = BufWriter::new(File::create(root.join("summary.csv"))?);
    writeln!(
        summary,
        "arm,mode,dt_s,seeds,pv_mean,pv_median,pv_q05,pv_q95,pv_max,sensor_ca_peak_mol_m3,sensor_ca_hw_s,rate_peak_delay_s"
    )?;
    let mut per_seed = BufWriter::new(File::create(root.join("per_seed.csv"))?);
    writeln!(per_seed, "arm,seed,pv")?;

    for (name, shape, sensor) in arms {
        let dt = 1e-6;
        let v = voltage(shape, dt);
        let mut params =
            TerminalParameters::calyx_p14_corrected_for_spike(2.0, first, &v, dt, v.len());
        params.sensor = sensor;
        let ap_peak = (ONSET_S + ApTemplate::taschenberger_2000_p12_14().rise_s(shape)) / dt;
        let modes: [(&str, Option<u64>, f64); 3] = [
            ("stochastic", Some(seeds), dt),
            ("mean_field", None, dt),
            ("mean_field_half", None, 0.5e-6),
        ];
        for (mode, n_seeds, step) in modes {
            if mode == "mean_field_half" && name != "cos_kochubey" {
                continue;
            }
            let v = voltage(shape, step);
            let mut p = params.clone();
            let (list, count): (Vec<Option<u64>>, u64) = match n_seeds {
                Some(n) => ((first..first + n).map(Some).collect(), n),
                None => (vec![None], 1),
            };
            let mut sum_rel = vec![0.0; v.len()];
            let mut sum_ca = vec![0.0; v.len()];
            let mut pvs = Vec::with_capacity(list.len());
            for seed in list {
                p.stochastic_seed = seed;
                let path = match seed {
                    Some(s) if s - first < traced => Some(root.join(format!("{name}_s{s}.csv"))),
                    None => Some(root.join(format!("{name}_{mode}.csv"))),
                    _ => None,
                };
                let r = run(&p, &v, step, path.as_deref())?;
                for k in 0..v.len() {
                    sum_rel[k] += r.released[k];
                    sum_ca[k] += r.sensor_ca[k];
                }
                let pv = *r.released.last().unwrap();
                if let Some(s) = seed {
                    writeln!(per_seed, "{name},{s},{pv:.17e}")?;
                }
                pvs.push(pv);
            }
            let n = count as f64;
            let mean_rel: Vec<f64> = sum_rel.iter().map(|x| x / n).collect();
            let mean_ca: Vec<f64> = sum_ca.iter().map(|x| x / n).collect();
            let mut f = BufWriter::new(File::create(
                root.join(format!("release_{name}_{mode}.csv")),
            )?);
            writeln!(f, "time_s,v,mean_released,mean_sensor_ca")?;
            for k in 0..v.len() {
                writeln!(
                    f,
                    "{:.17e},{:.17e},{:.17e},{:.17e}",
                    k as f64 * step,
                    v[k],
                    mean_rel[k],
                    mean_ca[k]
                )?;
            }
            let rate: Vec<f64> = mean_rel.windows(2).map(|w| (w[1] - w[0]) / step).collect();
            let k_rate = rate
                .iter()
                .enumerate()
                .fold((0, f64::MIN), |a, (i, &y)| if y > a.1 { (i, y) } else { a })
                .0;
            let delay = (k_rate as f64 + 0.5) * step - ap_peak * dt;
            let mut sorted = pvs.clone();
            sorted.sort_by(f64::total_cmp);
            let pv_mean = pvs.iter().sum::<f64>() / n;
            let ca_peak = mean_ca.iter().cloned().fold(f64::MIN, f64::max);
            writeln!(
                summary,
                "{name},{mode},{step:e},{count},{pv_mean:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{ca_peak:.17e},{:.17e},{delay:.17e}",
                quantile(&sorted, 0.5),
                quantile(&sorted, 0.05),
                quantile(&sorted, 0.95),
                sorted[sorted.len() - 1],
                half_width(&mean_ca, step)
            )?;
            println!(
                "{name:13} {mode:16} Pv {pv_mean:.4}  sensor Ca peak {:.1} uM hw {:.0} us  rate peak {:+.0} us after AP peak",
                ca_peak * 1e3,
                half_width(&mean_ca, step) * 1e6,
                delay * 1e6
            );
            let pp = &p;
            let buffers: Vec<String> = pp
                .mobile_buffers
                .iter()
                .map(|b| format!("{}:{}:{}", b.total_mol_m3, b.kon_m3_mol_s, b.koff_s))
                .collect();
            let distances = pp.cluster_distances_m.as_ref().map_or(String::new(), |d| {
                d.iter()
                    .map(|x| format!("{x:e}"))
                    .collect::<Vec<_>>()
                    .join("|")
            });
            writeln!(
                meta,
                "{name}_{mode},{step:e},{},{count},{},{:e},{:e},{:e},{:e},{},{},{:e},{},{:e},{},{:e},{},{:e},{},{},{},{},{},{},{},{},{},{}",
                if n_seeds.is_some() { first } else { 0 },
                if n_seeds.is_some() { traced.min(count) } else { 0 },
                pp.temperature_k, pp.ca_out_mol_m3, pp.ca_rest_mol_m3, pp.channel_permeability_m3_s,
                pp.cluster_channels, pp.bouton_channels, pp.coupling_distance_m, distances, pp.ca_diffusion_m2_s,
                buffers.join("|"), pp.bouton_volume_m3, pp.fixed_binding_ratio, pp.extrusion_s, pp.refill_s,
                pp.sensor.kon_m3_mol_s, pp.sensor.koff_s, pp.sensor.b, pp.sensor.f, pp.sensor.l_plus_s,
                pp.sensor.fusion_full_s, u8::from(pp.clamp_residual), u8::from(n_seeds.is_some()),
                match shape { TemplateShape::HalfCosine => "cosine", TemplateShape::Linear => "linear" }
            )?;
        }
    }
    Ok(())
}
