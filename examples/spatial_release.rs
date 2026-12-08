//! Study M (docs/science-superpowers/preregistrations/v0.28-spatial-release.md):
//! populations of release sensors around heterogeneous Ca2+ channel clusters
//! driven by the imposed Taschenberger & von Gersdorff 2000 P12-14 AP.
//!
//! Usage: spatial_release <dir> [azs=2000] [threads=available]
use neurogenesis_atomic_core::active_zone::{
    draw_zone, Arrangement, ChannelCount, SensorDistance, ZoneSpec,
};
use neurogenesis_atomic_core::calyx::{ApTemplate, TemplateShape};
use neurogenesis_atomic_core::presynaptic::{
    permeability_for_peak_current, SensorParameters, SplitMix64, TerminalParameters,
};
use neurogenesis_atomic_core::release_population::{
    Layout, PopulationParameters, ReleasePopulation,
};
use std::fmt::Write as _;
use std::fs;
use std::path::Path;

const ONSET_S: f64 = 1e-3;
const END_S: f64 = 6e-3;
const CHUNK: u64 = 100;
const GEOMETRY_OFFSET: u64 = 1_000_000;

#[derive(Clone, Copy)]
enum Geometry {
    Control,
    Zone {
        spec: ZoneSpec,
        overlap_m: Option<f64>,
    },
}

#[derive(Clone, Copy)]
struct Arm {
    name: &'static str,
    geometry: Geometry,
    sigma_s: f64,
    mean_field: bool,
    sheng: bool,
    lou: bool,
    egta: bool,
    dt: f64,
    first_seed: u64,
}

fn template(onset: f64, dt: f64) -> Vec<f64> {
    let ap = ApTemplate::taschenberger_2000_p12_14();
    (0..=(END_S / dt).round() as usize)
        .map(|k| ap.voltage(TemplateShape::HalfCosine, k as f64 * dt, onset))
        .collect()
}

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

/// Terminal physics of an arm: study L preset from the unshifted template at 1 us.
fn terminal(arm: &Arm) -> TerminalParameters {
    let v = template(ONSET_S, 1e-6);
    let mut p = TerminalParameters::calyx_p14_corrected_for_spike(2.0, 0, &v, 1e-6, v.len());
    if arm.sheng {
        let reference = TerminalParameters::calyx_p14_study_e(2.0, 0);
        p.channel_permeability_m3_s = permeability_for_peak_current(-0.15e-12, 0.0, &reference);
    }
    p.sensor = if arm.lou {
        SensorParameters::default()
    } else {
        SensorParameters::kochubey_2009_p12_15()
    };
    if arm.egta {
        p.add_egta_10mm_calyx_p14();
    }
    p
}

/// Layout and onset of one active zone (or two, with overlap).
fn zone_layout(arm: &Arm, seed: u64) -> Result<(Layout, f64, usize), String> {
    match arm.geometry {
        Geometry::Control => Ok((Layout::perimeter_grid(4, 4, 20e-9, 1, 15e-9), ONSET_S, 0)),
        Geometry::Zone { spec, overlap_m } => {
            let mut rng = SplitMix64::new(seed + GEOMETRY_OFFSET);
            let z = draw_zone(spec, &mut rng).map_err(|e| format!("seed {seed}: {e}"))?;
            let onset = (ONSET_S + arm.sigma_s * z.onset_z).clamp(0.6e-3, 1.4e-3);
            let mut fallback = z.fallback_sensors;
            let mut layout = Layout {
                channels: z.channels,
                sensors: z.sensors,
            };
            if let Some(d) = overlap_m {
                let z2 = draw_zone(spec, &mut rng).map_err(|e| format!("seed {seed}: {e}"))?;
                fallback += z2.fallback_sensors;
                layout
                    .channels
                    .extend(z2.channels.iter().map(|c| [c[0] + d, c[1]]));
                layout
                    .sensors
                    .extend(z2.sensors.iter().map(|s| [s[0] + d, s[1]]));
            }
            Ok((layout, onset, fallback))
        }
    }
}

struct SeedResult {
    seed: u64,
    pv: Vec<f64>,
    released: Vec<f64>,
    ca: Vec<f64>,
    site_ca: Vec<(f64, f64)>,
    fallback: usize,
}

fn run_seed(
    arm: &Arm,
    base: &TerminalParameters,
    seed: u64,
    out: &Path,
) -> Result<SeedResult, String> {
    let (layout, onset, fallback) = zone_layout(arm, seed)?;
    let v = template(onset, arm.dt);
    let mut p = base.clone();
    p.stochastic_seed = if arm.mean_field { None } else { Some(seed) };
    let sites = layout.sensors.len();
    let mut pop = ReleasePopulation::new(
        PopulationParameters {
            terminal: p,
            layout,
            cutoff_m: None,
            min_distance_m: 1e-9,
        },
        v[0],
    )
    .map_err(|e| format!("{} seed {seed}: {e}", arm.name))?;
    let trace = arm.name == "full" && (9000..9003).contains(&seed);
    let keep_sites = arm.name == "meanfield_full";
    let mut released = Vec::with_capacity(v.len());
    let mut ca = Vec::with_capacity(v.len());
    let mut per_site_ca: Vec<Vec<f64>> =
        vec![Vec::new(); if keep_sites || trace { sites } else { 0 }];
    let mut traces: Vec<String> =
        vec![String::from("time_s,v,ca_sensor,released\n"); if trace { sites } else { 0 }];
    for k in 0..v.len() {
        if k > 0 {
            pop.step(arm.dt, v[k - 1], v[k])
                .map_err(|e| format!("{} seed {seed} step {k}: {e}", arm.name))?;
        }
        let (mut r, mut c) = (0.0, 0.0);
        for j in 0..sites {
            let rep = pop.report(j);
            r += rep.released;
            c += rep.ca_mol_m3;
            if keep_sites {
                per_site_ca[j].push(rep.ca_mol_m3);
            }
            if trace {
                let _ = writeln!(
                    traces[j],
                    "{:.17e},{:.17e},{:.17e},{:.17e}",
                    k as f64 * arm.dt,
                    v[k],
                    rep.ca_mol_m3,
                    rep.released
                );
            }
        }
        released.push(r);
        ca.push(c);
    }
    for (j, t) in traces.iter().enumerate() {
        fs::write(out.join(format!("trace_full_s{seed}_site{j}.csv")), t)
            .map_err(|e| e.to_string())?;
    }
    let site_ca = if keep_sites {
        per_site_ca
            .iter()
            .map(|x| {
                (
                    x.iter().cloned().fold(f64::MIN, f64::max),
                    half_width(x, arm.dt),
                )
            })
            .collect()
    } else {
        Vec::new()
    };
    Ok(SeedResult {
        seed,
        pv: (0..sites).map(|j| pop.report(j).released).collect(),
        released,
        ca,
        site_ca,
        fallback,
    })
}

fn write_geometry(arm: &Arm, out: &Path) -> Result<(), String> {
    let mut s = String::from("seed,kind,index,x_m,y_m,extra\n");
    for seed in 9000..9010 {
        let (layout, onset, _) = zone_layout(arm, seed)?;
        for (i, c) in layout.channels.iter().enumerate() {
            let _ = writeln!(s, "{seed},channel,{i},{:.17e},{:.17e},", c[0], c[1]);
        }
        for (i, c) in layout.sensors.iter().enumerate() {
            let _ = writeln!(s, "{seed},sensor,{i},{:.17e},{:.17e},", c[0], c[1]);
        }
        let _ = writeln!(s, "{seed},onset,0,{onset:.17e},0,");
    }
    fs::write(out.join(format!("geometry_{}.csv", arm.name)), s).map_err(|e| e.to_string())
}

fn run_arm(arm: &Arm, azs: u64, threads: usize, out: &Path) -> Result<String, String> {
    let base = terminal(arm);
    let seeds: Vec<u64> = (arm.first_seed..arm.first_seed + azs).collect();
    let chunks: Vec<&[u64]> = seeds.chunks(CHUNK as usize).collect();
    let mut results: Vec<Option<Result<Vec<SeedResult>, String>>> =
        (0..chunks.len()).map(|_| None).collect();
    let next = std::sync::atomic::AtomicUsize::new(0);
    std::thread::scope(|s| {
        let slots: Vec<_> = (0..threads)
            .map(|_| {
                s.spawn(|| {
                    let mut mine = Vec::new();
                    loop {
                        let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                        if i >= chunks.len() {
                            break;
                        }
                        let r: Result<Vec<SeedResult>, String> = chunks[i]
                            .iter()
                            .map(|&sd| run_seed(arm, &base, sd, out))
                            .collect();
                        mine.push((i, r));
                    }
                    mine
                })
            })
            .collect();
        for h in slots {
            for (i, r) in h.join().expect("worker") {
                results[i] = Some(r);
            }
        }
    });
    let n = (END_S / arm.dt).round() as usize + 1;
    let mut sum_r = vec![0.0; n];
    let mut sum_c = vec![0.0; n];
    let mut per_site = String::from("seed,site,pv\n");
    let mut site_ca = String::from("seed,site,ca_peak_mol_m3,ca_hw_s\n");
    // Store cumulative release by zone for the registered zone bootstrap.
    let mark_stride = (10e-6 / arm.dt).round() as usize;
    let mut zone_release = String::from("seed,sites");
    for mark in 0..=(n - 1) / mark_stride {
        let _ = write!(zone_release, ",c{mark}");
    }
    zone_release.push('\n');
    let mut pvs = Vec::new();
    let mut fallback = 0;
    for chunk in results {
        // Sum within the chunk first, then add the chunk: independent of threads.
        let rs = chunk.expect("chunk ran")?;
        let mut cr = vec![0.0; n];
        let mut cc = vec![0.0; n];
        for r in &rs {
            fallback += r.fallback;
            let _ = write!(zone_release, "{},{}", r.seed, r.pv.len());
            for value in r.released.iter().step_by(mark_stride) {
                let _ = write!(zone_release, ",{value:.17e}");
            }
            zone_release.push('\n');
            for k in 0..n {
                cr[k] += r.released[k];
                cc[k] += r.ca[k];
            }
            for (j, pv) in r.pv.iter().enumerate() {
                let _ = writeln!(per_site, "{},{j},{pv:.17e}", r.seed);
                pvs.push(*pv);
            }
            for (j, (pk, hw)) in r.site_ca.iter().enumerate() {
                let _ = writeln!(site_ca, "{},{j},{pk:.17e},{hw:.17e}", r.seed);
            }
        }
        for k in 0..n {
            sum_r[k] += cr[k];
            sum_c[k] += cc[k];
        }
    }
    let sites = pvs.len() as f64;
    let mean_r: Vec<f64> = sum_r.iter().map(|x| x / sites).collect();
    let mean_c: Vec<f64> = sum_c.iter().map(|x| x / sites).collect();
    let mut rate_csv = String::from("time_s,mean_released,mean_sensor_ca\n");
    for k in 0..n {
        let _ = writeln!(
            rate_csv,
            "{:.17e},{:.17e},{:.17e}",
            k as f64 * arm.dt,
            mean_r[k],
            mean_c[k]
        );
    }
    fs::write(out.join(format!("rate_{}.csv", arm.name)), rate_csv).map_err(|e| e.to_string())?;
    fs::write(out.join(format!("per_site_{}.csv", arm.name)), per_site)
        .map_err(|e| e.to_string())?;
    fs::write(
        out.join(format!("az_released_{}.csv", arm.name)),
        zone_release,
    )
    .map_err(|e| e.to_string())?;
    if arm.name == "meanfield_full" {
        fs::write(out.join("meanfield_site_ca.csv"), site_ca).map_err(|e| e.to_string())?;
    }
    let rate: Vec<f64> = mean_r.windows(2).map(|w| (w[1] - w[0]) / arm.dt).collect();
    let (kr, _) = rate
        .iter()
        .enumerate()
        .fold((0, f64::MIN), |a, (i, &y)| if y > a.1 { (i, y) } else { a });
    let ap_peak =
        ONSET_S + ApTemplate::taschenberger_2000_p12_14().rise_s(TemplateShape::HalfCosine);
    let delay = (kr as f64 + 0.5) * arm.dt - ap_peak;
    let pv_mean = pvs.iter().sum::<f64>() / sites;
    let sd = (pvs.iter().map(|x| (x - pv_mean).powi(2)).sum::<f64>() / (sites - 1.0)).sqrt();
    let ca_peak = mean_c.iter().cloned().fold(f64::MIN, f64::max);
    pvs.sort_by(f64::total_cmp);
    let quantile = |q: f64| {
        let index = q * (pvs.len() - 1) as f64;
        let left = index.floor() as usize;
        let right = index.ceil() as usize;
        pvs[left] + (pvs[right] - pvs[left]) * index.fract()
    };
    println!(
        "{:20} Pv {pv_mean:.4} (CV {:.2})  rate hw {:.0} us  delay {:+.0} us  Ca peak {:.1} uM hw {:.0} us",
        arm.name,
        sd / pv_mean,
        half_width(&rate, arm.dt) * 1e6,
        delay * 1e6,
        ca_peak * 1e3,
        half_width(&mean_c, arm.dt) * 1e6
    );
    Ok(format!(
        "{},{:e},{azs},{},{pv_mean:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{delay:.17e},{ca_peak:.17e},{:.17e},{:.17e},{fallback}\n",
        arm.name,
        arm.dt,
        pvs.len(),
        quantile(0.05),
        quantile(0.25),
        quantile(0.5),
        quantile(0.75),
        quantile(0.95),
        quantile(1.0),
        sd / pv_mean,
        half_width(&rate, arm.dt),
        rate[kr],
        half_width(&mean_c, arm.dt),
        base_permeability(arm)
    ))
}

fn base_permeability(arm: &Arm) -> f64 {
    terminal(arm).channel_permeability_m3_s
}

fn main() -> Result<(), String> {
    let args: Vec<String> = std::env::args().collect();
    let dir = args
        .get(1)
        .ok_or("usage: spatial_release <dir> [azs] [threads]")?;
    let azs: u64 = args
        .get(2)
        .map_or(Ok(2000), |s| s.parse())
        .map_err(|e| format!("{e}"))?;
    let threads: usize = match args.get(3) {
        Some(s) => s.parse().map_err(|e| format!("{e}"))?,
        None => std::thread::available_parallelism().map_or(4, |n| n.get()),
    };
    let out = Path::new(dir);
    fs::create_dir_all(out).map_err(|e| e.to_string())?;
    let zone = |arrangement, count, distance| ZoneSpec {
        arrangement,
        count,
        distance,
    };
    let full = zone(
        Arrangement::Hex,
        ChannelCount::LogNormal,
        SensorDistance::UniformNakamura,
    );
    let z = |spec, overlap_m| Geometry::Zone { spec, overlap_m };
    let a = Arm {
        name: "full",
        geometry: z(full, None),
        sigma_s: 0.0,
        mean_field: false,
        sheng: false,
        lou: false,
        egta: false,
        dt: 1e-6,
        first_seed: 9000,
    };
    let arms = [
        Arm {
            name: "L_control",
            geometry: Geometry::Control,
            first_seed: 6000,
            ..a
        },
        Arm {
            name: "hex18",
            geometry: z(
                zone(
                    Arrangement::Hex,
                    ChannelCount::Fixed(18),
                    SensorDistance::Fixed(15e-9),
                ),
                None,
            ),
            ..a
        },
        Arm {
            name: "hexN",
            geometry: z(
                zone(
                    Arrangement::Hex,
                    ChannelCount::LogNormal,
                    SensorDistance::Fixed(15e-9),
                ),
                None,
            ),
            ..a
        },
        Arm {
            name: "hex18_pcd",
            geometry: z(
                zone(
                    Arrangement::Hex,
                    ChannelCount::Fixed(18),
                    SensorDistance::UniformNakamura,
                ),
                None,
            ),
            ..a
        },
        a,
        Arm {
            name: "random_full",
            geometry: z(
                zone(
                    Arrangement::Random,
                    ChannelCount::LogNormal,
                    SensorDistance::UniformNakamura,
                ),
                None,
            ),
            ..a
        },
        Arm {
            name: "ring_full",
            geometry: z(
                zone(
                    Arrangement::Ring,
                    ChannelCount::LogNormal,
                    SensorDistance::UniformNakamura,
                ),
                None,
            ),
            ..a
        },
        Arm {
            name: "meinrenken",
            geometry: z(
                zone(
                    Arrangement::Hex,
                    ChannelCount::LogNormal,
                    SensorDistance::Meinrenken,
                ),
                None,
            ),
            ..a
        },
        Arm {
            name: "overlap780",
            geometry: z(full, Some(780e-9)),
            ..a
        },
        Arm {
            name: "overlap200",
            geometry: z(full, Some(200e-9)),
            ..a
        },
        Arm {
            name: "meanfield_full",
            mean_field: true,
            ..a
        },
        Arm {
            name: "meanfield_full_half",
            mean_field: true,
            dt: 0.5e-6,
            ..a
        },
        Arm {
            name: "jitter50",
            sigma_s: 50e-6,
            ..a
        },
        Arm {
            name: "jitter100",
            sigma_s: 100e-6,
            ..a
        },
        Arm {
            name: "sheng015",
            sheng: true,
            ..a
        },
        Arm {
            name: "lou_full",
            lou: true,
            ..a
        },
        Arm {
            name: "egta_full",
            egta: true,
            ..a
        },
    ];
    for name in [
        "full",
        "random_full",
        "ring_full",
        "meinrenken",
        "overlap200",
    ] {
        let arm = arms.iter().find(|x| x.name == name).expect("arm");
        write_geometry(arm, out)?;
    }
    let mut summary = String::from(
        "arm,dt_s,azs,sites,pv_mean,pv_q05,pv_q25,pv_median,pv_q75,pv_q95,pv_max,pv_cv,rate_hw_s,rate_peak_per_s,rate_peak_delay_s,sensor_ca_peak_mol_m3,sensor_ca_hw_s,permeability_m3_s,fallback_sensors\n",
    );
    for arm in &arms {
        summary.push_str(&run_arm(arm, azs, threads, out)?);
        fs::write(out.join("summary.csv"), &summary).map_err(|e| e.to_string())?;
    }
    Ok(())
}
