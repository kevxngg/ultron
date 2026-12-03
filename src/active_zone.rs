//! Geometry of calyx active zones for study M
//! (docs/science-superpowers/preregistrations/v0.28-spatial-release.md):
//! channel clusters (hexagonal, random hard-core or ring), release sensors on
//! the cluster perimeter at a given perimeter coupling distance, or at a
//! distance from the cluster centre (Meinrenken et al. 2002), and a per-zone
//! onset offset. Every random draw comes from one SplitMix64 stream in the
//! order fixed by the registration, so the independent validator rebuilds the
//! same positions.
use crate::presynaptic::SplitMix64;
use crate::release_population::Layout;
use std::f64::consts::PI;

/// Nearest-neighbour channel distance at P14 (Nakamura et al. 2015, SDS-FRL).
pub const CHANNEL_SPACING_NAKAMURA_2015_M: f64 = 30e-9;
/// Release sensors per active zone (fast pool 1767 / ~550 zones, derived).
pub const SENSORS_PER_ZONE: usize = 3;

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Arrangement {
    Hex,
    Random,
    Ring,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ChannelCount {
    Fixed(usize),
    /// round(exp(2.645 + 0.7 z)) redrawn outside [3, 73].
    LogNormal,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum SensorDistance {
    /// Perimeter coupling distance (m) to the nearest channel.
    Fixed(f64),
    /// U(11, 19) nm.
    UniformNakamura,
    /// Distance from the cluster centre ~ N(118, 59) nm truncated to [30, 300].
    Meinrenken,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ZoneSpec {
    pub arrangement: Arrangement,
    pub count: ChannelCount,
    pub distance: SensorDistance,
}

/// One active zone: channels, sensors and the onset offset draw z.
#[derive(Debug, Clone, PartialEq)]
pub struct Zone {
    pub channels: Vec<[f64; 2]>,
    pub sensors: Vec<[f64; 2]>,
    pub onset_z: f64,
    /// Sensors placed by the fallback of `perimeter_sensor` (deviation 1).
    pub fallback_sensors: usize,
}

/// Standard normal from two draws (Box-Muller, cosine branch).
pub fn normal(rng: &mut SplitMix64) -> f64 {
    let u1 = rng.next_f64();
    let u2 = rng.next_f64();
    (-2.0 * (1.0 - u1).ln()).sqrt() * (2.0 * PI * u2).cos()
}

pub fn lognormal_count(rng: &mut SplitMix64) -> usize {
    loop {
        let n = (2.645 + 0.7 * normal(rng)).exp().round();
        if (3.0..=73.0).contains(&n) {
            return n as usize;
        }
    }
}

/// First `n` points of the hexagonal lattice a (i + j/2, j sqrt3/2) ordered by
/// norm (exact integer i^2 + ij + j^2) then by atan2 in (-pi, pi], centred on
/// their centroid.
pub fn hex_cluster(n: usize, a: f64) -> Vec<[f64; 2]> {
    let k = (n as f64).sqrt().ceil() as i64 + 3;
    let mut pts: Vec<(i64, f64, [f64; 2])> = Vec::new();
    for i in -k..=k {
        for j in -k..=k {
            let x = a * (i as f64 + 0.5 * j as f64);
            let y = a * j as f64 * 3f64.sqrt() / 2.0;
            pts.push((i * i + i * j + j * j, y.atan2(x), [x, y]));
        }
    }
    pts.sort_by(|p, q| p.0.cmp(&q.0).then(p.1.total_cmp(&q.1)));
    let mut out: Vec<[f64; 2]> = pts.into_iter().take(n).map(|p| p.2).collect();
    let cx = out.iter().map(|p| p[0]).sum::<f64>() / n as f64;
    let cy = out.iter().map(|p| p[1]).sum::<f64>() / n as f64;
    for p in out.iter_mut() {
        p[0] -= cx;
        p[1] -= cy;
    }
    out
}

/// Random sequential addition in a disk with the density of the hexagonal
/// cluster, hard core 10 nm.
pub fn random_cluster(
    n: usize,
    a: f64,
    rng: &mut SplitMix64,
) -> Result<Vec<[f64; 2]>, &'static str> {
    let radius = (n as f64 * 3f64.sqrt() / 2.0 * a * a / PI).sqrt();
    let mut out: Vec<[f64; 2]> = Vec::with_capacity(n);
    for _ in 0..n {
        let mut placed = false;
        for _ in 0..10_000 {
            let r = radius * rng.next_f64().sqrt();
            let t = 2.0 * PI * rng.next_f64();
            let p = [r * t.cos(), r * t.sin()];
            if out.iter().all(|q| Layout::distance_m(p, *q) >= 10e-9) {
                out.push(p);
                placed = true;
                break;
            }
        }
        if !placed {
            return Err("random cluster: a channel needed more than 10000 attempts");
        }
    }
    Ok(out)
}

pub fn ring_cluster(n: usize, a: f64) -> Vec<[f64; 2]> {
    let r = n as f64 * a / (2.0 * PI);
    (0..n)
        .map(|k| {
            let t = 2.0 * PI * k as f64 / n as f64;
            [r * t.cos(), r * t.sin()]
        })
        .collect()
}

fn nearest_m(p: [f64; 2], channels: &[[f64; 2]]) -> f64 {
    channels
        .iter()
        .map(|c| Layout::distance_m(p, *c))
        .fold(f64::INFINITY, f64::min)
}

/// Outermost point on the ray at angle `phi` whose nearest channel lies at
/// `pcd_m`: down from R_max + pcd in 0.1 nm steps, then bisection to 1e-13 m.
///
/// Deviation 1 (docs/SPATIAL_RELEASE.md): when the whole line through the
/// centroid passes farther than `pcd_m` from every channel (it runs between
/// lattice rows, possible when pcd < a sqrt3/2), the registered search has no
/// solution. The sensor is then put at c + pcd u, with u the ray direction
/// and c the channel of largest projection on u, whose nearest channel is
/// exactly at pcd. The flag in the result says whether this was used.
pub fn perimeter_sensor(
    channels: &[[f64; 2]],
    phi: f64,
    pcd_m: f64,
) -> Result<([f64; 2], bool), &'static str> {
    match perimeter_on_ray(channels, phi, pcd_m) {
        Some(p) => Ok((p, false)),
        None => {
            let u = [phi.cos(), phi.sin()];
            let c = channels
                .iter()
                .copied()
                .max_by(|p, q| (p[0] * u[0] + p[1] * u[1]).total_cmp(&(q[0] * u[0] + q[1] * u[1])))
                .ok_or("perimeter sensor: no channels")?;
            Ok(([c[0] + pcd_m * u[0], c[1] + pcd_m * u[1]], true))
        }
    }
}

fn perimeter_on_ray(channels: &[[f64; 2]], phi: f64, pcd_m: f64) -> Option<[f64; 2]> {
    let at = |rho: f64| [rho * phi.cos(), rho * phi.sin()];
    let r_max = channels
        .iter()
        .map(|c| c[0].hypot(c[1]))
        .fold(0.0, f64::max);
    let mut hi = r_max + pcd_m;
    let mut lo = hi;
    loop {
        if nearest_m(at(lo), channels) < pcd_m {
            break;
        }
        hi = lo;
        lo -= 0.1e-9;
        if lo < -r_max - pcd_m {
            return None;
        }
    }
    while hi - lo > 1e-13 {
        let mid = 0.5 * (lo + hi);
        if nearest_m(at(mid), channels) < pcd_m {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    Some(at(0.5 * (lo + hi)))
}

/// Draw one active zone from `rng` in the registered order: N, random
/// positions, base angle, per-sensor distance, onset z.
pub fn draw_zone(spec: ZoneSpec, rng: &mut SplitMix64) -> Result<Zone, &'static str> {
    let a = CHANNEL_SPACING_NAKAMURA_2015_M;
    let n = match spec.count {
        ChannelCount::Fixed(n) => n,
        ChannelCount::LogNormal => lognormal_count(rng),
    };
    let channels = match spec.arrangement {
        Arrangement::Hex => hex_cluster(n, a),
        Arrangement::Random => random_cluster(n, a, rng)?,
        Arrangement::Ring => ring_cluster(n, a),
    };
    let phi0 = 2.0 * PI * rng.next_f64();
    let mut sensors = Vec::with_capacity(SENSORS_PER_ZONE);
    let mut fallback_sensors = 0;
    let mut perimeter = |phi, d| -> Result<[f64; 2], &'static str> {
        let (p, fell_back) = perimeter_sensor(&channels, phi, d)?;
        fallback_sensors += usize::from(fell_back);
        Ok(p)
    };
    for k in 0..SENSORS_PER_ZONE {
        let phi = phi0 + 2.0 * PI * k as f64 / SENSORS_PER_ZONE as f64;
        let s = match spec.distance {
            SensorDistance::Fixed(d) => perimeter(phi, d)?,
            SensorDistance::UniformNakamura => {
                let d = (11.0 + 8.0 * rng.next_f64()) * 1e-9;
                perimeter(phi, d)?
            }
            SensorDistance::Meinrenken => loop {
                let d = (118.0 + 59.0 * normal(rng)) * 1e-9;
                if !(30e-9..=300e-9).contains(&d) {
                    continue;
                }
                let p = [d * phi.cos(), d * phi.sin()];
                if nearest_m(p, &channels) >= 5e-9 {
                    break p;
                }
            },
        };
        sensors.push(s);
    }
    let onset_z = normal(rng);
    Ok(Zone {
        channels,
        sensors,
        onset_z,
        fallback_sensors,
    })
}
