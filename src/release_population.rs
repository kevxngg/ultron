//! Population of release sensors sharing one set of Ca2+ channels placed in
//! the plane of the active zone (stage 2 of synaptic fidelity, study M).
//!
//! Each channel is the C0-C1-O m^2 chain of the presynaptic terminal (mean
//! field or stochastic with a reproducible seed). Each sensor sees the linear
//! superposition of the buffered point sources of all open channels (steady
//! state excess-buffer nanodomain, as in [`crate::presynaptic`]), so sensors
//! close to the same channels see correlated Ca2+ and nanodomains of several
//! clusters overlap. Every sensor carries its own allosteric five-site sensor
//! and one release site with refill. The residual Ca2+ compartment, the bouton
//! channels and every physical constant are taken from a
//! [`TerminalParameters`], so one sensor in front of the 4 x 4 grid reproduces
//! [`crate::presynaptic::PresynapticTerminal`] (same random stream, same
//! arithmetic): the control of study M is study L.
//!
//! Not a three-dimensional diffusion solver: the nanodomain is in steady state
//! at every instant and sensors do not deplete or perturb it.
use crate::presynaptic::{
    calcium_gate_rates, ghk_single_channel_a, nanodomain_space_constant_m, SplitMix64,
    TerminalParameters, FARADAY, SENSOR_STATES,
};

const CLOSED0: u8 = 0;
const CLOSED1: u8 = 1;
const OPEN: u8 = 2;
/// Per sensor: occupancies 0..=5 bound, empty site, released.
const PER_SENSOR: usize = SENSOR_STATES + 2;
/// Shared: m, residual Ca2+, entered, extruded.
const SHARED: usize = 4;

/// Channel and sensor positions (m) in the plane of the active zone.
#[derive(Debug, Clone, PartialEq)]
pub struct Layout {
    pub channels: Vec<[f64; 2]>,
    pub sensors: Vec<[f64; 2]>,
}

impl Layout {
    /// Channels of a `rows` x `cols` grid with spacing `spacing_m`, row 0 on
    /// y = 0, and one sensor `offset_m` outside row 0 in front of column
    /// `sensor_col`: the geometry of
    /// [`crate::presynaptic::grid_distances_m`] in the same channel order.
    pub fn perimeter_grid(
        rows: usize,
        cols: usize,
        spacing_m: f64,
        sensor_col: usize,
        offset_m: f64,
    ) -> Self {
        let mut channels = Vec::with_capacity(rows * cols);
        for r in 0..rows {
            for c in 0..cols {
                channels.push([c as f64 * spacing_m, r as f64 * spacing_m]);
            }
        }
        Self {
            channels,
            sensors: vec![[sensor_col as f64 * spacing_m, -offset_m]],
        }
    }

    pub fn distance_m(a: [f64; 2], b: [f64; 2]) -> f64 {
        (a[0] - b[0]).hypot(a[1] - b[1])
    }
}

/// Population model: physics of `terminal` (its cluster fields are ignored),
/// positions of `layout`, optional interaction cutoff.
#[derive(Debug, Clone, PartialEq)]
pub struct PopulationParameters {
    pub terminal: TerminalParameters,
    pub layout: Layout,
    /// Channel-sensor pairs farther than this are ignored (None: all pairs).
    pub cutoff_m: Option<f64>,
    /// Smallest channel-sensor distance allowed (point sources diverge).
    pub min_distance_m: f64,
}

/// One sensor's view of the channels: indices and distances within cutoff.
#[derive(Debug, Clone, PartialEq)]
struct Neighbourhood {
    channels: Vec<usize>,
    distances: Vec<f64>,
}

#[derive(Debug, Clone)]
pub struct ReleasePopulation {
    p: PopulationParameters,
    near: Vec<Neighbourhood>,
    shared: [f64; SHARED],
    sensors: Vec<[f64; PER_SENSOR]>,
    voltage_v: f64,
    channels: Vec<u8>,
    rng: Option<SplitMix64>,
}

/// Snapshot of one sensor.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SensorReport {
    pub ca_mol_m3: f64,
    pub released: f64,
    pub release_rate_s: f64,
}

impl ReleasePopulation {
    /// Gate at steady state for `voltage_v`, channels sampled from it when
    /// stochastic, every sensor at binding equilibrium with its own Ca2+.
    pub fn new(p: PopulationParameters, voltage_v: f64) -> Result<Self, &'static str> {
        let t = &p.terminal;
        if p.layout.channels.is_empty() || p.layout.sensors.is_empty() {
            return Err("population needs channels and sensors");
        }
        if !(p.min_distance_m.is_finite() && p.min_distance_m > 0.0) {
            return Err("invalid minimum distance");
        }
        if !voltage_v.is_finite() || voltage_v.abs() > 0.2 {
            return Err("invalid initial voltage");
        }
        let mut near = Vec::with_capacity(p.layout.sensors.len());
        for s in &p.layout.sensors {
            let mut n = Neighbourhood {
                channels: Vec::new(),
                distances: Vec::new(),
            };
            for (i, c) in p.layout.channels.iter().enumerate() {
                let r = Layout::distance_m(*s, *c);
                if !r.is_finite() || r < p.min_distance_m {
                    return Err("a channel lies closer to a sensor than the minimum distance");
                }
                if p.cutoff_m.is_none_or(|cut| r <= cut) {
                    n.channels.push(i);
                    n.distances.push(r);
                }
            }
            near.push(n);
        }
        let (a, b) = calcium_gate_rates(voltage_v);
        let m = a / (a + b);
        let mut rng = t.stochastic_seed.map(SplitMix64::new);
        let mut channels = Vec::new();
        if let Some(r) = rng.as_mut() {
            let (c0, c1) = ((1.0 - m) * (1.0 - m), 2.0 * m * (1.0 - m));
            for _ in 0..p.layout.channels.len() {
                let u = r.next_f64();
                channels.push(if u < c0 {
                    CLOSED0
                } else if u < c0 + c1 {
                    CLOSED1
                } else {
                    OPEN
                });
            }
        }
        let shared = [m, t.ca_rest_mol_m3, 0.0, 0.0];
        let mut pop = Self {
            p,
            near,
            shared,
            sensors: Vec::new(),
            voltage_v,
            channels,
            rng,
        };
        let s = pop.p.terminal.sensor;
        let fixed = pop.rng.map(|_| pop.channels.as_slice());
        for j in 0..pop.near.len() {
            let ca_s = pop.sensor_calcium(j, m, fixed, t_rest(&pop.p), voltage_v);
            let mut occ = [1.0; SENSOR_STATES];
            for i in 0..5 {
                occ[i + 1] = occ[i] * (5 - i) as f64 * s.kon_m3_mol_s * ca_s
                    / ((i + 1) as f64 * s.koff_s * s.b.powi(i as i32));
            }
            let sum: f64 = occ.iter().sum();
            let mut x = [0.0; PER_SENSOR];
            for i in 0..SENSOR_STATES {
                x[i] = occ[i] / sum;
            }
            pop.sensors.push(x);
        }
        Ok(pop)
    }

    pub fn sensor_count(&self) -> usize {
        self.sensors.len()
    }

    pub fn open_channels(&self) -> f64 {
        match self.rng {
            Some(_) => self.channels.iter().filter(|c| **c == OPEN).count() as f64,
            None => self.p.layout.channels.len() as f64 * self.shared[0] * self.shared[0],
        }
    }

    pub fn residual_calcium_mol_m3(&self) -> f64 {
        self.shared[1]
    }

    pub fn report(&self, j: usize) -> SensorReport {
        let fixed = self.rng.map(|_| self.channels.as_slice());
        let x = &self.sensors[j];
        let s = self.p.terminal.sensor;
        SensorReport {
            ca_mol_m3: self.sensor_calcium(
                j,
                self.shared[0],
                fixed,
                self.shared[1],
                self.voltage_v,
            ),
            released: x[SENSOR_STATES + 1],
            release_rate_s: (0..SENSOR_STATES).map(|i| s.fusion_rate_s(i) * x[i]).sum(),
        }
    }

    /// Ca2+ at sensor `j`: residual plus every open channel's buffered point
    /// source (mean field: m^2 times every channel).
    fn sensor_calcium(&self, j: usize, m: f64, sampled: Option<&[u8]>, ca_res: f64, v: f64) -> f64 {
        let t = &self.p.terminal;
        let i = ghk_single_channel_a(
            t.channel_permeability_m3_s,
            v,
            ca_res,
            t.ca_out_mol_m3,
            t.temperature_k,
        );
        let per_channel = (-i / (2.0 * FARADAY)).max(0.0);
        let lambda = nanodomain_space_constant_m(t.ca_diffusion_m2_s, &t.mobile_buffers, ca_res);
        let kernel =
            |r: f64| (-r / lambda).exp() / (4.0 * std::f64::consts::PI * t.ca_diffusion_m2_s * r);
        let n = &self.near[j];
        let weighted: f64 = match sampled {
            Some(states) => n
                .distances
                .iter()
                .zip(&n.channels)
                .filter(|(_, c)| states[**c] == OPEN)
                .map(|(r, _)| kernel(*r))
                .sum(),
            None => m * m * n.distances.iter().map(|r| kernel(*r)).sum::<f64>(),
        };
        ca_res + per_channel * weighted
    }

    /// Time derivative of the shared state and of every sensor.
    fn derivative(
        &self,
        shared: &[f64; SHARED],
        sensors: &[[f64; PER_SENSOR]],
        v: f64,
        fixed: Option<&[u8]>,
    ) -> ([f64; SHARED], Vec<[f64; PER_SENSOR]>) {
        let t = &self.p.terminal;
        let mut ds = [0.0; SHARED];
        let (a, b) = calcium_gate_rates(v);
        let m = shared[0];
        ds[0] = a * (1.0 - m) - b * m;
        let ca = shared[1];
        let i = ghk_single_channel_a(
            t.channel_permeability_m3_s,
            v,
            ca,
            t.ca_out_mol_m3,
            t.temperature_k,
        );
        let entry_mol_s = -i / (2.0 * FARADAY) * t.bouton_channels * m * m;
        let extrusion_mol_s = t.extrusion_s * (ca - t.ca_rest_mol_m3) * t.bouton_volume_m3;
        let ratio = 1.0
            + t.fixed_binding_ratio
            + t.mobile_buffers
                .iter()
                .map(|b| b.binding_ratio(ca))
                .sum::<f64>();
        ds[1] = if t.clamp_residual {
            0.0
        } else {
            (entry_mol_s - extrusion_mol_s) / (t.bouton_volume_m3 * ratio)
        };
        if t.clamp_residual {
            ds[2] = 0.0;
            ds[3] = 0.0;
        } else {
            ds[2] = entry_mol_s;
            ds[3] = extrusion_mol_s;
        }
        let s = t.sensor;
        let mut out = Vec::with_capacity(sensors.len());
        for (j, x) in sensors.iter().enumerate() {
            let ca_s = self.sensor_calcium(j, m, fixed, ca, v);
            let mut d = [0.0; PER_SENSOR];
            let mut release = 0.0;
            for k in 0..SENSOR_STATES {
                let up = if k < 5 {
                    (5 - k) as f64 * s.kon_m3_mol_s * ca_s * x[k]
                } else {
                    0.0
                };
                let down = if k > 0 {
                    k as f64 * s.koff_s * s.b.powi(k as i32 - 1) * x[k]
                } else {
                    0.0
                };
                let fuse = s.fusion_rate_s(k) * x[k];
                d[k] -= up + down + fuse;
                if k < 5 {
                    d[k + 1] += up;
                }
                if k > 0 {
                    d[k - 1] += down;
                }
                release += fuse;
            }
            let refill = x[SENSOR_STATES] / t.refill_s;
            d[0] += refill;
            d[SENSOR_STATES] = release - refill;
            d[SENSOR_STATES + 1] = release;
            out.push(d);
        }
        (ds, out)
    }

    /// RK4 step with linear voltage across the step; channel transitions are
    /// tested once per step with the midpoint rates, in channel order, exactly
    /// as in the presynaptic terminal. Transactional on error.
    pub fn step(&mut self, dt_s: f64, v_start: f64, v_end: f64) -> Result<(), &'static str> {
        if !dt_s.is_finite() || dt_s <= 0.0 || dt_s > 1e-5 {
            return Err("population timestep must be in (0, 10 us]");
        }
        if !v_start.is_finite() || !v_end.is_finite() || v_start.abs() > 0.2 || v_end.abs() > 0.2 {
            return Err("invalid presynaptic voltage");
        }
        let vm = 0.5 * (v_start + v_end);
        let mut channels = self.channels.clone();
        let mut rng = self.rng;
        if let Some(r) = rng.as_mut() {
            let (a, b) = calcium_gate_rates(vm);
            for c in channels.iter_mut() {
                let (up, down) = match *c {
                    CLOSED0 => (2.0 * a, 0.0),
                    CLOSED1 => (a, b),
                    _ => (0.0, 2.0 * b),
                };
                let leave = -(-(up + down) * dt_s).exp_m1();
                if r.next_f64() < leave {
                    *c = if *c == CLOSED1 {
                        if r.next_f64() * (up + down) < up {
                            OPEN
                        } else {
                            CLOSED0
                        }
                    } else {
                        CLOSED1
                    };
                }
            }
        }
        let fixed = rng.map(|_| channels.as_slice());
        let stage = |s: &[f64; SHARED],
                     x: &[[f64; PER_SENSOR]],
                     ks: &[f64; SHARED],
                     kx: &[[f64; PER_SENSOR]],
                     h: f64| {
            let mut s2 = *s;
            for i in 0..SHARED {
                s2[i] += h * ks[i];
            }
            let x2: Vec<[f64; PER_SENSOR]> = x
                .iter()
                .zip(kx)
                .map(|(a, k)| {
                    let mut y = *a;
                    for i in 0..PER_SENSOR {
                        y[i] += h * k[i];
                    }
                    y
                })
                .collect();
            (s2, x2)
        };
        let (s0, x0) = (self.shared, &self.sensors);
        let (k1s, k1x) = self.derivative(&s0, x0, v_start, fixed);
        let (s1, x1) = stage(&s0, x0, &k1s, &k1x, dt_s / 2.0);
        let (k2s, k2x) = self.derivative(&s1, &x1, vm, fixed);
        let (s2, x2) = stage(&s0, x0, &k2s, &k2x, dt_s / 2.0);
        let (k3s, k3x) = self.derivative(&s2, &x2, vm, fixed);
        let (s3, x3) = stage(&s0, x0, &k3s, &k3x, dt_s);
        let (k4s, k4x) = self.derivative(&s3, &x3, v_end, fixed);
        let mut ns = s0;
        for i in 0..SHARED {
            ns[i] += dt_s / 6.0 * (k1s[i] + 2.0 * k2s[i] + 2.0 * k3s[i] + k4s[i]);
        }
        if self.p.terminal.clamp_residual {
            ns[1] = self.p.terminal.ca_rest_mol_m3;
        }
        let mut nx = x0.clone();
        for (j, y) in nx.iter_mut().enumerate() {
            for i in 0..PER_SENSOR {
                y[i] += dt_s / 6.0 * (k1x[j][i] + 2.0 * k2x[j][i] + 2.0 * k3x[j][i] + k4x[j][i]);
            }
        }
        let tol = 1e-12;
        if ns.iter().any(|v| !v.is_finite())
            || !(-tol..=1.0 + tol).contains(&ns[0])
            || ns[1] <= 0.0
            || nx.iter().any(|y| {
                y.iter().any(|v| !v.is_finite())
                    || y[..=SENSOR_STATES]
                        .iter()
                        .any(|v| !(-tol..=1.0 + tol).contains(v))
            })
        {
            return Err("population step left the valid state space");
        }
        self.shared = ns;
        self.sensors = nx;
        self.voltage_v = v_end;
        self.channels = channels;
        self.rng = rng;
        Ok(())
    }
}

fn t_rest(p: &PopulationParameters) -> f64 {
    p.terminal.ca_rest_mol_m3
}
