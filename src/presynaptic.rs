//! Presynaptic terminal: voltage-gated Ca2+ entry, buffered nanodomain at the
//! release sensor, five-site allosteric sensor, finite release sites and
//! residual Ca2+ with extrusion. Cluster channels are mean field by default or
//! stochastic C0-C1-O chains with a reproducible seed (`stochastic_seed`, since
//! v0.24), at one distance or one distance per channel (`cluster_distances_m`,
//! since v0.25). The nanodomain is the steady-state excess-buffer
//! approximation; release sites are a mean field over occupancy. Not vesicle
//! geometry or a three-dimensional diffusion solver.
//!
//! Sources: Ca2+ channel m^2 gating of the calyx of Held (Borst & Sakmann 1998,
//! as written in Neishabouri & Faisal 2014); allosteric sensor (Lou, Scheuss &
//! Schneggenburger 2005); linearized nanodomain with mobile buffers (Neher 1986;
//! Naraghi & Neher 1997); buffer and diffusion constants from Reva, DiGregorio &
//! Grebenkov (arXiv:2004.04510, Table 1). Units are SI: mol/m3 (= mM), m, s, V.

use crate::coupled::FARADAY_C_MOL;

pub const FARADAY: f64 = FARADAY_C_MOL;
use crate::constants::GAS_CONSTANT_J_MOL_K as GAS_CONSTANT;
/// Number of states of the allosteric sensor (0..=5 bound Ca2+).
pub const SENSOR_STATES: usize = 6;
const STATE: usize = 12;

/// SplitMix64 (Vigna): small, dependency-free and easy to reproduce exactly
/// in the independent validator. Not cryptographic.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    /// Uniform in [0, 1) with 53 random bits.
    pub fn next_f64(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 * (1.0 / (1u64 << 53) as f64)
    }
}

/// Channel states of the two-gate m^2 scheme: C0 <-> C1 <-> O.
const CLOSED0: u8 = 0;
const CLOSED1: u8 = 1;
const OPEN: u8 = 2;

/// Distances (m) from a sensor to the channels of a `rows` x `cols` grid with
/// spacing `spacing_m`, the sensor lying `offset_m` outside row 0 in front of
/// column `sensor_col` (perimeter coupling).
pub fn grid_distances_m(
    rows: usize,
    cols: usize,
    spacing_m: f64,
    sensor_col: usize,
    offset_m: f64,
) -> Result<Vec<f64>, &'static str> {
    if rows == 0
        || cols == 0
        || sensor_col >= cols
        || !spacing_m.is_finite()
        || spacing_m <= 0.0
        || !offset_m.is_finite()
        || offset_m <= 0.0
    {
        return Err("invalid channel grid");
    }
    let mut d = Vec::with_capacity(rows * cols);
    for r in 0..rows {
        for c in 0..cols {
            let dx = (c as f64 - sensor_col as f64) * spacing_m;
            let dy = offset_m + r as f64 * spacing_m;
            d.push((dx * dx + dy * dy).sqrt());
        }
    }
    Ok(d)
}

/// Maximal single-channel current during the AP at the P14 calyx (A, inward
/// negative; Nakamura et al. 2015, Table S2: 0.35 pA).
pub const CALYX_P14_PEAK_CURRENT_A: f64 = -0.35e-12;

/// Membrane voltage at the maximal mean-field cluster Ca2+ current of a
/// voltage trace sampled every `dt_s`, searched over the first `steps` steps
/// with the same linear-voltage RK4 used by the terminal (Nakamura's V*: the
/// potential at the time of maximal ICa). Uses the permeability, resting Ca2+,
/// external Ca2+ and temperature of `p`.
pub fn voltage_at_peak_current(v: &[f64], dt_s: f64, steps: usize, p: &TerminalParameters) -> f64 {
    let (a, b) = calcium_gate_rates(v[0]);
    let mut m = a / (a + b);
    let dm = |m: f64, v: f64| {
        let (a, b) = calcium_gate_rates(v);
        a * (1.0 - m) - b * m
    };
    let (mut best, mut v_best) = (0.0f64, v[0]);
    for k in 0..steps.min(v.len() - 1) {
        let (v0, v1) = (v[k], v[k + 1]);
        let vm = 0.5 * (v0 + v1);
        let k1 = dm(m, v0);
        let k2 = dm(m + dt_s / 2.0 * k1, vm);
        let k3 = dm(m + dt_s / 2.0 * k2, vm);
        let k4 = dm(m + dt_s * k3, v1);
        m += dt_s / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
        let i = -ghk_single_channel_a(
            p.channel_permeability_m3_s,
            v1,
            p.ca_rest_mol_m3,
            p.ca_out_mol_m3,
            p.temperature_k,
        ) * m
            * m;
        if i > best {
            best = i;
            v_best = v1;
        }
    }
    v_best
}

/// GHK permeability (m3/s) for which one open channel carries `target_a` at
/// `voltage_v` with 2 mM external Ca2+ and the resting internal Ca2+ of `p`.
pub fn permeability_for_peak_current(target_a: f64, voltage_v: f64, p: &TerminalParameters) -> f64 {
    let unit = ghk_single_channel_a(1.0, voltage_v, p.ca_rest_mol_m3, 2.0, p.temperature_k);
    target_a / unit
}

/// Opening and closing rates (1/s) of one m gate; V in volts, absolute.
pub fn calcium_gate_rates(voltage_v: f64) -> (f64, f64) {
    let mv = voltage_v * 1000.0;
    (1780.0 * (mv / 23.3).exp(), 140.0 * (-mv / 15.0).exp())
}

/// Goldman-Hodgkin-Katz current (A) of one open Ca2+ channel with permeability
/// `p_m3_s`. Sign convention: positive is outward, so Ca2+ entry is NEGATIVE
/// (e.g. -0.35 pA); the entering flux in mol/s is `-i / (2 F)`.
pub fn ghk_single_channel_a(p_m3_s: f64, voltage_v: f64, ca_in: f64, ca_out: f64, t_k: f64) -> f64 {
    let x = 2.0 * FARADAY * voltage_v / (GAS_CONSTANT * t_k);
    let factor = if x.abs() < 1e-6 {
        // x / (1 - e^-x) = 1 + x/2 + x^2/12 + O(x^4)
        1.0 + x / 2.0 + x * x / 12.0
    } else {
        x / -(-x).exp_m1()
    };
    p_m3_s * 2.0 * FARADAY * factor * (ca_in - ca_out * (-x).exp())
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MobileBuffer {
    pub total_mol_m3: f64,
    pub kon_m3_mol_s: f64,
    pub koff_s: f64,
}

impl MobileBuffer {
    pub fn dissociation_mol_m3(self) -> f64 {
        self.koff_s / self.kon_m3_mol_s
    }
    /// Ca2+-free fraction times total, at equilibrium with free Ca2+.
    pub fn free_mol_m3(self, ca: f64) -> f64 {
        let kd = self.dissociation_mol_m3();
        self.total_mol_m3 * kd / (kd + ca)
    }
    /// d(bound)/d(free Ca) at equilibrium: the buffer's binding ratio.
    pub fn binding_ratio(self, ca: f64) -> f64 {
        let kd = self.dissociation_mol_m3();
        self.total_mol_m3 * kd / (kd + ca).powi(2)
    }
    /// ATP as a mobile Ca2+ buffer: kon 1e8 /M/s, koff 1e4 /s (Reva et al., Table 1).
    pub fn atp(total_mol_m3: f64) -> Self {
        Self {
            total_mol_m3,
            kon_m3_mol_s: 1e5,
            koff_s: 1e4,
        }
    }
    /// EGTA: kon 1.05e7 /M/s, koff 0.735 /s (Reva et al., Table 1).
    pub fn egta(total_mol_m3: f64) -> Self {
        Self {
            total_mol_m3,
            kon_m3_mol_s: 1.05e4,
            koff_s: 0.735,
        }
    }
    /// BAPTA: on rate 40 times EGTA with comparable affinity (Eggermann et al.
    /// 2012); the same dissociation constant as EGTA is assumed.
    pub fn bapta(total_mol_m3: f64) -> Self {
        Self {
            total_mol_m3,
            kon_m3_mol_s: 40.0 * 1.05e4,
            koff_s: 40.0 * 0.735,
        }
    }
}

/// lambda = sqrt(D / sum(kon_j B_free_j)) (excess-buffer approximation).
pub fn nanodomain_space_constant_m(diffusion_m2_s: f64, buffers: &[MobileBuffer], ca: f64) -> f64 {
    let rate: f64 = buffers
        .iter()
        .map(|b| b.kon_m3_mol_s * b.free_mol_m3(ca))
        .sum();
    if rate > 0.0 {
        (diffusion_m2_s / rate).sqrt()
    } else {
        f64::INFINITY
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SensorParameters {
    pub kon_m3_mol_s: f64,
    pub koff_s: f64,
    pub b: f64,
    pub f: f64,
    pub l_plus_s: f64,
    /// Extra fusion rate from the fully bound state only (five-site model of
    /// Schneggenburger & Neher 2000 / Kochubey et al. 2009); 0 for Lou 2005.
    pub fusion_full_s: f64,
}

impl SensorParameters {
    /// Kochubey, Han & Schneggenburger 2009 (J Physiol 587:3009, PMC2718258,
    /// Fig. 6 legend), P12-15 rat calyx, 21-24 deg C: kon 1.15e8 /M/s,
    /// koff 7900 /s, b 0.26, fusion gamma 6960 /s from the fully bound state,
    /// no allosteric fusion. Nakamura et al. 2015 Table S2 prints the fusion
    /// rate as 0.696 /ms (U-2026-018); this is the original value.
    pub fn kochubey_2009_p12_15() -> Self {
        Self {
            kon_m3_mol_s: 1.15e5,
            koff_s: 7900.0,
            b: 0.26,
            f: 1.0,
            l_plus_s: 0.0,
            fusion_full_s: 6960.0,
        }
    }

    /// Fusion rate (1/s) of a sensor with `bound` Ca2+ ions.
    pub fn fusion_rate_s(&self, bound: usize) -> f64 {
        self.l_plus_s * self.f.powi(bound as i32)
            + if bound == SENSOR_STATES - 1 {
                self.fusion_full_s
            } else {
                0.0
            }
    }
}

impl Default for SensorParameters {
    /// Lou, Scheuss & Schneggenburger 2005: kon 1e8 /M/s, koff 4000 /s,
    /// b 0.5, f 31.3, l+ 2e-4 /s.
    fn default() -> Self {
        Self {
            kon_m3_mol_s: 1e5,
            koff_s: 4000.0,
            b: 0.5,
            f: 31.3,
            l_plus_s: 2e-4,
            fusion_full_s: 0.0,
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct TerminalParameters {
    pub temperature_k: f64,
    pub ca_out_mol_m3: f64,
    pub ca_rest_mol_m3: f64,
    /// Permeability of one open channel (m3/s).
    pub channel_permeability_m3_s: f64,
    /// Channels whose nanodomains overlap at one sensor, all at `coupling_distance_m`.
    pub cluster_channels: f64,
    /// Channels feeding the bouton's residual Ca2+.
    pub bouton_channels: f64,
    pub coupling_distance_m: f64,
    pub ca_diffusion_m2_s: f64,
    pub mobile_buffers: Vec<MobileBuffer>,
    pub bouton_volume_m3: f64,
    /// Binding ratio of immobile endogenous buffers.
    pub fixed_binding_ratio: f64,
    /// Extrusion rate constant on free Ca2+ excess (1/s).
    pub extrusion_s: f64,
    /// Time constant to refill an empty release site (s).
    pub refill_s: f64,
    pub sensor: SensorParameters,
    /// Control: hold residual Ca2+ at rest (no facilitation by residual Ca2+).
    pub clamp_residual: bool,
    /// None: every cluster channel at `coupling_distance_m`. Some(d): one
    /// distance per cluster channel (length = `cluster_channels`).
    pub cluster_distances_m: Option<Vec<f64>>,
    /// None: mean-field cluster (expected m^2 open channels). Some(seed):
    /// each cluster channel is a C0-C1-O Markov chain sampled with this seed.
    pub stochastic_seed: Option<u64>,
}

impl TerminalParameters {
    /// Reference terminal; values marked "hypothesis" are not identified by data.
    /// Its temperature is `coupled::HH_SQUID_TEMPERATURE_K` (6.3 deg C, the
    /// squid-axon HH temperature), kept so studies C and D stay reproducible; it
    /// is not a physiological terminal temperature. Set `temperature_k`
    /// explicitly in new experiments.
    pub fn reference(ca_out_mol_m3: f64) -> Self {
        let p_ch = 0.3e-12 / (2.0 * FARADAY * 2.0); // hypothesis: 0.3 pA at 0 mV, 2 mM
        Self {
            temperature_k: crate::coupled::HH_SQUID_TEMPERATURE_K,
            ca_out_mol_m3,
            ca_rest_mol_m3: 5e-5,
            channel_permeability_m3_s: p_ch,
            cluster_channels: 3.0,      // hypothesis
            bouton_channels: 30.0,      // hypothesis
            coupling_distance_m: 20e-9, // nanodomain range (Eggermann et al. 2012)
            ca_diffusion_m2_s: 2.2e-10,
            mobile_buffers: vec![MobileBuffer::atp(0.2)],
            bouton_volume_m3: 2.0 / 3.0 * std::f64::consts::PI * (300e-9f64).powi(3),
            fixed_binding_ratio: 40.0, // Helmchen, Borst & Sakmann 1997
            extrusion_s: 41.0 / 0.05,  // hypothesis: 50 ms decay with ratio 40
            refill_s: 5.0,             // hypothesis
            sensor: SensorParameters::default(),
            clamp_residual: false,
            stochastic_seed: None,
            cluster_distances_m: None,
        }
    }

    /// Calyx of Held at P14 as used by study E (v0.24), after Nakamura et al.
    /// 2015 (Neuron 85:145). From Table S2: 18 channels per cluster (here all
    /// placed at 19 nm, whereas 18-20 nm is the distance to the *nearest* open
    /// channel in their perimeter model), ATP kon 500 /mM/ms and koff 100 /ms
    /// with 0.176 mM available (the table gives 0.27 mM with 10 mM EGTA; study E
    /// used 0.176 in every arm), fixed buffer 4 mM with KD 100 uM (ratio 40),
    /// D_Ca 0.22 um2/ms, basal Ca2+ 10 nM. The 0.15 pA at 0 mV is NOT the
    /// simulation value: it comes from their channel-count estimate; Table S2
    /// uses 0.35 pA at the AP peak (GHK from 0.15 pA gives ~0.53 pA there).
    /// Known departures are documented in docs/PRESYNAPTIC.md. Bouton channels,
    /// volume, extrusion and refill stay hypotheses from `reference`.
    ///
    /// Frozen so study E (v0.24) stays reproducible. New experiments should use
    /// [`TerminalParameters::calyx_p14_corrected`].
    pub fn calyx_p14_study_e(ca_out_mol_m3: f64, seed: u64) -> Self {
        let mut p = Self::reference(ca_out_mol_m3);
        p.temperature_k = 297.15;
        p.channel_permeability_m3_s = 0.15e-12 / (2.0 * FARADAY * 2.0);
        p.cluster_channels = 18.0;
        p.coupling_distance_m = 19e-9;
        p.mobile_buffers = vec![MobileBuffer {
            total_mol_m3: 0.176,
            kon_m3_mol_s: 5e5,
            koff_s: 1e5,
        }];
        p.ca_rest_mol_m3 = 1e-5;
        p.stochastic_seed = Some(seed);
        p
    }

    /// Calyx of Held at P14 with the corrections found in studies E-G
    /// (Nakamura et al. 2015, Neuron 85:145): 16 stochastic channels on a 4 x 4
    /// grid with 20 nm spacing (Fig. 7 stochastic model), sensor 15 nm outside
    /// the cluster in front of column 1 (stochastic perimeter coupling 11-19 nm),
    /// and the single-channel permeability that gives
    /// [`CALYX_P14_PEAK_CURRENT_A`] at the time of maximal Ca2+ current, which
    /// depends on the spike and is computed with
    /// [`permeability_for_peak_current`]. ATP 0.176 mM available; use
    /// [`TerminalParameters::add_egta_10mm_calyx_p14`] for the 10 mM EGTA
    /// condition (Table S2: 0.27 mM ATP available then).
    ///
    /// The permeability must come from the spike that drives the terminal;
    /// prefer [`TerminalParameters::calyx_p14_corrected_for_spike`], or compute it
    /// as follows (search window: the first spike only):
    ///
    /// ```
    /// use neurogenesis_atomic_core::presynaptic::*;
    /// let v = vec![-0.065; 600]; // presynaptic voltage sampled every dt
    /// let reference = TerminalParameters::calyx_p14_study_e(2.0, 0);
    /// let v_star = voltage_at_peak_current(&v, 1e-6, 500, &reference);
    /// let p = permeability_for_peak_current(CALYX_P14_PEAK_CURRENT_A, v_star, &reference);
    /// let terminal = TerminalParameters::calyx_p14_corrected(2.0, 7, p);
    /// assert_eq!(terminal.cluster_channels, 16.0);
    /// ```
    pub fn calyx_p14_corrected(ca_out_mol_m3: f64, seed: u64, permeability_m3_s: f64) -> Self {
        let mut p = Self::calyx_p14_study_e(ca_out_mol_m3, seed);
        p.channel_permeability_m3_s = permeability_m3_s;
        p.cluster_channels = 16.0;
        p.cluster_distances_m =
            Some(grid_distances_m(4, 4, 20e-9, 1, 15e-9).expect("constant grid is valid"));
        p
    }

    /// [`TerminalParameters::calyx_p14_corrected`] with the permeability computed
    /// from the presynaptic voltage trace `v` (sampled every `dt_s`), searching
    /// the maximal Ca2+ current over the first `search_steps` steps (the first
    /// spike). Uses the study-E reference only to evaluate V* and the GHK unit
    /// current at 2 mM, exactly as studies F and G.
    pub fn calyx_p14_corrected_for_spike(
        ca_out_mol_m3: f64,
        seed: u64,
        v: &[f64],
        dt_s: f64,
        search_steps: usize,
    ) -> Self {
        let reference = Self::calyx_p14_study_e(2.0, 0);
        let v_star = voltage_at_peak_current(v, dt_s, search_steps, &reference);
        let permeability =
            permeability_for_peak_current(CALYX_P14_PEAK_CURRENT_A, v_star, &reference);
        Self::calyx_p14_corrected(ca_out_mol_m3, seed, permeability)
    }

    /// 10 mM EGTA with the ATP available in that condition at the P14 calyx
    /// (Nakamura et al. 2015, Table S2: 0.27 mM). Expects ATP as the first
    /// mobile buffer, as in the calyx presets.
    pub fn add_egta_10mm_calyx_p14(&mut self) {
        self.mobile_buffers[0].total_mol_m3 = 0.27;
        self.mobile_buffers.push(MobileBuffer::egta(10.0));
    }

    fn validate(&self) -> Result<(), &'static str> {
        let positive = [
            self.temperature_k,
            self.ca_out_mol_m3,
            self.ca_rest_mol_m3,
            self.channel_permeability_m3_s,
            self.coupling_distance_m,
            self.ca_diffusion_m2_s,
            self.bouton_volume_m3,
            self.extrusion_s,
            self.refill_s,
            self.sensor.kon_m3_mol_s,
            self.sensor.koff_s,
            self.sensor.b,
            self.sensor.f,
        ];
        let nonnegative = [
            self.cluster_channels,
            self.bouton_channels,
            self.fixed_binding_ratio,
            self.sensor.l_plus_s,
            self.sensor.fusion_full_s,
        ];
        if !positive.iter().all(|x| x.is_finite() && *x > 0.0)
            || !nonnegative.iter().all(|x| x.is_finite() && *x >= 0.0)
            || self.mobile_buffers.iter().any(|b| {
                ![b.total_mol_m3, b.kon_m3_mol_s, b.koff_s]
                    .iter()
                    .all(|x| x.is_finite() && *x >= 0.0)
                    || b.kon_m3_mol_s == 0.0
                    || b.koff_s == 0.0
            })
        {
            return Err("invalid presynaptic terminal parameters");
        }
        if let Some(d) = &self.cluster_distances_m {
            if d.len() as f64 != self.cluster_channels
                || d.iter().any(|r| !r.is_finite() || *r <= 0.0)
            {
                return Err("cluster distances must be positive, one per cluster channel");
            }
        }
        if self.stochastic_seed.is_some()
            && (self.cluster_channels.fract() != 0.0 || self.cluster_channels > 10_000.0)
        {
            return Err("stochastic cluster needs a whole number of channels (<= 10000)");
        }
        Ok(())
    }

    /// Total (free + buffered) Ca2+ amount at free concentration `ca` (mol).
    pub fn total_calcium_mol(&self, ca: f64) -> f64 {
        let bound: f64 = self
            .mobile_buffers
            .iter()
            .map(|b| b.total_mol_m3 - b.free_mol_m3(ca))
            .sum();
        self.bouton_volume_m3 * (ca * (1.0 + self.fixed_binding_ratio) + bound)
    }
}

/// x[0] m, x[1] residual free Ca2+, x[2..8] occupied release sites by number of
/// bound Ca2+, x[8] empty sites, x[9] released sites, x[10] Ca2+ entered (mol),
/// x[11] Ca2+ extruded (mol).
#[derive(Debug, Clone)]
pub struct PresynapticTerminal {
    p: TerminalParameters,
    x: [f64; STATE],
    voltage_v: f64,
    channels: Vec<u8>,
    rng: Option<SplitMix64>,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TerminalReport {
    pub open_probability: f64,
    pub single_channel_a: f64,
    pub residual_ca_mol_m3: f64,
    pub sensor_ca_mol_m3: f64,
    pub space_constant_m: f64,
    pub release_rate_s: f64,
    pub released_sites: f64,
    pub entered_mol: f64,
    pub extruded_mol: f64,
}

impl PresynapticTerminal {
    /// Gate at steady state for `voltage_v`; sensor at Ca2+ binding equilibrium
    /// for the resulting sensor Ca2+; all sites occupied.
    pub fn new(p: TerminalParameters, voltage_v: f64) -> Result<Self, &'static str> {
        p.validate()?;
        if !voltage_v.is_finite() || voltage_v.abs() > 0.2 {
            return Err("invalid initial voltage");
        }
        let (a, b) = calcium_gate_rates(voltage_v);
        let mut x = [0.0; STATE];
        x[0] = a / (a + b);
        x[1] = p.ca_rest_mol_m3;
        let mut rng = p.stochastic_seed.map(SplitMix64::new);
        let mut channels = Vec::new();
        if let Some(r) = rng.as_mut() {
            let m = x[0];
            let (c0, c1) = ((1.0 - m) * (1.0 - m), 2.0 * m * (1.0 - m));
            for _ in 0..p.cluster_channels as usize {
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
        let ca_s = sensor_calcium(&p, x[0], sampled(&p, &channels), x[1], voltage_v);
        let s = p.sensor;
        let mut occ = [1.0; SENSOR_STATES];
        for i in 0..5 {
            occ[i + 1] = occ[i] * (5 - i) as f64 * s.kon_m3_mol_s * ca_s
                / ((i + 1) as f64 * s.koff_s * s.b.powi(i as i32));
        }
        let sum: f64 = occ.iter().sum();
        for i in 0..SENSOR_STATES {
            x[2 + i] = occ[i] / sum;
        }
        Ok(Self {
            p,
            x,
            voltage_v,
            channels,
            rng,
        })
    }

    /// Open cluster channels now: sampled count, or m^2 times the cluster size.
    pub fn open_cluster_channels(&self) -> f64 {
        open_count(&self.p, &self.channels, self.x[0])
    }

    pub fn parameters(&self) -> &TerminalParameters {
        &self.p
    }
    pub fn sensor_states(&self) -> [f64; SENSOR_STATES] {
        let mut s = [0.0; SENSOR_STATES];
        s.copy_from_slice(&self.x[2..8]);
        s
    }
    pub fn empty_sites(&self) -> f64 {
        self.x[8]
    }
    pub fn residual_calcium_mol_m3(&self) -> f64 {
        self.x[1]
    }
    pub fn sensor_calcium_mol_m3(&self) -> f64 {
        sensor_calcium(
            &self.p,
            self.x[0],
            sampled(&self.p, &self.channels),
            self.x[1],
            self.voltage_v,
        )
    }
    pub fn total_calcium_mol(&self) -> f64 {
        self.p.total_calcium_mol(self.x[1])
    }

    pub fn report(&self) -> TerminalReport {
        let x = &self.x;
        let s = self.p.sensor;
        TerminalReport {
            open_probability: x[0] * x[0],
            single_channel_a: ghk_single_channel_a(
                self.p.channel_permeability_m3_s,
                self.voltage_v,
                x[1],
                self.p.ca_out_mol_m3,
                self.p.temperature_k,
            ),
            residual_ca_mol_m3: x[1],
            sensor_ca_mol_m3: self.sensor_calcium_mol_m3(),
            space_constant_m: nanodomain_space_constant_m(
                self.p.ca_diffusion_m2_s,
                &self.p.mobile_buffers,
                x[1],
            ),
            release_rate_s: (0..SENSOR_STATES)
                .map(|i| s.fusion_rate_s(i) * x[2 + i])
                .sum(),
            released_sites: x[9],
            entered_mol: x[10],
            extruded_mol: x[11],
        }
    }

    /// RK4 step with the membrane voltage interpolated linearly from `v_start`
    /// to `v_end` across the step. Transactional on error.
    pub fn step(&mut self, dt_s: f64, v_start: f64, v_end: f64) -> Result<(), &'static str> {
        if !dt_s.is_finite() || dt_s <= 0.0 || dt_s > 1e-5 {
            return Err("presynaptic timestep must be in (0, 10 us]");
        }
        if !v_start.is_finite() || !v_end.is_finite() || v_start.abs() > 0.2 || v_end.abs() > 0.2 {
            return Err("invalid presynaptic voltage");
        }
        let vm = 0.5 * (v_start + v_end);
        // Stochastic cluster: one transition test per channel with the rates at
        // the step midpoint, then the open count is held over the RK4 step.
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
                        // C0 can only open one gate; O can only close one.
                        CLOSED1
                    };
                }
            }
        }
        let fixed = rng.map(|_| channels.as_slice());
        let f = |x: &[f64; STATE], v: f64| derivative(&self.p, x, v, fixed);
        let k1 = f(&self.x, v_start);
        let k2 = f(&add(&self.x, &k1, dt_s / 2.0), vm);
        let k3 = f(&add(&self.x, &k2, dt_s / 2.0), vm);
        let k4 = f(&add(&self.x, &k3, dt_s), v_end);
        let mut next = self.x;
        for i in 0..STATE {
            next[i] += dt_s / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
        }
        if self.p.clamp_residual {
            next[1] = self.p.ca_rest_mol_m3;
        }
        let tol = 1e-12;
        if next.iter().any(|v| !v.is_finite())
            || !(-tol..=1.0 + tol).contains(&next[0])
            || next[1] <= 0.0
            || next[2..9].iter().any(|v| !(-tol..=1.0 + tol).contains(v))
        {
            return Err("presynaptic step left the valid state space");
        }
        self.x = next;
        self.voltage_v = v_end;
        self.channels = channels;
        self.rng = rng;
        Ok(())
    }
}

fn add(x: &[f64; STATE], k: &[f64; STATE], h: f64) -> [f64; STATE] {
    let mut y = *x;
    for i in 0..STATE {
        y[i] += h * k[i];
    }
    y
}

fn open_count(p: &TerminalParameters, channels: &[u8], m: f64) -> f64 {
    if p.stochastic_seed.is_some() {
        channels.iter().filter(|c| **c == OPEN).count() as f64
    } else {
        p.cluster_channels * m * m
    }
}

fn sampled<'a>(p: &TerminalParameters, channels: &'a [u8]) -> Option<&'a [u8]> {
    p.stochastic_seed.map(|_| channels)
}

/// `sampled`: channel states of a stochastic cluster; None uses the mean field m^2.
fn sensor_calcium(
    p: &TerminalParameters,
    m: f64,
    sampled: Option<&[u8]>,
    ca_res: f64,
    v: f64,
) -> f64 {
    let i = ghk_single_channel_a(
        p.channel_permeability_m3_s,
        v,
        ca_res,
        p.ca_out_mol_m3,
        p.temperature_k,
    );
    let per_channel = (-i / (2.0 * FARADAY)).max(0.0);
    let lambda = nanodomain_space_constant_m(p.ca_diffusion_m2_s, &p.mobile_buffers, ca_res);
    if let Some(distances) = &p.cluster_distances_m {
        // Linear superposition of each channel's buffered point source.
        let kernel =
            |r: f64| (-r / lambda).exp() / (4.0 * std::f64::consts::PI * p.ca_diffusion_m2_s * r);
        let weighted: f64 = match sampled {
            Some(states) => distances
                .iter()
                .zip(states)
                .filter(|(_, s)| **s == OPEN)
                .map(|(r, _)| kernel(*r))
                .sum(),
            None => m * m * distances.iter().map(|r| kernel(*r)).sum::<f64>(),
        };
        return ca_res + per_channel * weighted;
    }
    let influx_mol_s = match sampled {
        Some(states) => per_channel * states.iter().filter(|c| **c == OPEN).count() as f64,
        None => per_channel * p.cluster_channels * m * m,
    };
    let r = p.coupling_distance_m;
    ca_res
        + influx_mol_s / (4.0 * std::f64::consts::PI * p.ca_diffusion_m2_s * r)
            * (-r / lambda).exp()
}

fn derivative(
    p: &TerminalParameters,
    x: &[f64; STATE],
    v: f64,
    fixed_open: Option<&[u8]>,
) -> [f64; STATE] {
    let mut d = [0.0; STATE];
    let (a, b) = calcium_gate_rates(v);
    let m = x[0];
    d[0] = a * (1.0 - m) - b * m;
    let ca = x[1];
    let i = ghk_single_channel_a(
        p.channel_permeability_m3_s,
        v,
        ca,
        p.ca_out_mol_m3,
        p.temperature_k,
    );
    let entry_mol_s = -i / (2.0 * FARADAY) * p.bouton_channels * m * m;
    let extrusion_mol_s = p.extrusion_s * (ca - p.ca_rest_mol_m3) * p.bouton_volume_m3;
    let ratio = 1.0
        + p.fixed_binding_ratio
        + p.mobile_buffers
            .iter()
            .map(|b| b.binding_ratio(ca))
            .sum::<f64>();
    d[1] = if p.clamp_residual {
        0.0
    } else {
        (entry_mol_s - extrusion_mol_s) / (p.bouton_volume_m3 * ratio)
    };
    let ca_s = sensor_calcium(p, m, fixed_open, ca, v);
    let s = p.sensor;
    let occ = &x[2..8];
    let mut release = 0.0;
    for k in 0..SENSOR_STATES {
        let up = if k < 5 {
            (5 - k) as f64 * s.kon_m3_mol_s * ca_s * occ[k]
        } else {
            0.0
        };
        let down = if k > 0 {
            k as f64 * s.koff_s * s.b.powi(k as i32 - 1) * occ[k]
        } else {
            0.0
        };
        let fuse = s.fusion_rate_s(k) * occ[k];
        d[2 + k] -= up + down + fuse;
        if k < 5 {
            d[3 + k] += up;
        }
        if k > 0 {
            d[1 + k] += down;
        }
        release += fuse;
    }
    let refill = x[8] / p.refill_s;
    d[2] += refill;
    d[8] = release - refill;
    d[9] = release;
    if p.clamp_residual {
        // The clamp is a control: entered and extruded amounts are not tracked.
        d[10] = 0.0;
        d[11] = 0.0;
    } else {
        d[10] = entry_mol_s;
        d[11] = extrusion_mol_s;
    }
    d
}
