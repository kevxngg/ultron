//! Voltage-gated channel kinetics measured in the calyx of Held terminal
//! (stage 1 of `docs/research/FIDELIDAD_SINAPTICA.md`).
//!
//! Markov schemes fitted by Yang et al. 2014 (Nat Commun 5:4564, PMC4503407)
//! to macroscopic currents of outside-out patches from mouse calyces at
//! P16-19 and room temperature (~22 deg C; the paper does not give the
//! temperature of each fit). Rates have the form k = a exp(b V):
//!
//! - Na+, five states, C1-C2-C3-O-I (Yang 2014, Supp. Fig. 6; same values in
//!   the code of Sierksma & Borst 2021, PLoS Comput Biol 17:e1009527,
//!   `prespikemodel3 init.ipf` l.31). Table 1 of Sierksma & Borst swaps the
//!   labels of the O->I and I->O rates; we use the physically consistent
//!   assignment of Yang and of that code (O->I grows with depolarisation).
//! - Kv3 (high threshold) and Kv1 (low threshold), six states
//!   C0-C1-C2-C3-C4-O (Yang 2014, Table 1).
//!
//! All schemes are loop-free chains, so the steady state at fixed voltage
//! follows from detailed balance. Units are SI: volts, seconds, 1/s.
use crate::constants::{FARADAY_C_MOL, GAS_CONSTANT_J_MOL_K};
use crate::presynaptic::calcium_gate_rates;

/// Temperature assigned to the Yang 2014 fits ("most experiments at room
/// temperature (~22 deg C)"). An assumption about the fit temperature, not a
/// stated value.
pub const YANG_2014_FIT_TEMPERATURE_K: f64 = 295.15;

/// k(V) = a exp(b V), with a in 1/s and b in 1/V.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Rate {
    pub a_per_s: f64,
    pub b_per_v: f64,
}

impl Rate {
    /// From the published units: a in 1/ms, b in 1/mV.
    pub const fn from_ms_mv(a_per_ms: f64, b_per_mv: f64) -> Self {
        Self {
            a_per_s: a_per_ms * 1e3,
            b_per_v: b_per_mv * 1e3,
        }
    }
    pub fn at(&self, voltage_v: f64) -> f64 {
        self.a_per_s * (self.b_per_v * voltage_v).exp()
    }
}

/// A loop-free chain of states with voltage-dependent forward and backward
/// rates between neighbours; the open state is `open_index`.
#[derive(Debug, Clone, PartialEq)]
pub struct ChainChannel {
    /// Forward rate from state i to i+1, multiplied by `forward_factor[i]`.
    pub forward: Vec<Rate>,
    pub forward_factor: Vec<f64>,
    /// Backward rate from state i+1 to i, multiplied by `backward_factor[i]`.
    pub backward: Vec<Rate>,
    pub backward_factor: Vec<f64>,
    pub open_index: usize,
    /// Multiplies every rate (temperature scaling); 1 at the fit temperature.
    pub rate_scale: f64,
}

impl ChainChannel {
    pub fn states(&self) -> usize {
        self.forward.len() + 1
    }

    /// Same scheme at `celsius`, all rates scaled by q10^((T - T_fit)/10).
    /// The Q10 is a hypothesis of the caller: Yang 2014 does not measure it.
    pub fn at_celsius(&self, celsius: f64, q10: f64) -> Self {
        let fit_c = YANG_2014_FIT_TEMPERATURE_K - 273.15;
        let mut c = self.clone();
        c.rate_scale = q10.powf((celsius - fit_c) / 10.0);
        c
    }

    pub fn rates(&self, voltage_v: f64) -> (Vec<f64>, Vec<f64>) {
        let f = self
            .forward
            .iter()
            .zip(&self.forward_factor)
            .map(|(r, k)| k * r.at(voltage_v) * self.rate_scale)
            .collect();
        let b = self
            .backward
            .iter()
            .zip(&self.backward_factor)
            .map(|(r, k)| k * r.at(voltage_v) * self.rate_scale)
            .collect();
        (f, b)
    }

    /// d(occupancy)/dt at fixed voltage.
    pub fn derivatives(&self, occupancy: &[f64], voltage_v: f64) -> Vec<f64> {
        let (f, b) = self.rates(voltage_v);
        let mut d = vec![0.0; occupancy.len()];
        for i in 0..f.len() {
            let flux = f[i] * occupancy[i] - b[i] * occupancy[i + 1];
            d[i] -= flux;
            d[i + 1] += flux;
        }
        d
    }

    /// Equilibrium occupancy at fixed voltage (detailed balance of a chain).
    pub fn steady_state(&self, voltage_v: f64) -> Vec<f64> {
        let (f, b) = self.rates(voltage_v);
        let mut w = vec![1.0; self.states()];
        for i in 0..f.len() {
            w[i + 1] = w[i] * f[i] / b[i];
        }
        let s: f64 = w.iter().sum();
        w.iter().map(|x| x / s).collect()
    }

    /// One classical RK4 step of the occupancy at constant voltage.
    pub fn step_rk4(&self, occupancy: &mut [f64], voltage_v: f64, dt_s: f64) {
        let n = occupancy.len();
        let k1 = self.derivatives(occupancy, voltage_v);
        let y2: Vec<f64> = (0..n).map(|i| occupancy[i] + 0.5 * dt_s * k1[i]).collect();
        let k2 = self.derivatives(&y2, voltage_v);
        let y3: Vec<f64> = (0..n).map(|i| occupancy[i] + 0.5 * dt_s * k2[i]).collect();
        let k3 = self.derivatives(&y3, voltage_v);
        let y4: Vec<f64> = (0..n).map(|i| occupancy[i] + dt_s * k3[i]).collect();
        let k4 = self.derivatives(&y4, voltage_v);
        for i in 0..n {
            occupancy[i] += dt_s / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
        }
    }

    pub fn open(&self, occupancy: &[f64]) -> f64 {
        occupancy[self.open_index]
    }
}

/// Na+ channel, C1 -(2a,b)- C2 -(a,2b)- C3 -(g,d)- O -(theta,eps)- I
/// (Yang 2014, Supp. Fig. 6a).
pub fn sodium_yang_2014() -> ChainChannel {
    let alpha = Rate::from_ms_mv(48.9, 1.0 / 128.4);
    let beta = Rate::from_ms_mv(1.46, -1.0 / 8.9);
    ChainChannel {
        forward: vec![
            alpha,
            alpha,
            Rate::from_ms_mv(392.8, 1.0 / 36.0),
            // O -> I (theta)
            Rate::from_ms_mv(7.8, 1.0 / 35.9),
        ],
        forward_factor: vec![2.0, 1.0, 1.0, 1.0],
        backward: vec![
            beta,
            beta,
            Rate::from_ms_mv(0.73, -1.0 / 15.5),
            // I -> O (epsilon)
            Rate::from_ms_mv(0.01, -1.0 / 18.0),
        ],
        backward_factor: vec![1.0, 2.0, 1.0, 1.0],
        open_index: 3,
        rate_scale: 1.0,
    }
}

fn potassium_chain(a: f64, b_mv: f64, c: f64, d_mv: f64, gamma: f64, delta: f64) -> ChainChannel {
    let alpha = Rate::from_ms_mv(a, 1.0 / b_mv);
    let beta = Rate::from_ms_mv(c, -1.0 / d_mv);
    ChainChannel {
        forward: vec![alpha, alpha, alpha, alpha, Rate::from_ms_mv(gamma, 0.0)],
        forward_factor: vec![4.0, 3.0, 2.0, 1.0, 1.0],
        backward: vec![beta, beta, beta, beta, Rate::from_ms_mv(delta, 0.0)],
        backward_factor: vec![1.0, 2.0, 3.0, 4.0, 1.0],
        open_index: 5,
        rate_scale: 1.0,
    }
}

/// Kv3 (high threshold), Yang 2014 Table 1: alpha = 1.097 exp(V/57.404),
/// beta = 0.794 exp(-V/79.264), gamma 33.750, delta 74.360 (1/ms, mV).
pub fn kv3_yang_2014() -> ChainChannel {
    potassium_chain(1.097, 57.404, 0.794, 79.264, 33.750, 74.360)
}

/// Kv1 (low threshold), Yang 2014 Table 1: alpha = 1.204 exp(V/37.574),
/// beta = 0.360 exp(-V/230), gamma 245.488, delta 132.566 (1/ms, mV).
pub fn kv1_yang_2014() -> ChainChannel {
    potassium_chain(1.204, 37.574, 0.360, 230.0, 245.488, 132.566)
}

impl ChainChannel {
    /// Allocation-free derivative for the terminal integrator.
    pub fn derivatives_into(&self, occupancy: &[f64], voltage_v: f64, out: &mut [f64]) {
        for o in out.iter_mut() {
            *o = 0.0;
        }
        for i in 0..self.forward.len() {
            let f = self.forward_factor[i] * self.forward[i].at(voltage_v) * self.rate_scale;
            let b = self.backward_factor[i] * self.backward[i].at(voltage_v) * self.rate_scale;
            let flux = f * occupancy[i] - b * occupancy[i + 1];
            out[i] -= flux;
            out[i + 1] += flux;
        }
    }
}

// ---------------------------------------------------------------------------
// Study J terminal (docs/science-superpowers/preregistrations/v0.28-calyx-spike.md)
// ---------------------------------------------------------------------------

/// Working temperature of study J: 22 deg C, the Yang 2014 fits; no Q10.
pub const STUDY_J_TEMPERATURE_K: f64 = 295.15;
/// Borst & Sakmann 1998, Fig. 8D (23-24 deg C, P8-10, 2 mM Ca): g_max, V_r.
pub const CA_GMAX_BORST_SAKMANN_1998_S: f64 = 48.9e-9;
pub const CA_REVERSAL_BORST_SAKMANN_1998_V: f64 = 0.0439;
/// Resting conductance 1/191 MOhm (Kim et al. 2010, P15-16, 22-24 deg C).
pub const RESTING_CONDUCTANCE_KIM_2010_S: f64 = 1.0 / 191e6;

/// GHK current (A, outward positive) of a monovalent cation with total
/// permeability `p_m3_s` and concentrations in mol/m3.
pub fn ghk_monovalent_a(p_m3_s: f64, voltage_v: f64, c_in: f64, c_out: f64, t_k: f64) -> f64 {
    let u = FARADAY_C_MOL * voltage_v / (GAS_CONSTANT_J_MOL_K * t_k);
    let scale = p_m3_s * FARADAY_C_MOL;
    if u.abs() < 1e-6 {
        // u (c_in - c_out e^-u) / (1 - e^-u) -> (c_in - c_out) + u (c_in + c_out) / 2
        scale * ((c_in - c_out) + 0.5 * u * (c_in + c_out))
    } else {
        scale * u * (c_in - c_out * (-u).exp()) / -(-u).exp_m1()
    }
}

/// Ion concentrations (mol/m3) and temperature of one recording condition.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct IonConditions {
    pub k_in: f64,
    pub k_out: f64,
    pub na_in: f64,
    pub na_out: f64,
    pub temperature_k: f64,
}

impl IonConditions {
    /// Taschenberger & von Gersdorff 2000 current-clamp recordings: pipette
    /// K-gluconate 75 + KCl 75, Na2-phosphocreatine 2; aCSF NaCl 125,
    /// NaHCO3 25, NaH2PO4 1.25, Na-pyruvate 2, KCl 2.5.
    pub fn taschenberger_2000_current_clamp() -> Self {
        Self {
            k_in: 150.0,
            k_out: 2.5,
            na_in: 4.0,
            na_out: 153.25,
            temperature_k: STUDY_J_TEMPERATURE_K,
        }
    }
}

/// One voltage-clamp calibration datum: a current of magnitude `target_a`
/// after a step from `hold_v` to `step_v`, read at `measure_s` (or at the
/// peak open probability within `measure_s` when `peak`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StepDatum {
    pub hold_v: f64,
    pub step_v: f64,
    pub measure_s: f64,
    pub peak: bool,
    pub target_a: f64,
    pub c_in: f64,
    pub c_out: f64,
    pub temperature_k: f64,
}

impl StepDatum {
    /// Nakamura & Takahashi 2007, Table 1 (P13-15, 25-27 deg C): +47 mV from
    /// -80 mV, read at 10 ms, pipette K+ 32.5 mM, bath 2.5 mM.
    pub fn nakamura_takahashi_2007(target_a: f64) -> Self {
        Self {
            hold_v: -0.080,
            step_v: 0.047,
            measure_s: 10e-3,
            peak: false,
            target_a,
            c_in: 32.5,
            c_out: 2.5,
            temperature_k: 299.15,
        }
    }
    /// Leao et al. 2005 (P10-14, 22-24 deg C): peak 12.2 nA at -30 mV from
    /// -100 mV, pipette Na+ 10 mM, bath 153.25 mM.
    pub fn leao_2005() -> Self {
        Self {
            hold_v: -0.100,
            step_v: -0.030,
            measure_s: 10e-3,
            peak: true,
            target_a: 12.2e-9,
            c_in: 10.0,
            c_out: 153.25,
            temperature_k: 296.15,
        }
    }

    /// Total permeability (m3/s) that reproduces the datum.
    pub fn permeability(&self, ch: &ChainChannel, dt_s: f64) -> f64 {
        let mut x = ch.steady_state(self.hold_v);
        let n = (self.measure_s / dt_s).round() as usize;
        let mut best = ch.open(&x);
        for _ in 0..n {
            ch.step_rk4(&mut x, self.step_v, dt_s);
            best = best.max(ch.open(&x));
        }
        let open = if self.peak { best } else { ch.open(&x) };
        let unit = ghk_monovalent_a(1.0, self.step_v, self.c_in, self.c_out, self.temperature_k);
        self.target_a / (open * unit.abs())
    }
}

/// Single-compartment calyx terminal of study J.
#[derive(Debug, Clone, PartialEq)]
pub struct CalyxTerminal {
    pub capacitance_f: f64,
    pub ions: IonConditions,
    pub na: ChainChannel,
    pub kv3: ChainChannel,
    pub kv1: ChainChannel,
    pub p_na_m3_s: f64,
    pub p_kv3_m3_s: f64,
    pub p_kv1_m3_s: f64,
    pub ca_gmax_s: f64,
    pub ca_reversal_v: f64,
    pub g_leak_s: f64,
    pub e_leak_v: f64,
    pub i_hold_a: f64,
    pub rest_v: f64,
    pub g_channels_rest_s: f64,
}

/// Layout of the state vector: V, Na (5), Kv3 (6), Kv1 (6), m.
pub const TERMINAL_STATES: usize = 19;

#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Currents {
    pub na: f64,
    pub kv3: f64,
    pub kv1: f64,
    pub ca: f64,
    pub leak: f64,
}

impl CalyxTerminal {
    /// Study J model: permeabilities from the preregistered voltage-clamp
    /// data, K+ permeabilities times `k_scale`, then leak from the resting
    /// conductance at `rest_v`.
    pub fn study_j(capacitance_f: f64, rest_v: f64, k_scale: f64) -> Self {
        let na = sodium_yang_2014();
        let kv3 = kv3_yang_2014();
        let kv1 = kv1_yang_2014();
        let p_kv3 = StepDatum::nakamura_takahashi_2007(13.6e-9).permeability(&kv3, 1e-7);
        let p_kv1 = StepDatum::nakamura_takahashi_2007(6.2e-9).permeability(&kv1, 1e-7);
        let p_na = StepDatum::leao_2005().permeability(&na, 1e-8);
        let mut t = Self {
            capacitance_f,
            ions: IonConditions::taschenberger_2000_current_clamp(),
            na,
            kv3,
            kv1,
            p_na_m3_s: p_na,
            p_kv3_m3_s: p_kv3 * k_scale,
            p_kv1_m3_s: p_kv1 * k_scale,
            ca_gmax_s: CA_GMAX_BORST_SAKMANN_1998_S,
            ca_reversal_v: CA_REVERSAL_BORST_SAKMANN_1998_V,
            g_leak_s: 0.0,
            e_leak_v: f64::NAN,
            i_hold_a: 0.0,
            rest_v,
            g_channels_rest_s: 0.0,
        };
        t.set_leak(RESTING_CONDUCTANCE_KIM_2010_S);
        t
    }

    fn ca_steady_m(v: f64) -> f64 {
        let (a, b) = calcium_gate_rates(v);
        a / (a + b)
    }

    /// Steady-state channel current (no leak) at fixed voltage.
    pub fn channel_current_steady_a(&self, v: f64) -> f64 {
        let s = &self.ions;
        let m = Self::ca_steady_m(v);
        let na = self.p_na_m3_s
            * self.na.open(&self.na.steady_state(v))
            * ghk_monovalent_a(1.0, v, s.na_in, s.na_out, s.temperature_k);
        let k = (self.p_kv3_m3_s * self.kv3.open(&self.kv3.steady_state(v))
            + self.p_kv1_m3_s * self.kv1.open(&self.kv1.steady_state(v)))
            * ghk_monovalent_a(1.0, v, s.k_in, s.k_out, s.temperature_k);
        na + k + self.ca_gmax_s * m * m * (v - self.ca_reversal_v)
    }

    /// Leak (or holding current) so that the total resting conductance at
    /// `rest_v` is `total_s` and `rest_v` is a fixed point.
    pub fn set_leak(&mut self, total_s: f64) {
        let v = self.rest_v;
        let h = 1e-4;
        self.g_channels_rest_s = (self.channel_current_steady_a(v + h)
            - self.channel_current_steady_a(v - h))
            / (2.0 * h);
        let i_rest = self.channel_current_steady_a(v);
        let g = total_s - self.g_channels_rest_s;
        if g > 0.0 {
            self.g_leak_s = g;
            self.e_leak_v = v + i_rest / g;
            self.i_hold_a = 0.0;
        } else {
            self.g_leak_s = 0.0;
            self.e_leak_v = f64::NAN;
            self.i_hold_a = i_rest;
        }
    }

    pub fn initial_state(&self) -> [f64; TERMINAL_STATES] {
        let mut y = [0.0; TERMINAL_STATES];
        let v = self.rest_v;
        y[0] = v;
        y[1..6].copy_from_slice(&self.na.steady_state(v));
        y[6..12].copy_from_slice(&self.kv3.steady_state(v));
        y[12..18].copy_from_slice(&self.kv1.steady_state(v));
        y[18] = Self::ca_steady_m(v);
        y
    }

    pub fn currents(&self, y: &[f64; TERMINAL_STATES]) -> Currents {
        let v = y[0];
        let s = &self.ions;
        let gk = ghk_monovalent_a(1.0, v, s.k_in, s.k_out, s.temperature_k);
        Currents {
            na: self.p_na_m3_s
                * y[4]
                * ghk_monovalent_a(1.0, v, s.na_in, s.na_out, s.temperature_k),
            kv3: self.p_kv3_m3_s * y[11] * gk,
            kv1: self.p_kv1_m3_s * y[17] * gk,
            ca: self.ca_gmax_s * y[18] * y[18] * (v - self.ca_reversal_v),
            leak: if self.g_leak_s > 0.0 {
                self.g_leak_s * (v - self.e_leak_v)
            } else {
                0.0
            },
        }
    }

    fn derivatives(&self, y: &[f64; TERMINAL_STATES], stim_a: f64) -> [f64; TERMINAL_STATES] {
        let mut d = [0.0; TERMINAL_STATES];
        let v = y[0];
        let c = self.currents(y);
        d[0] = (stim_a + self.i_hold_a - c.na - c.kv3 - c.kv1 - c.ca - c.leak) / self.capacitance_f;
        self.na.derivatives_into(&y[1..6], v, &mut d[1..6]);
        self.kv3.derivatives_into(&y[6..12], v, &mut d[6..12]);
        self.kv1.derivatives_into(&y[12..18], v, &mut d[12..18]);
        let (a, b) = calcium_gate_rates(v);
        d[18] = a * (1.0 - y[18]) - b * y[18];
        d
    }

    /// RK4 step with the stimulus held constant over the step.
    pub fn step(&self, y: &mut [f64; TERMINAL_STATES], stim_a: f64, dt_s: f64) {
        let add = |y: &[f64; TERMINAL_STATES], k: &[f64; TERMINAL_STATES], h: f64| {
            let mut o = *y;
            for i in 0..TERMINAL_STATES {
                o[i] += h * k[i];
            }
            o
        };
        let k1 = self.derivatives(y, stim_a);
        let k2 = self.derivatives(&add(y, &k1, 0.5 * dt_s), stim_a);
        let k3 = self.derivatives(&add(y, &k2, 0.5 * dt_s), stim_a);
        let k4 = self.derivatives(&add(y, &k3, dt_s), stim_a);
        for i in 0..TERMINAL_STATES {
            y[i] += dt_s / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
        }
    }

    /// Current-clamp run: square pulse of `stim_a` from `onset_s` lasting
    /// `width_s`, until `end_s`. Records voltage and currents at every step.
    pub fn run(
        &self,
        stim_a: f64,
        onset_s: f64,
        width_s: f64,
        end_s: f64,
        dt_s: f64,
    ) -> SpikeTrace {
        let n = (end_s / dt_s).round() as usize;
        let on = (onset_s / dt_s).round() as usize;
        let off = ((onset_s + width_s) / dt_s).round() as usize;
        let mut y = self.initial_state();
        let mut tr = SpikeTrace {
            dt_s,
            onset_index: on,
            v: Vec::with_capacity(n + 1),
            currents: Vec::with_capacity(n + 1),
            stim: Vec::with_capacity(n + 1),
        };
        for k in 0..=n {
            let s = if k >= on && k < off { stim_a } else { 0.0 };
            tr.v.push(y[0]);
            tr.currents.push(self.currents(&y));
            tr.stim.push(s);
            if k < n {
                self.step(&mut y, s, dt_s);
            }
        }
        tr
    }

    /// Smallest pulse amplitude (A) that takes V above 0 mV, by bisection on
    /// [0, 20 nA] to 1 pA; None if 20 nA does not.
    pub fn threshold_a(&self, onset_s: f64, width_s: f64, end_s: f64, dt_s: f64) -> Option<f64> {
        let fires = |i: f64| {
            self.run(i, onset_s, width_s, end_s, dt_s)
                .v
                .iter()
                .any(|&v| v > 0.0)
        };
        let (mut lo, mut hi) = (0.0, 20e-9);
        if !fires(hi) {
            return None;
        }
        while hi - lo > 1e-12 {
            let mid = 0.5 * (lo + hi);
            if fires(mid) {
                hi = mid;
            } else {
                lo = mid;
            }
        }
        Some(hi)
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct SpikeTrace {
    pub dt_s: f64,
    pub onset_index: usize,
    pub v: Vec<f64>,
    pub currents: Vec<Currents>,
    pub stim: Vec<f64>,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SpikeShape {
    pub v0_v: f64,
    pub vmax_v: f64,
    pub amplitude_v: f64,
    pub half_width_s: f64,
    pub dvdt_max_v_s: f64,
    pub ahp_min_v: f64,
    pub peak_index: usize,
}

/// Crossing time (linear interpolation) of `level` between samples i, i+1.
fn crossing(x: &[f64], i: usize, level: f64, dt: f64) -> f64 {
    let (a, b) = (x[i], x[i + 1]);
    (i as f64 + (level - a) / (b - a)) * dt
}

/// Width at half of the excursion of `x` from `base` around the extremum at
/// `peak` (positive or negative excursions).
pub fn width_at_half(x: &[f64], base: f64, peak: usize, dt: f64) -> Option<f64> {
    let half = base + 0.5 * (x[peak] - base);
    let beyond = |v: f64| (v - half) * (x[peak] - base) > 0.0;
    let mut i = peak;
    while i > 0 && beyond(x[i - 1]) {
        i -= 1;
    }
    if i == 0 {
        return None;
    }
    let t_up = crossing(x, i - 1, half, dt);
    let mut j = peak;
    while j + 1 < x.len() && beyond(x[j + 1]) {
        j += 1;
    }
    if j + 1 >= x.len() {
        return None;
    }
    Some(crossing(x, j, half, dt) - t_up)
}

pub fn spike_shape(tr: &SpikeTrace) -> Option<SpikeShape> {
    let v = &tr.v;
    let v0 = v[tr.onset_index];
    let (peak, &vmax) = v.iter().enumerate().max_by(|a, b| a.1.total_cmp(b.1))?;
    let half_width_s = width_at_half(v, v0, peak, tr.dt_s)?;
    let dvdt_max_v_s = v
        .windows(2)
        .map(|w| (w[1] - w[0]) / tr.dt_s)
        .fold(f64::NEG_INFINITY, f64::max);
    let end = (peak + (2e-3 / tr.dt_s).round() as usize).min(v.len() - 1);
    let ahp_min_v = v[peak..=end].iter().cloned().fold(f64::INFINITY, f64::min);
    Some(SpikeShape {
        v0_v: v0,
        vmax_v: vmax,
        amplitude_v: vmax - v0,
        half_width_s,
        dvdt_max_v_s,
        ahp_min_v,
        peak_index: peak,
    })
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CurrentPulse {
    pub peak_a: f64,
    pub fwhm_s: f64,
    pub charge_c: f64,
    pub peak_index: usize,
}

/// Peak (most negative), FWHM and |charge| of an inward current trace.
pub fn inward_pulse(i: &[f64], dt: f64) -> Option<CurrentPulse> {
    let (peak, &peak_a) = i.iter().enumerate().min_by(|a, b| a.1.total_cmp(b.1))?;
    if peak_a >= 0.0 {
        return None;
    }
    Some(CurrentPulse {
        peak_a,
        fwhm_s: width_at_half(i, 0.0, peak, dt)?,
        charge_c: i.iter().map(|x| x.abs()).sum::<f64>() * dt,
        peak_index: peak,
    })
}

/// Shape of the imposed Borst & Sakmann 1998 template.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum TemplateShape {
    HalfCosine,
    Linear,
}

/// Presynaptic AP template defined by measured summary statistics; the
/// exact waveform is not published, so the shape is an assumption.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ApTemplate {
    pub rest_v: f64,
    pub amplitude_v: f64,
    pub half_width_s: f64,
    pub max_rise_v_s: f64,
}

impl ApTemplate {
    /// Borst & Sakmann 1998 voltage-clamp command (rat P8-10, 23-24 deg C):
    /// 116 mV from -80 mV, half-width 0.49 ms, maximal rise 654 V/s.
    pub fn borst_sakmann_1998() -> Self {
        Self {
            rest_v: -0.080,
            amplitude_v: 0.116,
            half_width_s: 0.49e-3,
            max_rise_v_s: 654.0,
        }
    }
    /// Taschenberger & von Gersdorff 2000 (rat P12-14, 21-23 deg C): 126 mV
    /// from -80 mV, half-width 191 us, maximal rise 1108 V/s.
    pub fn taschenberger_2000_p12_14() -> Self {
        Self {
            rest_v: -0.080,
            amplitude_v: 0.126,
            half_width_s: 191e-6,
            max_rise_v_s: 1108.0,
        }
    }

    pub fn rise_s(&self, shape: TemplateShape) -> f64 {
        match shape {
            TemplateShape::HalfCosine => {
                std::f64::consts::PI * self.amplitude_v / (2.0 * self.max_rise_v_s)
            }
            TemplateShape::Linear => self.amplitude_v / self.max_rise_v_s,
        }
    }

    /// Voltage at `t` for an AP starting at `t0`: rise to the peak, then a
    /// fall whose duration gives the half-width (half-points at mid-rise and
    /// mid-fall for both shapes).
    pub fn voltage(&self, shape: TemplateShape, t: f64, t0: f64) -> f64 {
        let rise = self.rise_s(shape);
        let fall = 2.0 * self.half_width_s - rise;
        let s = t - t0;
        let frac = if s <= 0.0 || s >= rise + fall {
            0.0
        } else if s < rise {
            s / rise
        } else {
            1.0 - (s - rise) / fall
        };
        match shape {
            TemplateShape::HalfCosine => {
                self.rest_v + self.amplitude_v * 0.5 * (1.0 - (std::f64::consts::PI * frac).cos())
            }
            TemplateShape::Linear => self.rest_v + self.amplitude_v * frac,
        }
    }
}

/// Borst & Sakmann 1998 AP template (study J), starting at `t0`.
pub fn template_voltage(shape: TemplateShape, t: f64, t0: f64) -> f64 {
    ApTemplate::borst_sakmann_1998().voltage(shape, t, t0)
}

/// Ca2+ current (A) during the imposed template (onset 1 ms, 4 ms total),
/// m2 gate starting at its steady state at -80 mV.
pub fn imposed_calcium_current(shape: TemplateShape, dt_s: f64) -> Vec<f64> {
    let t0 = 1e-3;
    let n = ((t0 + 3e-3) / dt_s).round() as usize;
    let g = |m: f64, t: f64| {
        let (a, b) = calcium_gate_rates(template_voltage(shape, t, t0));
        a * (1.0 - m) - b * m
    };
    let (a, b) = calcium_gate_rates(-0.080);
    let mut m = a / (a + b);
    let mut out = Vec::with_capacity(n + 1);
    for k in 0..=n {
        let t = k as f64 * dt_s;
        let v = template_voltage(shape, t, t0);
        out.push(CA_GMAX_BORST_SAKMANN_1998_S * m * m * (v - CA_REVERSAL_BORST_SAKMANN_1998_V));
        let k1 = g(m, t);
        let k2 = g(m + 0.5 * dt_s * k1, t + 0.5 * dt_s);
        let k3 = g(m + 0.5 * dt_s * k2, t + 0.5 * dt_s);
        let k4 = g(m + dt_s * k3, t + dt_s);
        m += dt_s / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
    }
    out
}
