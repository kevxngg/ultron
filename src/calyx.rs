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
