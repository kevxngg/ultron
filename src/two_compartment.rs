//! Study K (docs/science-superpowers/preregistrations/v0.28-two-compartment-spike.md):
//! calyx of Held terminal with two compartments, a heminode H (transient Na+
//! of Yang 2014, persistent Na+, Kv1) and the calyx C (Kv3, Ca2+), joined by
//! an axial resistance. K+ activation curves are the rat P13-15 whole-cell
//! measurements of Nakamura & Takahashi 2007; the voltage dependence of the
//! time constants is borrowed from Wang et al. 1998 (ModelDB 3454), shifted
//! and scaled to the measured 10-90 % rise times. Densities come from
//! simulating the voltage-clamp protocols themselves (ideal clamp of C,
//! heminode free, P/N-like subtraction of the passive response). Nothing is
//! fitted to the action-potential shape.
use crate::calyx::{
    ghk_monovalent_a, kv1_yang_2014, sodium_yang_2014, spike_shape, ChainChannel, IonConditions,
    SpikeShape, SpikeTrace, StepDatum, CA_GMAX_BORST_SAKMANN_1998_S,
    CA_REVERSAL_BORST_SAKMANN_1998_V, RESTING_CONDUCTANCE_KIM_2010_S,
};
use crate::constants::{FARADAY_C_MOL, GAS_CONSTANT_J_MOL_K};
use crate::presynaptic::calcium_gate_rates;

/// Diameter of the unmyelinated heminode axon, 2.16 um (EM, rat P14; Leao et
/// al. 2005).
pub const HEMINODE_DIAMETER_LEAO_2005_M: f64 = 2.16e-6;
/// Specific membrane capacitance, 1 uF/cm2 (hypothesis).
pub const SPECIFIC_CAPACITANCE_F_M2: f64 = 0.01;
/// Whole-terminal capacitance, rat P13-15 (Nakamura & Takahashi 2007).
pub const TERMINAL_CAPACITANCE_F: f64 = 16.7e-12;
/// Temperature of the K+ kinetic data (25-27 deg C) and working temperature.
pub const K_DATA_CELSIUS: f64 = 26.0;
pub const WORKING_CELSIUS: f64 = 22.0;
/// Persistent Na+ (Huang & Trussell 2008, rat P7-11; deactivation tau of
/// Kim et al. 2010, P16, 22-24 deg C).
pub const INAP_GMAX_HUANG_TRUSSELL_2008_S: f64 = 4.13e-9;
pub const INAP_VHALF_V: f64 = -0.0509;
pub const INAP_SLOPE_V: f64 = 0.0098;
pub const INAP_TAU_KIM_2010_S: f64 = 0.27e-3;
/// Peak whole-cell Na+ currents: Leao et al. 2005 (P10-14) and Berret et al.
/// 2016 (P13-17).
pub const INA_LEAO_2005_A: f64 = 12.2e-9;
pub const INA_BERRET_2016_A: f64 = 4.2e-9;

/// Rate a * exp(b * V) in ms^-1 with V in mV (Wang et al. 1998 convention).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ExpRate {
    pub a_per_ms: f64,
    pub b_per_mv: f64,
}

impl ExpRate {
    pub const fn new(a_per_ms: f64, b_per_mv: f64) -> Self {
        Self { a_per_ms, b_per_mv }
    }
    fn at_mv(&self, v_mv: f64) -> f64 {
        self.a_per_ms * (self.b_per_mv * v_mv).exp()
    }
}

/// Wang 1998 HT (Kv3) activation rates, ht.mod.
pub const WANG_HT_ALPHA: ExpRate = ExpRate::new(0.2719, 0.04);
pub const WANG_HT_BETA: ExpRate = ExpRate::new(0.1974, 0.0);
/// Wang 1998 LT (Kv1) activation rates, lt.mod.
pub const WANG_LT_ALPHA: ExpRate = ExpRate::new(1.2, 0.03512);
pub const WANG_LT_BETA: ExpRate = ExpRate::new(0.2248, -0.0319);

/// First-order K+ gate x with x_inf = Boltzmann^exponent and conductance
/// proportional to x^power. tau(V) = kappa * temp_factor * tau_W(V - delta).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct KGate {
    pub vhalf_v: f64,
    pub slope_v: f64,
    pub inf_exponent: f64,
    pub power: i32,
    pub alpha: ExpRate,
    pub beta: ExpRate,
    pub delta_v: f64,
    pub kappa: f64,
    pub temp_factor: f64,
}

impl KGate {
    /// Voltage (V) where the Wang rates are equal (tau_W shape midpoint).
    pub fn wang_half_v(alpha: ExpRate, beta: ExpRate) -> f64 {
        1e-3 * (beta.a_per_ms / alpha.a_per_ms).ln() / (alpha.b_per_mv - beta.b_per_mv)
    }

    /// Voltage (V) where x_inf = 0.5.
    pub fn inf_half_v(vhalf_v: f64, slope_v: f64, inf_exponent: f64) -> f64 {
        vhalf_v - slope_v * (2f64.powf(1.0 / inf_exponent) - 1.0).ln()
    }

    /// Gate at the data temperature (temp_factor 1) whose 10-90 % rise of
    /// x^power after a step from `v_from` to `v_to` is `rise_s`.
    #[allow(clippy::too_many_arguments)]
    pub fn calibrated(
        vhalf_v: f64,
        slope_v: f64,
        inf_exponent: f64,
        power: i32,
        alpha: ExpRate,
        beta: ExpRate,
        rise_s: f64,
        v_from: f64,
        v_to: f64,
    ) -> Self {
        let mut g = Self {
            vhalf_v,
            slope_v,
            inf_exponent,
            power,
            alpha,
            beta,
            delta_v: Self::inf_half_v(vhalf_v, slope_v, inf_exponent)
                - Self::wang_half_v(alpha, beta),
            kappa: 1.0,
            temp_factor: 1.0,
        };
        // The rise is proportional to tau(v_to), hence to kappa: the
        // bisection of the registration has this exact solution.
        g.kappa = rise_s / g.rise_10_90_s(v_from, v_to);
        g
    }

    /// Rat P13-15 Kv3 (Nakamura & Takahashi 2007): G(V) V1/2 -2.9 mV,
    /// k 7.8 mV as n_inf^3; rise 0.5 ms at +40 mV from -80 mV (26 deg C).
    pub fn kv3_nakamura_2007() -> Self {
        Self::calibrated(
            -0.0029,
            0.0078,
            1.0 / 3.0,
            3,
            WANG_HT_ALPHA,
            WANG_HT_BETA,
            0.5e-3,
            -0.080,
            0.040,
        )
    }

    /// Rat P13-15 Kv1 (Nakamura & Takahashi 2007): V1/2 -20.1 mV, k 12.8 mV;
    /// rise 2.0 ms at 0 mV from -80 mV (26 deg C).
    pub fn kv1_nakamura_2007() -> Self {
        Self::calibrated(
            -0.0201,
            0.0128,
            1.0,
            1,
            WANG_LT_ALPHA,
            WANG_LT_BETA,
            2.0e-3,
            -0.080,
            0.0,
        )
    }

    /// Ishikawa et al. 2003 Kv1: V1/2 -42 mV, k 2.3 mV (junction potential
    /// not corrected); rise 1.2 ms at +20 mV (taken at 26 deg C).
    pub fn kv1_ishikawa_2003() -> Self {
        Self::calibrated(
            -0.042,
            0.0023,
            1.0,
            1,
            WANG_LT_ALPHA,
            WANG_LT_BETA,
            1.2e-3,
            -0.080,
            0.020,
        )
    }

    /// Same gate with tau scaled from 26 deg C to `celsius` with `q10`.
    pub fn at_celsius(&self, celsius: f64, q10: f64) -> Self {
        Self {
            temp_factor: q10.powf((K_DATA_CELSIUS - celsius) / 10.0),
            ..*self
        }
    }

    pub fn inf(&self, v: f64) -> f64 {
        let b = 1.0 / (1.0 + (-(v - self.vhalf_v) / self.slope_v).exp());
        b.powf(self.inf_exponent)
    }

    /// tau_W(V - delta) in s, before kappa and temperature.
    pub fn tau_shape_s(&self, v: f64) -> f64 {
        let u = 1e3 * (v - self.delta_v);
        1e-3 / (self.alpha.at_mv(u) + self.beta.at_mv(u))
    }

    pub fn tau_s(&self, v: f64) -> f64 {
        self.kappa * self.temp_factor * self.tau_shape_s(v)
    }

    pub fn open(&self, x: f64) -> f64 {
        x.powi(self.power)
    }

    /// Exact 10-90 % rise of x^power after a step from steady state.
    pub fn rise_10_90_s(&self, v_from: f64, v_to: f64) -> f64 {
        let (x0, x1) = (self.inf(v_from), self.inf(v_to));
        let p = self.power as f64;
        let (y0, y1) = (x0.powf(p), x1.powf(p));
        let t = |f: f64| {
            let x = (y0 + f * (y1 - y0)).powf(1.0 / p);
            -((x - x1) / (x0 - x1)).ln()
        };
        self.tau_s(v_to) * (t(0.9) - t(0.1))
    }
}

/// Configuration of study K.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct KConfig {
    pub length_m: f64,
    pub ra_ohm_m: f64,
    pub q10: f64,
    pub kv1_ishikawa: bool,
    pub ina_target_a: f64,
    pub inap_s: f64,
}

impl KConfig {
    /// L 20 um, Ra 100 Ohm cm, Q10 3, Kv1 of Nakamura, INa 12.2 nA, INaP on.
    pub fn central() -> Self {
        Self {
            length_m: 20e-6,
            ra_ohm_m: 1.0,
            q10: 3.0,
            kv1_ishikawa: false,
            ina_target_a: INA_LEAO_2005_A,
            inap_s: INAP_GMAX_HUANG_TRUSSELL_2008_S,
        }
    }
}

/// State: V_H, V_C, Na (5), p (INaP), w (Kv1), n (Kv3), m (Ca).
pub const TWO_STATES: usize = 11;

/// Two-compartment terminal of study K.
#[derive(Debug, Clone, PartialEq)]
pub struct TwoCompartment {
    pub config: KConfig,
    pub c_h_f: f64,
    pub c_c_f: f64,
    pub r_ax_ohm: f64,
    pub ions: IonConditions,
    pub na: ChainChannel,
    pub kv3: KGate,
    pub kv1: KGate,
    pub p_na_m3_s: f64,
    pub p_kv3_m3_s: f64,
    pub p_kv1_m3_s: f64,
    pub inap_s: f64,
    pub ca_gmax_s: f64,
    pub ca_reversal_v: f64,
    pub g_l_s_per_f: f64,
    pub e_leak_h_v: f64,
    pub e_leak_c_v: f64,
    pub i_hold_h_a: f64,
    pub i_hold_c_a: f64,
    pub rest_v: f64,
    /// False when a clamp calibration cannot reach its datum.
    pub reachable: bool,
    pub leak_incoherent: bool,
}

/// Currents of one state (A, outward positive), axial from H to C.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct TwoCurrents {
    pub na: f64,
    pub nap: f64,
    pub kv1: f64,
    pub kv3: f64,
    pub ca: f64,
    pub leak_h: f64,
    pub leak_c: f64,
    pub axial: f64,
}

fn nernst_v(c_in: f64, c_out: f64, t_k: f64) -> f64 {
    GAS_CONSTANT_J_MOL_K * t_k / FARADAY_C_MOL * (c_out / c_in).ln()
}

fn ca_m_inf(v: f64) -> f64 {
    let (a, b) = calcium_gate_rates(v);
    a / (a + b)
}

fn inap_inf(v: f64) -> f64 {
    1.0 / (1.0 + (-(v - INAP_VHALF_V) / INAP_SLOPE_V).exp())
}

/// Recorded trace of one current-clamp run.
#[derive(Debug, Clone, PartialEq)]
pub struct TwoTrace {
    pub dt_s: f64,
    pub onset_index: usize,
    pub v_h: Vec<f64>,
    pub v_c: Vec<f64>,
    pub i_ca: Vec<f64>,
}

impl TwoTrace {
    pub fn calyx_shape(&self) -> Option<SpikeShape> {
        spike_shape(&SpikeTrace {
            dt_s: self.dt_s,
            onset_index: self.onset_index,
            v: self.v_c.clone(),
            currents: Vec::new(),
            stim: Vec::new(),
        })
    }
}

impl TwoCompartment {
    /// Geometry and kinetics of `config`, before any calibration.
    pub fn geometry(config: KConfig) -> Self {
        let d = HEMINODE_DIAMETER_LEAO_2005_M;
        let c_h = SPECIFIC_CAPACITANCE_F_M2 * std::f64::consts::PI * d * config.length_m;
        let kv1 = if config.kv1_ishikawa {
            KGate::kv1_ishikawa_2003()
        } else {
            KGate::kv1_nakamura_2007()
        };
        Self {
            config,
            c_h_f: c_h,
            c_c_f: TERMINAL_CAPACITANCE_F - c_h,
            r_ax_ohm: 4.0 * config.ra_ohm_m * (0.5 * config.length_m)
                / (std::f64::consts::PI * d * d),
            ions: IonConditions::taschenberger_2000_current_clamp(),
            na: sodium_yang_2014(),
            kv3: KGate::kv3_nakamura_2007().at_celsius(WORKING_CELSIUS, config.q10),
            kv1: kv1.at_celsius(WORKING_CELSIUS, config.q10),
            p_na_m3_s: 0.0,
            p_kv3_m3_s: 0.0,
            p_kv1_m3_s: 0.0,
            inap_s: config.inap_s,
            ca_gmax_s: CA_GMAX_BORST_SAKMANN_1998_S,
            ca_reversal_v: CA_REVERSAL_BORST_SAKMANN_1998_V,
            g_l_s_per_f: 0.0,
            e_leak_h_v: f64::NAN,
            e_leak_c_v: f64::NAN,
            i_hold_h_a: 0.0,
            i_hold_c_a: 0.0,
            rest_v: -0.080,
            reachable: true,
            leak_incoherent: false,
        }
    }

    /// Full study K model: clamp calibrations, then leak. `dt_s` is the step
    /// of every integration.
    pub fn build(config: KConfig, dt_s: f64) -> Self {
        let mut t = Self::geometry(config);
        t.p_kv3_m3_s = t.calibrate_kv3();
        match t.calibrate_kv1(dt_s) {
            Some(p) => t.p_kv1_m3_s = p,
            None => t.reachable = false,
        }
        match t.calibrate_na(dt_s) {
            Some(p) => t.p_na_m3_s = p,
            None => t.reachable = false,
        }
        if t.reachable {
            t.set_leak(RESTING_CONDUCTANCE_KIM_2010_S);
        }
        t
    }

    fn e_na(&self) -> f64 {
        nernst_v(self.ions.na_in, self.ions.na_out, self.ions.temperature_k)
    }

    pub fn currents(&self, y: &[f64; TWO_STATES]) -> TwoCurrents {
        let (vh, vc) = (y[0], y[1]);
        let s = &self.ions;
        TwoCurrents {
            na: self.p_na_m3_s
                * self.na.open(&y[2..7])
                * ghk_monovalent_a(1.0, vh, s.na_in, s.na_out, s.temperature_k),
            nap: self.inap_s * y[7] * (vh - self.e_na()),
            kv1: self.p_kv1_m3_s
                * self.kv1.open(y[8])
                * ghk_monovalent_a(1.0, vh, s.k_in, s.k_out, s.temperature_k),
            kv3: self.p_kv3_m3_s
                * self.kv3.open(y[9])
                * ghk_monovalent_a(1.0, vc, s.k_in, s.k_out, s.temperature_k),
            ca: self.ca_gmax_s * y[10] * y[10] * (vc - self.ca_reversal_v),
            leak_h: if self.g_l_s_per_f > 0.0 {
                self.g_l_s_per_f * self.c_h_f * (vh - self.e_leak_h_v)
            } else {
                0.0
            },
            leak_c: if self.g_l_s_per_f > 0.0 {
                self.g_l_s_per_f * self.c_c_f * (vc - self.e_leak_c_v)
            } else {
                0.0
            },
            axial: (vh - vc) / self.r_ax_ohm,
        }
    }

    fn derivatives(&self, y: &[f64; TWO_STATES], stim_a: f64, clamp: bool) -> [f64; TWO_STATES] {
        let mut d = [0.0; TWO_STATES];
        let (vh, vc) = (y[0], y[1]);
        let c = self.currents(y);
        d[0] = (stim_a + self.i_hold_h_a - c.na - c.nap - c.kv1 - c.leak_h - c.axial) / self.c_h_f;
        d[1] = if clamp {
            0.0
        } else {
            (self.i_hold_c_a + c.axial - c.kv3 - c.ca - c.leak_c) / self.c_c_f
        };
        self.na.derivatives_into(&y[2..7], vh, &mut d[2..7]);
        d[7] = (inap_inf(vh) - y[7]) / INAP_TAU_KIM_2010_S;
        d[8] = (self.kv1.inf(vh) - y[8]) / self.kv1.tau_s(vh);
        d[9] = (self.kv3.inf(vc) - y[9]) / self.kv3.tau_s(vc);
        let (a, b) = calcium_gate_rates(vc);
        d[10] = a * (1.0 - y[10]) - b * y[10];
        d
    }

    fn step(&self, y: &mut [f64; TWO_STATES], stim_a: f64, dt_s: f64, clamp: bool) {
        let add = |y: &[f64; TWO_STATES], k: &[f64; TWO_STATES], h: f64| {
            let mut o = *y;
            for i in 0..TWO_STATES {
                o[i] += h * k[i];
            }
            o
        };
        let k1 = self.derivatives(y, stim_a, clamp);
        let k2 = self.derivatives(&add(y, &k1, 0.5 * dt_s), stim_a, clamp);
        let k3 = self.derivatives(&add(y, &k2, 0.5 * dt_s), stim_a, clamp);
        let k4 = self.derivatives(&add(y, &k3, dt_s), stim_a, clamp);
        for i in 0..TWO_STATES {
            y[i] += dt_s / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
        }
    }

    /// Steady-state ionic current of H (without axial) at fixed V_H.
    fn ion_h_steady_a(&self, v: f64) -> f64 {
        let s = &self.ions;
        let leak = if self.g_l_s_per_f > 0.0 {
            self.g_l_s_per_f * self.c_h_f * (v - self.e_leak_h_v)
        } else {
            0.0
        };
        self.p_na_m3_s
            * self.na.open(&self.na.steady_state(v))
            * ghk_monovalent_a(1.0, v, s.na_in, s.na_out, s.temperature_k)
            + self.inap_s * inap_inf(v) * (v - self.e_na())
            + self.p_kv1_m3_s
                * self.kv1.open(self.kv1.inf(v))
                * ghk_monovalent_a(1.0, v, s.k_in, s.k_out, s.temperature_k)
            + leak
            - self.i_hold_h_a
    }

    fn ion_c_steady_a(&self, v: f64) -> f64 {
        let s = &self.ions;
        let leak = if self.g_l_s_per_f > 0.0 {
            self.g_l_s_per_f * self.c_c_f * (v - self.e_leak_c_v)
        } else {
            0.0
        };
        let m = ca_m_inf(v);
        self.p_kv3_m3_s
            * self.kv3.open(self.kv3.inf(v))
            * ghk_monovalent_a(1.0, v, s.k_in, s.k_out, s.temperature_k)
            + self.ca_gmax_s * m * m * (v - self.ca_reversal_v)
            + leak
            - self.i_hold_c_a
    }

    /// Steady V_H with C held at `vc` (bisection on +-50 mV, to 1e-12 V).
    fn steady_vh(&self, vc: f64) -> f64 {
        let f = |vh: f64| self.ion_h_steady_a(vh) + (vh - vc) / self.r_ax_ohm;
        let (mut lo, mut hi) = (vc - 0.05, vc + 0.05);
        let flo = f(lo);
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if (f(mid) > 0.0) == (flo > 0.0) {
                lo = mid;
            } else {
                hi = mid;
            }
            if hi - lo < 1e-12 {
                break;
            }
        }
        0.5 * (lo + hi)
    }

    /// Steady state with V_H = `vh` and V_C = `vc`.
    pub fn state_at(&self, vh: f64, vc: f64) -> [f64; TWO_STATES] {
        let mut y = [0.0; TWO_STATES];
        y[0] = vh;
        y[1] = vc;
        y[2..7].copy_from_slice(&self.na.steady_state(vh));
        y[7] = inap_inf(vh);
        y[8] = self.kv1.inf(vh);
        y[9] = self.kv3.inf(vc);
        y[10] = ca_m_inf(vc);
        y
    }

    /// Ideal clamp of C: steady state at `hold_v`, then step to `step_v`.
    /// Returns the axial current H -> C at every step (n + 1 samples).
    fn clamp_axial(&self, hold_v: f64, step_v: f64, duration_s: f64, dt_s: f64) -> Vec<f64> {
        let mut y = self.state_at(self.steady_vh(hold_v), hold_v);
        y[1] = step_v;
        let n = (duration_s / dt_s).round() as usize;
        let mut out = Vec::with_capacity(n + 1);
        for k in 0..=n {
            out.push((y[0] - y[1]) / self.r_ax_ohm);
            if k < n {
                self.step(&mut y, 0.0, dt_s, true);
            }
        }
        out
    }

    /// Voltage-clamp recording at C through a residual series resistance
    /// (study N, docs/science-superpowers/preregistrations/v0.28-series-resistance.md).
    /// Steady state at the holding command, then a step to `step_v`.
    /// Returns the injected (amplifier) current, outward ionic current
    /// positive, at every step (n + 1 samples). `rs_ohm` = 0 is the ideal
    /// clamp of study K (V_C fixed). With `filter_tau_s` the record is the
    /// output of a first-order low-pass integrated with the same RK4.
    pub fn clamp_record(
        &self,
        hold_v: f64,
        step_v: f64,
        duration_s: f64,
        dt_s: f64,
        rs_ohm: f64,
        filter_tau_s: Option<f64>,
    ) -> Vec<f64> {
        self.clamp_record_with_initial_refinement(
            hold_v,
            step_v,
            duration_s,
            dt_s,
            rs_ohm,
            filter_tau_s,
            (0.0, 1),
        )
    }

    /// Clamp recording with smaller steps during the initial transient.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn clamp_record_with_initial_refinement(
        &self,
        hold_v: f64,
        step_v: f64,
        duration_s: f64,
        dt_s: f64,
        rs_ohm: f64,
        filter_tau_s: Option<f64>,
        (initial_s, subdivisions): (f64, usize),
    ) -> Vec<f64> {
        let ideal = rs_ohm == 0.0;
        let vc0 = if ideal {
            hold_v
        } else {
            // (hold - V_C)/Rs equals the net steady current leaving C.
            let g = |vc: f64| {
                (hold_v - vc) / rs_ohm
                    - (self.ion_c_steady_a(vc) - (self.steady_vh(vc) - vc) / self.r_ax_ohm)
            };
            let (mut lo, mut hi) = (hold_v - 0.05, hold_v + 0.05);
            let glo = g(lo);
            for _ in 0..200 {
                let mid = 0.5 * (lo + hi);
                if (g(mid) > 0.0) == (glo > 0.0) {
                    lo = mid;
                } else {
                    hi = mid;
                }
                if hi - lo < 1e-13 {
                    break;
                }
            }
            0.5 * (lo + hi)
        };
        let mut y = self.state_at(self.steady_vh(vc0), vc0);
        let injected = |y: &[f64; TWO_STATES], cmd: f64| -> f64 {
            if ideal {
                let c = self.currents(y);
                c.kv3 + c.ca + c.leak_c - self.i_hold_c_a - c.axial
            } else {
                (cmd - y[1]) / rs_ohm
            }
        };
        let mut f = injected(&y, hold_v);
        if ideal {
            y[1] = step_v;
        }
        let deriv = |y: &[f64; TWO_STATES], f: f64| -> ([f64; TWO_STATES], f64) {
            let mut d = self.derivatives(y, 0.0, true);
            let ip = injected(y, step_v);
            if !ideal {
                let c = self.currents(y);
                d[1] = (ip + self.i_hold_c_a + c.axial - c.kv3 - c.ca - c.leak_c) / self.c_c_f;
            }
            let df = filter_tau_s.map_or(0.0, |tau| (ip - f) / tau);
            (d, df)
        };
        let add = |y: &[f64; TWO_STATES], k: &[f64; TWO_STATES], h: f64| {
            let mut o = *y;
            for i in 0..TWO_STATES {
                o[i] += h * k[i];
            }
            o
        };
        let refined = (initial_s.min(duration_s) / dt_s).round() as usize;
        let regular = (duration_s / dt_s).round() as usize - refined;
        let fine_steps = refined * subdivisions;
        let n = fine_steps + regular;
        let mut out = Vec::with_capacity(n + 1);
        for k in 0..=n {
            out.push(if filter_tau_s.is_some() {
                f
            } else {
                injected(&y, step_v)
            });
            if k == n {
                break;
            }
            let h = if k < fine_steps {
                dt_s / subdivisions as f64
            } else {
                dt_s
            };
            let (k1, f1) = deriv(&y, f);
            let (k2, f2) = deriv(&add(&y, &k1, 0.5 * h), f + 0.5 * h * f1);
            let (k3, f3) = deriv(&add(&y, &k2, 0.5 * h), f + 0.5 * h * f2);
            let (k4, f4) = deriv(&add(&y, &k3, h), f + h * f3);
            for i in 0..TWO_STATES {
                y[i] += h / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
            }
            f += h / 6.0 * (f1 + 2.0 * f2 + 2.0 * f3 + f4);
        }
        out
    }

    /// Copy for a clamp calibration: no leak, no holding current, every
    /// listed density zero, K+ kinetics at 26 deg C.
    pub fn calibration_copy(&self, ions: IonConditions) -> Self {
        let mut c = self.clone();
        c.ions = ions;
        c.g_l_s_per_f = 0.0;
        c.i_hold_h_a = 0.0;
        c.i_hold_c_a = 0.0;
        c.kv1.temp_factor = 1.0;
        c.kv3.temp_factor = 1.0;
        c
    }

    pub fn k_clamp_ions() -> IonConditions {
        let d = StepDatum::nakamura_takahashi_2007(0.0);
        IonConditions {
            k_in: d.c_in,
            k_out: d.c_out,
            na_in: 4.0,
            na_out: 153.25,
            temperature_k: d.temperature_k,
        }
    }

    /// P_Kv3 from 13.6 nA at 10 ms, +47 mV from -80 mV; Kv3 sits in the
    /// clamped compartment, so the gate follows the exact first-order solution.
    pub fn calibrate_kv3(&self) -> f64 {
        let d = StepDatum::nakamura_takahashi_2007(13.6e-9);
        let g = KGate {
            temp_factor: 1.0,
            ..self.kv3
        };
        let (x0, x1) = (g.inf(d.hold_v), g.inf(d.step_v));
        let x = x1 + (x0 - x1) * (-d.measure_s / g.tau_s(d.step_v)).exp();
        let unit = ghk_monovalent_a(1.0, d.step_v, d.c_in, d.c_out, d.temperature_k);
        d.target_a / (g.open(x) * unit.abs())
    }

    /// Kv1-attributable clamp current (A, outward positive) at 10 ms for
    /// permeability `p`, minus the passive response.
    fn kv1_axial_end_a(&self, p: f64, dt_s: f64) -> f64 {
        let d = StepDatum::nakamura_takahashi_2007(6.2e-9);
        let mut c = self.calibration_copy(Self::k_clamp_ions());
        c.p_na_m3_s = 0.0;
        c.inap_s = 0.0;
        c.p_kv1_m3_s = p;
        *c.clamp_axial(d.hold_v, d.step_v, d.measure_s, dt_s)
            .last()
            .unwrap()
    }

    /// Kv1-attributable clamp current (A, outward positive) at 10 ms for
    /// permeability `p`, minus the passive response.
    pub fn kv1_clamp_current_a(&self, p: f64, dt_s: f64) -> f64 {
        -(self.kv1_axial_end_a(p, dt_s) - self.kv1_axial_end_a(0.0, dt_s))
    }

    /// P_Kv1 reproducing 6.2 nA; None when 1000 x the study J value fails.
    pub fn calibrate_kv1(&self, dt_s: f64) -> Option<f64> {
        let p_j = StepDatum::nakamura_takahashi_2007(6.2e-9).permeability(&kv1_yang_2014(), 1e-7);
        let passive = self.kv1_axial_end_a(0.0, dt_s);
        geometric_bisection(1e-3 * p_j, 1e3 * p_j, 6.2e-9, |p| {
            -(self.kv1_axial_end_a(p, dt_s) - passive)
        })
    }

    /// Peak inward TTX-sensitive (transient + persistent Na+) clamp current
    /// (A, magnitude) within 10 ms at -30 mV from -100 mV.
    pub fn na_clamp_peak_a(&self, p: f64, dt_s: f64) -> f64 {
        Self::peak_inward(
            &self.na_axial(p, true, dt_s),
            &self.na_axial(0.0, false, dt_s),
        )
    }

    fn peak_inward(with: &[f64], without: &[f64]) -> f64 {
        // Clamp current = -(axial into C); inward = negative.
        with.iter()
            .zip(without)
            .map(|(a, b)| -(a - b))
            .fold(0.0, f64::min)
            .abs()
    }

    fn na_axial(&self, p: f64, inap: bool, dt_s: f64) -> Vec<f64> {
        let d = StepDatum::leao_2005();
        let ions = IonConditions {
            k_in: 150.0,
            k_out: 2.5,
            na_in: d.c_in,
            na_out: d.c_out,
            temperature_k: d.temperature_k,
        };
        let mut c = self.calibration_copy(ions);
        c.p_kv1_m3_s = 0.0;
        c.p_kv3_m3_s = 0.0;
        c.ca_gmax_s = 0.0;
        c.p_na_m3_s = p;
        if !inap {
            c.inap_s = 0.0;
        }
        c.clamp_axial(d.hold_v, d.step_v, d.measure_s, dt_s)
    }

    pub fn calibrate_na(&self, dt_s: f64) -> Option<f64> {
        let p_j = StepDatum::leao_2005().permeability(&sodium_yang_2014(), 1e-8);
        let passive = self.na_axial(0.0, false, dt_s);
        geometric_bisection(1e-3 * p_j, 1e3 * p_j, self.config.ina_target_a, |p| {
            Self::peak_inward(&self.na_axial(p, true, dt_s), &passive)
        })
    }

    /// Input slope conductance seen from C at the resting potential.
    pub fn input_conductance_s(&self) -> f64 {
        let h = 1e-4;
        let i_in = |vc: f64| {
            let vh = self.steady_vh(vc);
            self.ion_c_steady_a(vc) - (vh - vc) / self.r_ax_ohm
        };
        (i_in(self.rest_v + h) - i_in(self.rest_v - h)) / (2.0 * h)
    }

    fn apply_leak(&mut self, g: f64) {
        let v = self.rest_v;
        self.g_l_s_per_f = 0.0;
        self.i_hold_h_a = 0.0;
        self.i_hold_c_a = 0.0;
        let (ih, ic) = (self.ion_h_steady_a(v), self.ion_c_steady_a(v));
        if g > 0.0 {
            self.g_l_s_per_f = g;
            self.e_leak_h_v = v + ih / (g * self.c_h_f);
            self.e_leak_c_v = v + ic / (g * self.c_c_f);
        } else {
            self.e_leak_h_v = f64::NAN;
            self.e_leak_c_v = f64::NAN;
            self.i_hold_h_a = ih;
            self.i_hold_c_a = ic;
        }
    }

    /// Specific leak (S/F), equal in H and C, giving input conductance
    /// `total_s` from C; E_leak per compartment zeroes its own current.
    pub fn set_leak(&mut self, total_s: f64) {
        self.apply_leak(0.0);
        if self.input_conductance_s() >= total_s {
            self.leak_incoherent = true;
            return;
        }
        let (mut lo, mut hi) = (0.0, 10.0 * total_s / TERMINAL_CAPACITANCE_F);
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            self.apply_leak(mid);
            if self.input_conductance_s() > total_s {
                hi = mid;
            } else {
                lo = mid;
            }
            if hi - lo < 1e-12 * hi {
                break;
            }
        }
        self.apply_leak(0.5 * (lo + hi));
    }

    pub fn initial_state(&self) -> [f64; TWO_STATES] {
        self.state_at(self.rest_v, self.rest_v)
    }

    /// Current clamp: pulse of `stim_a` into H from `onset_s` for `width_s`.
    pub fn run(&self, stim_a: f64, onset_s: f64, width_s: f64, end_s: f64, dt_s: f64) -> TwoTrace {
        let n = (end_s / dt_s).round() as usize;
        let on = (onset_s / dt_s).round() as usize;
        let off = ((onset_s + width_s) / dt_s).round() as usize;
        let mut y = self.initial_state();
        let mut tr = TwoTrace {
            dt_s,
            onset_index: on,
            v_h: Vec::with_capacity(n + 1),
            v_c: Vec::with_capacity(n + 1),
            i_ca: Vec::with_capacity(n + 1),
        };
        for k in 0..=n {
            let s = if k >= on && k < off { stim_a } else { 0.0 };
            tr.v_h.push(y[0]);
            tr.v_c.push(y[1]);
            tr.i_ca.push(self.currents(&y).ca);
            if k < n {
                self.step(&mut y, s, dt_s, false);
            }
        }
        tr
    }

    /// Smallest pulse that takes V_C above 0 mV, bisection on [0, 20 nA] to
    /// 1 pA; None if 20 nA does not.
    pub fn threshold_a(&self, onset_s: f64, width_s: f64, end_s: f64, dt_s: f64) -> Option<f64> {
        let fires = |i: f64| {
            self.run(i, onset_s, width_s, end_s, dt_s)
                .v_c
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

/// Bisection in log space of an increasing `f` for `f(x) = target` on
/// [lo, hi], to a relative width of 1e-8. None if `f(hi) < target`.
pub fn geometric_bisection(lo: f64, hi: f64, target: f64, f: impl Fn(f64) -> f64) -> Option<f64> {
    if f(hi) < target {
        return None;
    }
    let (mut a, mut b) = (lo.ln(), hi.ln());
    if f(lo) > target {
        return Some(lo);
    }
    while b - a > 1e-8 {
        let m = 0.5 * (a + b);
        if f(m.exp()) < target {
            a = m;
        } else {
            b = m;
        }
    }
    Some((0.5 * (a + b)).exp())
}
