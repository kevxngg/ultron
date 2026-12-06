//! Study N (docs/science-superpowers/preregistrations/v0.28-series-resistance.md):
//! recalibration of the study K terminal when the voltage-clamp recordings
//! used for calibration are simulated with their residual series resistance,
//! the unclamped heminode, pharmacological subtraction, the Traynelis
//! amplitude correction of Nakamura & Takahashi 2007 and, optionally, a
//! 5 kHz first-order filter. Nothing is fitted to the action potential.
use crate::calyx::{IonConditions, StepDatum, RESTING_CONDUCTANCE_KIM_2010_S};
use crate::two_compartment::{KConfig, TwoCompartment};

/// Bracket the increasing branch nearest the current calibration iterate.
fn local_log_root(
    guess: f64,
    lo: f64,
    hi: f64,
    target: f64,
    f: impl Fn(f64) -> f64,
) -> Option<f64> {
    let (lo, hi) = (lo.ln(), hi.ln());
    let center = guess.ln().clamp(lo, hi);
    let mut width = 1.02_f64.ln();
    let (mut a, mut b) = ((center - width).max(lo), (center + width).min(hi));
    let eval = |x: f64| {
        let residual = f(x.exp()) - target;
        residual.is_finite().then_some(residual)
    };
    let (mut fa, mut fb) = (eval(a)?, eval(b)?);
    while fa > 0.0 {
        if a == lo {
            return None;
        }
        b = a;
        fb = fa;
        width *= 4.0;
        a = (a - width).max(lo);
        fa = eval(a)?;
    }
    while fb < 0.0 {
        if b == hi {
            return None;
        }
        a = b;
        width *= 4.0;
        b = (b + width).min(hi);
        fb = eval(b)?;
    }
    while b - a > 1e-12 {
        let mid = (a + b) * 0.5;
        if eval(mid)? < 0.0 {
            a = mid;
        } else {
            b = mid;
        }
    }
    Some(((a + b) * 0.5).exp())
}

/// Reversal potential of IpK with the 32.5 mM K+ pipette solution, used in
/// the Traynelis correction (Nakamura & Takahashi 2007).
pub const TRAYNELIS_VREV_NAKAMURA_2007_V: f64 = -0.066;
/// First-order filter at 5 kHz (Nakamura & Takahashi 2007 low-pass).
pub const FILTER_5KHZ_TAU_S: f64 = 1.0 / (2.0 * std::f64::consts::PI * 5000.0);
/// Kv3 rise datum: 0.5 ms at +40 mV from -80 mV; Kv1: 2.0 ms at 0 mV.
pub const KV3_RISE_S: f64 = 0.5e-3;
pub const KV3_RISE_STEP_V: f64 = 0.040;
pub const KV1_RISE_S: f64 = 2.0e-3;
pub const KV1_RISE_STEP_V: f64 = 0.0;
pub const KV3_AMPLITUDE_A: f64 = 13.6e-9;
pub const KV1_AMPLITUDE_A: f64 = 6.2e-9;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NConfig {
    pub rs_na_ohm: f64,
    pub rs_k_ohm: f64,
    pub filter: bool,
    pub traynelis: bool,
}

impl NConfig {
    pub fn central() -> Self {
        Self {
            rs_na_ohm: 2.125e6,
            rs_k_ohm: 2.1e6,
            filter: false,
            traynelis: true,
        }
    }
    fn filter_tau(&self) -> Option<f64> {
        self.filter.then_some(FILTER_5KHZ_TAU_S)
    }
}

/// I (V_cmd - V_rev) / (V_cmd - V_rev - I Rs) (Traynelis 1998).
pub fn traynelis_a(i_a: f64, v_cmd: f64, rs_ohm: f64) -> f64 {
    let drive = v_cmd - TRAYNELIS_VREV_NAKAMURA_2007_V;
    i_a * drive / (drive - i_a * rs_ohm)
}

/// 10-90 % rise of a component from the step onset, levels on its value at
/// the last sample; linear interpolation of the first crossings.
pub fn rise_10_90_s(x: &[f64], dt_s: f64) -> f64 {
    let end = *x.last().expect("samples");
    let cross = |level: f64| -> f64 {
        for k in 1..x.len() {
            if (x[k] - level) * end.signum() >= 0.0 {
                return (k - 1) as f64 * dt_s + dt_s * (level - x[k - 1]) / (x[k] - x[k - 1]);
            }
        }
        f64::NAN
    };
    cross(0.9 * end) - cross(0.1 * end)
}

/// Recalibrated parameters of one arm.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NParameters {
    pub p_na_m3_s: f64,
    pub p_kv3_m3_s: f64,
    pub kappa3: f64,
    pub p_kv1_m3_s: f64,
    pub kappa1: f64,
    pub cycles: usize,
}

pub struct Recalibration<'a> {
    pub base: &'a TwoCompartment,
    pub config: NConfig,
    pub dt_s: f64,
}

impl Recalibration<'_> {
    fn na_copy(&self, p: f64, inap: bool) -> TwoCompartment {
        let d = StepDatum::leao_2005();
        let mut c = self.base.calibration_copy(IonConditions {
            k_in: 150.0,
            k_out: 2.5,
            na_in: d.c_in,
            na_out: d.c_out,
            temperature_k: d.temperature_k,
        });
        c.p_kv1_m3_s = 0.0;
        c.p_kv3_m3_s = 0.0;
        c.ca_gmax_s = 0.0;
        c.p_na_m3_s = p;
        if !inap {
            c.inap_s = 0.0;
        }
        c
    }

    /// Peak inward Na+ component (A, magnitude) as recorded, uncorrected.
    pub fn na_peak_a(&self, p: f64) -> f64 {
        let d = StepDatum::leao_2005();
        let rec = |c: TwoCompartment| {
            c.clamp_record_with_initial_refinement(
                d.hold_v,
                d.step_v,
                d.measure_s,
                self.dt_s,
                self.config.rs_na_ohm,
                self.config.filter_tau(),
                if self.config.rs_na_ohm == 0.0 {
                    (0.0, 1)
                } else {
                    (1e-3, 10)
                },
            )
        };
        let with = rec(self.na_copy(p, true));
        let without = rec(self.na_copy(0.0, false));
        with.iter()
            .zip(&without)
            .map(|(a, b)| a - b)
            .fold(0.0, f64::min)
            .abs()
    }

    fn k_copy(&self, p3: f64, k3: f64, p1: f64, k1: f64) -> TwoCompartment {
        let mut c = self.base.calibration_copy(TwoCompartment::k_clamp_ions());
        c.p_na_m3_s = 0.0;
        c.inap_s = 0.0;
        c.ca_gmax_s = 0.0;
        c.p_kv3_m3_s = p3;
        c.kv3.kappa = k3;
        c.p_kv1_m3_s = p1;
        c.kv1.kappa = k1;
        c
    }

    fn k_record(&self, c: &TwoCompartment, step_v: f64) -> Vec<f64> {
        let d = StepDatum::nakamura_takahashi_2007(0.0);
        c.clamp_record(
            d.hold_v,
            step_v,
            d.measure_s,
            self.dt_s,
            self.config.rs_k_ohm,
            self.config.filter_tau(),
        )
    }

    fn corrected_end(&self, c: &TwoCompartment) -> f64 {
        let d = StepDatum::nakamura_takahashi_2007(0.0);
        let i = *self.k_record(c, d.step_v).last().expect("samples");
        if self.config.traynelis {
            traynelis_a(i, d.step_v, self.config.rs_k_ohm)
        } else {
            i
        }
    }

    /// Kv3 and Kv1 amplitudes (corrected per recording, then subtracted).
    pub fn k_amplitudes_a(&self, p3: f64, k3: f64, p1: f64, k1: f64) -> (f64, f64) {
        let ctrl = self.corrected_end(&self.k_copy(p3, k3, p1, k1));
        let no3 = self.corrected_end(&self.k_copy(0.0, k3, p1, k1));
        let no1 = self.corrected_end(&self.k_copy(p3, k3, 0.0, k1));
        (ctrl - no3, ctrl - no1)
    }

    fn component_rise(&self, with: &TwoCompartment, without: &TwoCompartment, step_v: f64) -> f64 {
        let a = self.k_record(with, step_v);
        let b = self.k_record(without, step_v);
        let x: Vec<f64> = a.iter().zip(&b).map(|(p, q)| p - q).collect();
        rise_10_90_s(&x, self.dt_s)
    }

    pub fn kv3_rise_s(&self, p3: f64, k3: f64, p1: f64, k1: f64) -> f64 {
        self.component_rise(
            &self.k_copy(p3, k3, p1, k1),
            &self.k_copy(0.0, k3, p1, k1),
            KV3_RISE_STEP_V,
        )
    }

    pub fn kv1_rise_s(&self, p3: f64, k3: f64, p1: f64, k1: f64) -> f64 {
        self.component_rise(
            &self.k_copy(p3, k3, p1, k1),
            &self.k_copy(p3, k3, 0.0, k1),
            KV1_RISE_STEP_V,
        )
    }

    /// Full recalibration; None when a datum is unreachable or the cyclic
    /// bisection does not converge in 60 cycles.
    pub fn run(&self) -> Option<NParameters> {
        let b = self.base;
        let p_j = StepDatum::leao_2005().permeability(&crate::calyx::sodium_yang_2014(), 1e-8);
        let p_na = local_log_root(
            b.p_na_m3_s,
            1e-3 * p_j,
            1e3 * p_j,
            b.config.ina_target_a,
            |p| self.na_peak_a(p),
        )?;
        let (r3, r1) = (b.p_kv3_m3_s, b.p_kv1_m3_s);
        let (q3, q1) = (b.kv3.kappa, b.kv1.kappa);
        let mut x = [r3, q3, r1, q1];
        let refs = x;
        for cycle in 1..=60 {
            let old = x;
            x[0] = local_log_root(x[0], 1e-2 * refs[0], 1e2 * refs[0], KV3_AMPLITUDE_A, |p| {
                self.k_amplitudes_a(p, x[1], x[2], x[3]).0
            })?;
            x[1] = local_log_root(x[1], 1e-2 * refs[1], 1e2 * refs[1], KV3_RISE_S, |k| {
                self.kv3_rise_s(x[0], k, x[2], x[3])
            })?;
            x[2] = local_log_root(x[2], 1e-2 * refs[2], 1e2 * refs[2], KV1_AMPLITUDE_A, |p| {
                self.k_amplitudes_a(x[0], x[1], p, x[3]).1
            })?;
            x[3] = local_log_root(x[3], 1e-2 * refs[3], 1e2 * refs[3], KV1_RISE_S, |k| {
                self.kv1_rise_s(x[0], x[1], x[2], k)
            })?;
            if x.iter().zip(&old).all(|(a, o)| ((a - o) / o).abs() <= 1e-7) {
                return Some(NParameters {
                    p_na_m3_s: p_na,
                    p_kv3_m3_s: x[0],
                    kappa3: x[1],
                    p_kv1_m3_s: x[2],
                    kappa1: x[3],
                    cycles: cycle,
                });
            }
        }
        None
    }
}

/// Study K `central` geometry with the recalibrated parameters and the K
/// leak rule (5.236 nS seen from C).
pub fn build_terminal(base: &TwoCompartment, p: &NParameters) -> TwoCompartment {
    let mut t = TwoCompartment::geometry(base.config);
    t.p_na_m3_s = p.p_na_m3_s;
    t.p_kv3_m3_s = p.p_kv3_m3_s;
    t.kv3.kappa = p.kappa3;
    t.p_kv1_m3_s = p.p_kv1_m3_s;
    t.kv1.kappa = p.kappa1;
    t.set_leak(RESTING_CONDUCTANCE_KIM_2010_S);
    t
}

/// Study K `central` built with the K procedure (reference values).
pub fn study_k_central(dt_s: f64) -> TwoCompartment {
    TwoCompartment::build(KConfig::central(), dt_s)
}

#[cfg(test)]
mod tests {
    use super::local_log_root;

    #[test]
    fn finds_local_increasing_crossing_when_global_endpoint_is_below_target() {
        let curve = |x| x * (4.0 - x);
        let root = local_log_root(0.95, 0.1, 5.0, 3.0, curve).unwrap();
        assert!((root - 1.0).abs() < 1e-10);
        assert!(local_log_root(1.0, 0.1, 1.5, 5.0, curve).is_none());
    }
}
