use neurogenesis_atomic_core::calyx::{ApTemplate, TemplateShape};
use neurogenesis_atomic_core::presynaptic::{
    PresynapticTerminal, SensorParameters, TerminalParameters,
};
use neurogenesis_atomic_core::release_population::{
    Layout, PopulationParameters, ReleasePopulation,
};

fn template(dt: f64) -> Vec<f64> {
    let ap = ApTemplate::taschenberger_2000_p12_14();
    (0..=(4e-3 / dt).round() as usize)
        .map(|k| ap.voltage(TemplateShape::HalfCosine, k as f64 * dt, 1e-3))
        .collect()
}

fn study_l_terminal(v: &[f64], dt: f64, seed: Option<u64>) -> TerminalParameters {
    let mut p = TerminalParameters::calyx_p14_corrected_for_spike(2.0, 6000, v, dt, v.len());
    p.sensor = SensorParameters::kochubey_2009_p12_15();
    p.stochastic_seed = seed;
    p
}

/// One sensor in front of the 4 x 4 grid is study L, step by step.
fn assert_matches_study_l(seed: Option<u64>) {
    let dt = 1e-6;
    let v = template(dt);
    let p = study_l_terminal(&v, dt, seed);
    let mut single = PresynapticTerminal::new(p.clone(), v[0]).unwrap();
    let mut pop = ReleasePopulation::new(
        PopulationParameters {
            terminal: p,
            layout: Layout::perimeter_grid(4, 4, 20e-9, 1, 15e-9),
            cutoff_m: None,
            min_distance_m: 1e-9,
        },
        v[0],
    )
    .unwrap();
    for k in 1..v.len() {
        single.step(dt, v[k - 1], v[k]).unwrap();
        pop.step(dt, v[k - 1], v[k]).unwrap();
        let (a, b) = (single.report(), pop.report(0));
        assert_eq!(single.open_cluster_channels(), pop.open_channels());
        assert!((a.sensor_ca_mol_m3 - b.ca_mol_m3).abs() <= 1e-12 * a.sensor_ca_mol_m3);
        assert!((a.released_sites - b.released).abs() <= 1e-13);
    }
    assert!(pop.report(0).released > 1e-4);
}

#[test]
fn single_sensor_reproduces_the_stochastic_study_l_terminal() {
    assert_matches_study_l(Some(6000));
    assert_matches_study_l(Some(6001));
}

#[test]
fn single_sensor_reproduces_the_mean_field_study_l_terminal() {
    assert_matches_study_l(None);
}

#[test]
fn sensors_sharing_channels_see_the_same_openings() {
    let dt = 1e-6;
    let v = template(dt);
    let p = study_l_terminal(&v, dt, Some(6000));
    let mut layout = Layout::perimeter_grid(4, 4, 20e-9, 1, 15e-9);
    // Mirror image of the first sensor: same distances to the mirrored channels.
    layout.sensors.push([40e-9, -15e-9]);
    let mut pop = ReleasePopulation::new(
        PopulationParameters {
            terminal: p,
            layout,
            cutoff_m: None,
            min_distance_m: 1e-9,
        },
        v[0],
    )
    .unwrap();
    let mut differ = false;
    for k in 1..v.len() {
        pop.step(dt, v[k - 1], v[k]).unwrap();
        differ |= (pop.report(0).ca_mol_m3 - pop.report(1).ca_mol_m3).abs() > 1e-9;
    }
    // Same channels, different positions: correlated but not identical.
    assert!(differ);
}

#[test]
fn rejects_a_channel_on_top_of_a_sensor() {
    let v = template(1e-6);
    let p = study_l_terminal(&v, 1e-6, None);
    let layout = Layout {
        channels: vec![[0.0, 0.0]],
        sensors: vec![[0.0, 0.5e-9]],
    };
    assert!(ReleasePopulation::new(
        PopulationParameters {
            terminal: p,
            layout,
            cutoff_m: None,
            min_distance_m: 1e-9
        },
        -0.08
    )
    .is_err());
}
