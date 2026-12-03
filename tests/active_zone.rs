use neurogenesis_atomic_core::active_zone::*;
use neurogenesis_atomic_core::presynaptic::SplitMix64;
use neurogenesis_atomic_core::release_population::Layout;

fn nearest(p: [f64; 2], c: &[[f64; 2]]) -> f64 {
    c.iter()
        .map(|q| Layout::distance_m(p, *q))
        .fold(f64::INFINITY, f64::min)
}

#[test]
fn hex_cluster_is_centred_with_lattice_spacing() {
    for n in [1, 7, 18, 19, 73] {
        let c = hex_cluster(n, 30e-9);
        assert_eq!(c.len(), n);
        let cx: f64 = c.iter().map(|p| p[0]).sum::<f64>() / n as f64;
        let cy: f64 = c.iter().map(|p| p[1]).sum::<f64>() / n as f64;
        assert!(cx.abs() < 1e-20 && cy.abs() < 1e-20);
        if n > 1 {
            for (i, p) in c.iter().enumerate() {
                let others: Vec<_> = c
                    .iter()
                    .enumerate()
                    .filter(|(j, _)| *j != i)
                    .map(|x| *x.1)
                    .collect();
                assert!((nearest(*p, &others) - 30e-9).abs() < 1e-15);
            }
        }
    }
    // 7 points: centre plus its full first shell.
    let c = hex_cluster(7, 30e-9);
    assert!(c.iter().filter(|p| p[0].hypot(p[1]) < 1e-15).count() == 1);
}

#[test]
fn perimeter_sensor_sits_at_the_coupling_distance_outside_the_cluster() {
    for &(n, pcd) in &[(18usize, 15e-9), (3, 11e-9), (73, 19e-9)] {
        let c = hex_cluster(n, 30e-9);
        for k in 0..12 {
            let phi = k as f64 * 0.53;
            let (s, _) = perimeter_sensor(&c, phi, pcd).unwrap();
            assert!((nearest(s, &c) - pcd).abs() < 1e-12, "n {n} phi {phi}");
            // Nothing further out on the ray is closer than pcd.
            let r = s[0].hypot(s[1]);
            for d in [0.05e-9, 1e-9, 5e-9] {
                let q = [(r + d) * phi.cos(), (r + d) * phi.sin()];
                assert!(nearest(q, &c) >= pcd - 1e-12);
            }
        }
    }
}

#[test]
fn lognormal_count_has_the_registered_median_and_range() {
    let mut rng = SplitMix64::new(42);
    let mut v: Vec<usize> = (0..20000).map(|_| lognormal_count(&mut rng)).collect();
    v.sort();
    assert!(*v.first().unwrap() >= 3 && *v.last().unwrap() <= 73);
    let median = v[v.len() / 2];
    assert!((13..=15).contains(&median), "median {median}"); // exp(2.645) = 14.1
}

#[test]
fn random_cluster_respects_hard_core_and_zone_is_deterministic() {
    let mut rng = SplitMix64::new(7);
    let c = random_cluster(40, 30e-9, &mut rng).unwrap();
    for i in 0..c.len() {
        for j in 0..i {
            assert!(Layout::distance_m(c[i], c[j]) >= 10e-9);
        }
    }
    let spec = ZoneSpec {
        arrangement: Arrangement::Random,
        count: ChannelCount::LogNormal,
        distance: SensorDistance::Meinrenken,
    };
    let a = draw_zone(spec, &mut SplitMix64::new(1_009_000)).unwrap();
    let b = draw_zone(spec, &mut SplitMix64::new(1_009_000)).unwrap();
    assert_eq!(a, b);
    assert_eq!(a.sensors.len(), SENSORS_PER_ZONE);
    for s in &a.sensors {
        let r = s[0].hypot(s[1]);
        assert!((30e-9..=300e-9).contains(&r));
        assert!(nearest(*s, &a.channels) >= 5e-9);
    }
}

#[test]
fn fallback_places_the_sensor_at_pcd_when_the_ray_misses_every_channel() {
    // n = 4 hex cluster: a near-horizontal line through the centroid passes
    // 13 nm from all four channels, so a 12 nm PCD has no solution on the ray.
    let c = hex_cluster(4, 30e-9);
    let (s, fell_back) = perimeter_sensor(&c, 0.036852146136227115, 12.127732413111926e-9).unwrap();
    assert!(fell_back);
    assert!((nearest(s, &c) - 12.127732413111926e-9).abs() < 1e-15);
    let (_, normal) = perimeter_sensor(&c, 0.036852146136227115, 14e-9).unwrap();
    assert!(!normal);
}
