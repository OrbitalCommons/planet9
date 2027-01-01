use nalgebra::{DMatrix, DVector, Matrix3, Vector3};
use p9_2026_pulsar_accelerometer::ensemble::{
    empirical_limit, fit, inputs, joint_projection, timing_draw, Fit, Inputs, Posterior, Source,
};
use p9_core::constants::{PC_AU, YEAR_DAYS};
use rand::{rngs::StdRng, SeedableRng};

#[test]
fn correlated_gls_recovers_injected_vector() {
    let directions = [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.], [0.6, 0.8, 0.]];
    let common = DVector::from_vec(vec![0.2, -0.1, 0.3, 0.2]);
    let covariance = DMatrix::identity(4, 4) * 0.01 + &common * common.transpose();
    let h = DMatrix::from_fn(4, 3, |i, j| -directions[i][j]);
    let injected = DVector::from_vec(vec![0.13, -0.27, 0.41]);
    let projection = joint_projection(&directions, covariance.clone()).unwrap();
    let recovered = &projection * &h * &injected;
    assert!((recovered - injected).norm() < 1e-12);
    let fitted_covariance = &projection * &covariance * projection.transpose();
    let inverse_normal = (h.transpose() * covariance.try_inverse().unwrap() * h)
        .try_inverse()
        .unwrap();
    assert!((fitted_covariance - inverse_normal).norm() < 1e-12);
}

fn synthetic_source(direction: [f64; 3]) -> Source {
    Source {
        name: "synthetic".into(),
        direction,
        parallax: [1., 0.],
        pm: [0., 0.],
        period: [1., 0.],
        pdot: [0., 0.1 / (YEAR_DAYS * PC_AU * 1e6)],
        gr: [0., 0.],
    }
}

#[test]
fn shared_potential_is_one_draw_for_all_sources() {
    let directions = [
        [1., 0., 0.],
        [0., 1., 0.],
        [0., 0., 1.],
        [-1., 0., 0.],
        [0., -1., 0.],
        [0., 0., -1.],
    ];
    let input = Inputs {
        sources: directions.iter().map(|n| synthetic_source(*n)).collect(),
        distances_kpc: vec![0.5, 1., 2.],
        models: vec![],
        posterior: Posterior {
            name: "shared synthetic field".into(),
            mean: vec![vec![0.; 3]; 6],
            basis: vec![directions.iter().map(|n| vec![0.5 * n[0]; 3]).collect()],
            coefficients: vec![vec![-1.], vec![1.]],
            rank: 1,
            sources: 6,
            grid_points: 3,
            posterior_draws: 2,
            max_compression_error: 0.,
        },
    };
    let f = fit(&input, 0, 20_000, 17);
    // Opposite sight lines see opposite signs of the SAME uncertain potential.
    assert!((f.source_covariance[(0, 3)] + 0.25).abs() < 0.008);
    // Independent per-source potential draws would halve this variance.
    assert!((f.covariance[(0, 0)] - 0.255).abs() < 0.008);
    assert!((f.covariance[(1, 1)] - 0.005).abs() < 0.0004);
}

#[test]
fn same_inverse_parallax_distance_controls_shklovskii_term() {
    let mut s = synthetic_source([1., 0., 0.]);
    s.parallax = [0.2, 0.2];
    s.pm = [10., 0.];
    s.pdot = [0., 0.];
    let mut rng = StdRng::seed_from_u64(53);
    let (first, d0) = timing_draw(&s, &mut rng);
    let slope = first / d0;
    let mut maximum: f64 = 0.;
    for _ in 0..10_000 {
        let (a, d) = timing_draw(&s, &mut rng);
        assert!(d > 0. && d.is_finite());
        assert!((a / d / slope - 1.).abs() < 1e-12);
        maximum = maximum.max(d);
    }
    assert!(
        maximum > 100.,
        "positive parallax is conditioned, not distance-clipped"
    );
    assert!(slope < 0.);
}

#[test]
fn one_sided_limit_uses_empirical_tail_and_boundary() {
    let mut samples = vec![Vector3::zeros(); 95];
    samples.extend(vec![Vector3::new(10., 0., 0.); 5]);
    let f = Fit {
        name: "skewed synthetic".into(),
        samples,
        mean: Vector3::new(0.5, 0., 0.),
        covariance: Matrix3::identity(),
        normal: Matrix3::identity(),
        source_mean: vec![],
        source_variance: vec![],
        source_covariance: DMatrix::zeros(0, 0),
    };
    assert!((empirical_limit(&f, Vector3::x()) - 1.).abs() < 1e-12);
    assert!((empirical_limit(&f, -Vector3::x()) - 9.5).abs() < 1e-12);
}

#[test]
fn adopted_catalogue_and_posterior_dimensions() {
    let input = inputs();
    assert_eq!(input.sources.len(), 26);
    for (cut, count) in [(3., 21), (5., 17)] {
        assert_eq!(
            input
                .sources
                .iter()
                .filter(|s| s.parallax[0] / s.parallax[1] > cut)
                .count(),
            count
        );
    }
    assert_eq!(input.posterior.coefficients.len(), 4096);
    assert!(input.posterior.max_compression_error < 1e-5);
    for s in &input.sources {
        assert!((Vector3::from(s.direction).norm() - 1.).abs() < 1e-12);
    }
}

#[test]
fn posterior_draws_span_the_whole_chain() {
    // The chain has 499,999 lines and mixes slowly (its README warns against
    // sampling a small part of it), so the archived draw must reach both ends
    // and leave no long stretch unvisited.
    let lines: Vec<usize> = include_str!("../data/mcmillan-draws.csv")
        .lines()
        .skip(1)
        .map(|row| row.split(',').next().unwrap().parse().unwrap())
        .collect();
    assert_eq!(lines.len(), inputs().posterior.coefficients.len());
    assert!(lines.windows(2).all(|pair| pair[0] < pair[1]));
    // Draws are 5,731,769 / 4096 = 1399.4 chain steps apart and every line
    // holds at least one step, so no two draws can be 1400 lines apart.
    assert!(lines[0] < 1400 && lines[lines.len() - 1] > 499_999 - 1400);
    let longest_gap = lines
        .windows(2)
        .map(|pair| pair[1] - pair[0])
        .max()
        .unwrap();
    assert!(longest_gap < 1400, "longest gap {longest_gap} lines");
}

#[test]
#[ignore = "paper-scale million joint draws and 2048 sky directions; run --release"]
fn million_draw_source_ensemble() {
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(6)
        .build()
        .unwrap();
    let report =
        pool.install(|| p9_2026_pulsar_accelerometer::ensemble::run(1_000_000, 2048, 20261231));
    println!(
        "million-draw limits {:?}; reaches {:?}",
        report.conservative_envelope, report.observer_only_reaches_pc
    );
    for (ours, paper) in report
        .conservative_envelope
        .into_iter()
        .zip([0.198, 0.262, 0.693])
    {
        println!(
            "published {paper}, computed {ours}, ratio {}, within 5% {}",
            ours / paper,
            (ours / paper - 1.).abs() <= 0.05
        );
        assert!((ours / paper - 1.).abs() <= 0.05, "5% headline comparison");
    }
    assert_eq!(report.models.len(), 3);
    assert!(report.models[2].correlation[0][1].abs() > 0.1);
    if let Ok(path) = std::env::var("P9_WANG_REPORT") {
        std::fs::write(path, serde_json::to_string_pretty(&report).unwrap() + "\n").unwrap();
    }
}
