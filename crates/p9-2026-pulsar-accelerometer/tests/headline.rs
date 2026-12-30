use nalgebra::Vector3;
use p9_2026_pulsar_accelerometer::*;
#[test]
fn gls_recovers_blind_synthetic_dipole() {
    let n = vec![
        Vector3::x(),
        Vector3::y(),
        Vector3::z(),
        Vector3::new(1.0, 1.0, 1.0).normalize(),
    ];
    let injected = Vector3::new(0.04, -0.2, 0.3);
    let residuals: Vec<_> = n.iter().map(|n| -n.dot(&injected)).collect();
    let (fit, cov) = reconstruct(&n, &residuals, &[0.1, 0.2, 0.15, 0.1]).unwrap();
    assert!((fit - injected).norm() < 1e-12);
    assert!(cov.determinant() > 0.0);
}
#[test]
fn published_directional_limits_are_not_reproduced_by_diagonal_covariance() {
    let q = coverage_quantiles(20_000);
    // Full paper [.198,.262,.693], diagonal Gaussian model [.25258,.33880,.64112].
    // Ratios ~1.276,1.293,.925; all miss a 5% comparison tolerance.
    // Assert model predictions within 0.001 sky-grid precision, without fitting.
    for ((ours, model), paper) in q
        .into_iter()
        .zip([0.25258, 0.33880, 0.64112])
        .zip([0.198, 0.262, 0.693])
    {
        assert!((ours - model).abs() < 0.001);
        assert!((ours / paper - 1.0).abs() > 0.05);
    }
}
#[test]
fn sky_grid_converges() {
    let a = coverage_quantiles(10_000);
    let b = coverage_quantiles(40_000);
    for (x, y) in a.into_iter().zip(b) {
        assert!((x - y).abs() < 0.001);
    }
}
#[test]
fn mass_horizons_preserve_covariance_approximation_miss() {
    let q = coverage_quantiles(20_000);
    // Table II's 10 Msun reaches: .391,.338,.209 pc. Approximate limits imply
    // different reaches; retain the >3% mismatch rather than inserting paper g95.
    for (g, paper) in q.into_iter().zip([0.391, 0.338, 0.209]) {
        let ours = local_mass_reach_pc(10.0, g);
        assert!((ours / paper - 1.0).abs() > 0.03);
    }
}
