use p9_2020_brute_force::*;
#[test]
fn angular_displacement() {
    // Eq. 5 7e-9 is rounded to one significant digit: half-unit = 0.5e-9.
    assert!((asymptotic_angle_rad(5.0, 40.0, 0.001) - 7e-9).abs() < 0.5e-9);
}
#[test]
fn half_maximum_after_second_travel_time() {
    assert_eq!(angular_fraction(1.0), 0.5);
}
#[test]
fn slower_probe_quadruples_deflection() {
    assert!(
        (asymptotic_angle_rad(5.0, 40.0, 0.0005) / asymptotic_angle_rad(5.0, 40.0, 0.001) - 4.0)
            .abs()
            < 1e-12
    );
}
#[test]
fn numerical_impulse_agrees_with_analytic_limit() {
    // Finite path ±100 impact parameters loses ~5e-5 of infinite impulse.
    assert!((impulse_fraction(100.0, 100_000) - 1.0).abs() < 0.000051);
}
