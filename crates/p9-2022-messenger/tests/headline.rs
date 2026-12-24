use p9_2022_messenger::*;
#[test]
fn three_hundred_au_travel() {
    // 3% allowance for reduced radial geometry vs section 2's N-body 32 yr.
    assert!((flight_time_years(300.0, 60.0, 100_000) / 32.0 - 1.0).abs() < 0.03);
}
#[test]
fn six_hundred_au_travel() {
    assert!((flight_time_years(600.0, 60.0, 100_000) / 65.0 - 1.0).abs() < 0.03);
}
#[test]
fn radial_quadrature_converges() {
    assert!(
        (flight_time_years(600.0, 60.0, 50_000) - flight_time_years(600.0, 60.0, 100_000)).abs()
            < 1e-5
    );
}
#[test]
fn seven_degree_isotropic_band() {
    // Published integer 12%: half a percentage point rounding tolerance.
    assert!((isotropic_band_probability(7.0) - 0.12).abs() < 0.005);
}
