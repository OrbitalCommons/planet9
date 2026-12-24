use p9_2015_periodic_extinctions::*;
#[test]
fn independent_quadrupole_strength() {
    // Published C=0.116; 2% allows current osculating rather than secular a.
    assert!((giant_quadrupole() / 0.116 - 1.0).abs() < 0.02);
}
#[test]
fn eccentric_twenty_five_degree_orbit() {
    // Rounded quoted 108 AU: 1% includes updated ring coefficients.
    let a = semimajor_axis_au(54e6, 0.5, 25.0);
    assert!((a / 108.0 - 1.0).abs() < 0.01);
    assert!((a * 0.5 / 54.0 - 1.0).abs() < 0.01);
    assert!((a * 1.5 / 162.0 - 1.0).abs() < 0.01);
}
#[test]
fn eccentric_thirty_five_degree_orbit() {
    let a = semimajor_axis_au(54e6, 0.5, 35.0);
    assert!((a / 100.0 - 1.0).abs() < 0.01);
    assert!((a * 0.5 / 50.0 - 1.0).abs() < 0.01);
    assert!((a * 1.5 / 150.0 - 1.0).abs() < 0.01);
}
#[test]
fn low_eccentricity_orbits() {
    assert!((semimajor_axis_au(54e6, 0.2, 25.0) / 93.5 - 1.0).abs() < 0.01);
    assert!((semimajor_axis_au(54e6, 0.1, 25.0) / 91.6 - 1.0).abs() < 0.01);
}
#[test]
fn published_orbit_returns_extinction_interval() {
    // Independent use of rounded a=108, not feeding the inverse's output back.
    assert!((node_crossing_interval_years(108.0, 0.5, 25.0) / 27e6 - 1.0).abs() < 0.03);
}
