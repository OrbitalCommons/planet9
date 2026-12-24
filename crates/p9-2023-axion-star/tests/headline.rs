use p9_2023_axion_star::*;
#[test]
fn qcd_mass_solution() {
    // Section IV values have three significant figures; 1% allows rounded coefficients.
    let (m, _) = qcd_abundance_solution();
    assert!((m / 1.17e-6 - 1.0).abs() < 0.01);
}
#[test]
fn qcd_decay_constant_solution() {
    let (_, f) = qcd_abundance_solution();
    assert!((f / 5.11e12 - 1.0).abs() < 0.01);
}
#[test]
fn qcd_star_is_too_light() {
    let (m, f) = qcd_abundance_solution();
    assert!((maximum_mass_solar(m, f) / 5.24e-10 - 1.0).abs() < 0.01);
}
#[test]
fn alp_mass_solution() {
    let (m, _) = planet_mass_solution(5.0);
    assert!((m / 3.19e-10 - 1.0).abs() < 0.01);
}
#[test]
fn alp_decay_constant_solution() {
    let (_, f) = planet_mass_solution(5.0);
    assert!((f / 3.98e13 - 1.0).abs() < 0.01);
}
#[test]
fn alp_radius_solution() {
    let (m, f) = planet_mass_solution(5.0);
    assert!((minimum_radius_km(m, f) / 6.14e4 - 1.0).abs() < 0.01);
}
#[test]
fn frequency_is_below_radio_bands_discussed_in_paper() {
    let (m, _) = planet_mass_solution(5.0);
    // Section IV SKA-low starts at 0.05 GHz; this solution is only ~39 kHz.
    assert!(decay_photon_hz(m) < 0.05e9);
}
