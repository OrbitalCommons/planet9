use nalgebra::Vector3;
use p9_2026_variable_galactic_tides::*;
#[test]
fn hessian_step_converges() {
    let p = Vector3::new(8.275, 0.7, 0.02);
    let a = hessian(p, 0.0, true, 1e-4);
    let b = hessian(p, 0.0, true, 5e-5);
    assert!((a - b).norm() / a.norm() < 1e-4);
}
#[test]
fn plane_symmetry_removes_vertical_cross_terms() {
    let g = tidal_components(Vector3::new(8.275, 0.0, 0.0), 0.0, true);
    assert!(g[4].abs() < 1e-10 && g[5].abs() < 1e-10);
}
#[test]
fn axisymmetric_plane_has_no_cross_terms() {
    let g = tidal_components(Vector3::new(8.275, 0.0, 0.0), 0.0, false);
    assert!(g[3..].iter().all(|x| x.abs() < 1e-10));
    assert!((g[0] + g[1]).abs() < 1e-6);
}
#[test]
fn trajectory_timestep_converges() {
    let a = integrate(1000.0, 0.1, true);
    let b = integrate(1000.0, 0.05, true);
    assert!((a.g3_max / b.g3_max - 1.0).abs() < 0.03);
    assert!((a.g3_min / b.g3_min - 1.0).abs() < 0.03);
}

// Numerical regressions are distinct from paper agreement: 5% for the Fig.1
// density, 20% for approximate abstract amplitudes. These tolerances are not
// fitted to turn misses into matches. Regression tolerance is 0.2%.
fn trajectory() -> &'static Tides {
    static RUN: std::sync::OnceLock<Tides> = std::sync::OnceLock::new();
    RUN.get_or_init(|| integrate(1000.0, 0.05, true))
}
fn compare(ours: f64, regression: f64, paper: f64, tolerance: f64, matches: bool) {
    assert!((ours / regression - 1.0).abs() < 0.002);
    assert_eq!((ours / paper - 1.0).abs() <= tolerance, matches);
}
#[test]
fn local_density_misses_full_model() {
    // Ratio 1.10763: local slabs and untruncated spiral potential differ.
    compare(local_density_msun_pc3(), 0.119624, 0.108, 0.05, false);
}
#[test]
fn normal_tide_variation_misses_full_model() {
    // Ratio 0.27735: reduced migration, no bar or global density solver.
    let t = trajectory();
    compare(t.g3_max / t.g3_min, 2.77347, 10.0, 0.20, false);
}
#[test]
fn radial_tide_ratio_misses_full_model() {
    // Ratio 0.75716.
    compare(trajectory().ratio_max[0], 0.378580, 0.5, 0.20, false);
}
#[test]
fn azimuthal_tide_ratio_matches_approximate_scale() {
    // Ratio 0.99484; agreement of this one scale does not validate the model.
    compare(trajectory().ratio_max[1], 0.248711, 0.25, 0.20, true);
}
#[test]
fn cross_tide_g4_misses_full_model_scale() {
    // Ratio 0.17237 against the abstract's collective ~0.1 cross-term scale.
    compare(trajectory().ratio_max[2], 0.0172371, 0.1, 0.20, false);
}
#[test]
fn cross_tide_g5_misses_full_model_scale() {
    // Ratio 0.47644 (largest cross term).
    compare(trajectory().ratio_max[3], 0.0476442, 0.1, 0.20, false);
}
#[test]
fn cross_tide_g6_misses_full_model_scale() {
    // Ratio 0.06612; not three separate exact predictions in the paper.
    compare(trajectory().ratio_max[4], 0.00661229, 0.1, 0.20, false);
}
