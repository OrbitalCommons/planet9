use p9_2017_planet_x_audit::*;
#[test]
fn inferred_semimajor_axis() {
    let (a, _, _) = inferred_orbit();
    assert!((a / 234.9 - 1.0).abs() < 0.001);
}
#[test]
fn inferred_eccentricity() {
    let (_, e, _) = inferred_orbit();
    assert!((e - 0.996).abs() < 0.0005);
}
#[test]
fn inferred_perihelion_speed() {
    let (_, _, v) = inferred_orbit();
    assert!((v - 42.1).abs() < 0.1);
}
// Tolerances follow the paper's rounding (and its low-precision constants).
#[test]
fn table_two_defines_a_bound_orbit() {
    let e = table_elements();
    assert!(e.e < 1.0 && e.a > 0.0);
}
#[test]
fn dynamical_experiment_is_resolved() {
    let a = experiment(0.5);
    let b = experiment(0.25);
    for (x, y) in a.period_changes_days.into_iter().zip(b.period_changes_days) {
        assert!((x - y).abs() < 0.00005, "{a:?} vs {b:?}");
    }
    assert!((a.closest_earth_au - b.closest_earth_au).abs() < 0.00001);
}

#[test]
fn rounded_table_state_misses_nominal_period() {
    use p9_core::constants::{GM_JUPITER, GM_SUN, YEAR_DAYS};
    use std::f64::consts::TAU;
    let period = TAU * (table_elements().a.powi(3) / (GM_SUN + GM_JUPITER)).sqrt() / YEAR_DAYS;
    // Ratio 0.989988, outside 0.1% nominal-period tolerance. The rounded
    // near-parabolic state is energy-sensitive; do not retune its velocity.
    assert!((period / 3563.955531 - 1.0).abs() < 1e-6);
    assert!((period / 3600.0 - 1.0).abs() > 0.001);
}
fn encounter() -> &'static Encounter {
    static RUN: std::sync::OnceLock<Encounter> = std::sync::OnceLock::new();
    RUN.get_or_init(|| experiment(0.25))
}
// Table3 comparisons are explicitly NOT a reconstruction of its collision
// geometry. All miss 5%; regression tolerance 5e-5 d is checked by step halving.
macro_rules! period_miss {
    ($name:ident, $index:expr, $expected:expr, $paper:expr) => {
        #[test]
        fn $name() {
            let ours = encounter().period_changes_days[$index];
            assert!((ours - $expected).abs() < 0.00005);
            assert!((ours / $paper - 1.0).abs() > 0.05);
        }
    };
}
// Ours/published ratios: -0.001364, -0.015796, -0.001266, -0.247539.
period_miss!(mercury_period_change_misses_table, 0, -0.000150081, 0.11);
period_miss!(venus_period_change_misses_table, 1, -0.004738885, 0.30);
period_miss!(earth_period_change_misses_table, 2, -0.040142626, 31.7);
period_miss!(mars_period_change_misses_table, 3, 0.767372223, -3.10);
