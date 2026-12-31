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

fn corrected() -> &'static Reconstruction {
    static RUN: std::sync::OnceLock<Reconstruction> = std::sync::OnceLock::new();
    RUN.get_or_init(|| reconstruct(0.125, Frame::Ecliptic, Method::WisdomHolman))
}
// Published comparison tolerance remains 5%, not fitted to the new outcomes.
// The regression bound 0.03 d covers the independently measured resolution
// error (Earth: 0.0071 d between .125 and .03125 d; other bodies much smaller).
macro_rules! corrected_period {
    ($name:ident,$index:expr,$expected:expr,$paper:expr,$matches:expr) => {
        #[test]
        fn $name() {
            let ours = corrected().endpoint_changes_days[$index];
            assert!((ours - $expected).abs() < if $index == 2 { 0.03 } else { 0.000005 });
            assert_eq!((ours / $paper - 1.0).abs() <= 0.05, $matches);
        }
    };
}
// Fine-resolution/published ratios .020873, .891111, .614924, .960541.
corrected_period!(
    mercury_correct_epoch_still_misses,
    0,
    0.00229601,
    0.11,
    false
);
corrected_period!(venus_correct_epoch_still_misses, 1, 0.26733325, 0.30, false);
corrected_period!(
    earth_correct_epoch_still_misses,
    2,
    19.49309672,
    31.7,
    false
);
corrected_period!(mars_correct_epoch_matches, 3, -2.97767566, -3.10, true);
#[test]
fn supplied_state_does_not_collide_at_named_date() {
    let r = corrected();
    assert!((r.closest_earth_au - 0.0186052).abs() < 0.00001);
    assert!((r.closest_day_from_start - 7402.75).abs() < 0.13);
    assert!(r.endpoint_separation_au > 0.13);
    let (times, q) = table_precision_envelope();
    assert!(times[0] < PAPER_SPAN_DAYS && times[1] > PAPER_SPAN_DAYS);
    assert!(times[1] - times[0] > 33.0);
    assert!(q[0] > 0.94 && q[1] < 0.97);
}
#[test]
#[ignore = "full encounter resolution and independent integrator comparison"]
fn paper_scale_encounter() {
    let wh = reconstruct(0.03125, Frame::Ecliptic, Method::WisdomHolman);
    let vv = reconstruct(0.03125, Frame::Ecliptic, Method::Verlet);
    println!("Fine WH {wh:?}\nFine Verlet {vv:?}");
    for (a, b) in wh
        .endpoint_changes_days
        .into_iter()
        .zip(vv.endpoint_changes_days)
    {
        assert!((a - b).abs() < 0.005);
    }
    for ((ours, paper), matches) in wh
        .endpoint_changes_days
        .into_iter()
        .zip([0.11, 0.30, 31.7, -3.10])
        .zip([false, false, false, true])
    {
        assert_eq!((ours / paper - 1.0).abs() <= 0.05, matches);
    }
    assert!((wh.closest_earth_au - vv.closest_earth_au).abs() < 0.000002);
}
