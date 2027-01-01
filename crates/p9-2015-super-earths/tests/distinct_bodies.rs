//! Pairwise stirring and damping must not let a body interact with itself.
use p9_2015_super_earths::coag::{Config, Sim};
use p9_2015_super_earths::earth_mass_g;

#[test]
fn single_body_has_no_self_stirring_or_damping() {
    let mut cfg = Config::paper(125.0, 1e8, 9.0 / 8.0, 3.5);
    cfg.m0_earth =
        (4.0 / 3.0 * std::f64::consts::PI * cfg.rho * cfg.r0_cm.powi(3)) / earth_mass_g();
    cfg.e0 = 1e-4;
    cfg.collisions = false;
    let mut sim = Sim::new(cfg);
    let before = sim.batches()[0];
    assert!((before.1 - 1.0).abs() < 1e-12, "{before:?}");
    sim.run_until(1e9);
    let after = sim.batches()[0];
    assert!(
        (after.3 / before.3 - 1.0).abs() < 1e-12,
        "before={before:?}, after={after:?}"
    );
    assert!(
        (after.4 / before.4 - 1.0).abs() < 1e-12,
        "before={before:?}, after={after:?}"
    );
}

#[test]
fn two_bodies_in_one_bin_still_interact() {
    let mut cfg = Config::paper(125.0, 1e8, 9.0 / 8.0, 3.5);
    cfg.m0_earth =
        2.0 * (4.0 / 3.0 * std::f64::consts::PI * cfg.rho * cfg.r0_cm.powi(3)) / earth_mass_g();
    cfg.e0 = 1e-4;
    cfg.collisions = false;
    let mut sim = Sim::new(cfg);
    let before = sim.batches()[0];
    assert!((before.1 - 2.0).abs() < 1e-12, "{before:?}");
    sim.run_until(1e9);
    let after = sim.batches()[0];
    assert!(
        after.3 > before.3,
        "distinct partners must still stir: {after:?}"
    );
    assert!(
        after.4 > before.4,
        "distinct partners must still stir: {after:?}"
    );
}
