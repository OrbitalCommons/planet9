use p9_2026_pulsar_orbit::*;
use p9_core::constants::{DAY_S, EARTH_MASS_SOLAR, GM_SUN};
use p9_core::types::{cartesian_to_elements, OrbitalElements};
#[test]
fn reference_acceleration() {
    let (a, _) = circular_amplitudes(15.0, 100.0);
    assert!((a / 8.9e-20 - 1.0).abs() < 0.01);
}
#[test]
fn reference_jerk() {
    let (_, j) = circular_amplitudes(15.0, 100.0);
    assert!((j / 1.8e-29 - 1.0).abs() < 0.03);
}
#[test]
fn binary_period_derivative() {
    let (a, _) = circular_amplitudes(15.0, 100.0);
    assert!((a * DAY_S / 7.7e-15 - 1.0).abs() < 0.01);
}
#[test]
fn spin_second_derivative() {
    let (_, j) = circular_amplitudes(15.0, 100.0);
    assert!((j * 200.0 / 3.5e-27 - 1.0).abs() < 0.03);
}
// Above tolerances reflect the two-digit reference scalings, not measured errors.
#[test]
fn recover_eccentric_inclined_orbit_from_three_derivatives() {
    let gm = GM_SUN * EARTH_MASS_SOLAR * 5.0;
    let elem = OrbitalElements {
        a: 500.0,
        e: 0.35,
        i: 0.4,
        omega: 1.2,
        omega_big: 2.1,
        mean_anomaly: 0.8,
    };
    let state = elem.to_state_vector(GM_SUN + gm);
    let d = derivatives(&state, gm);
    let (recovered, m) = invert(&d).unwrap();
    let out = cartesian_to_elements(&recovered, GM_SUN + m);
    assert!((m / gm - 1.0).abs() < 1e-10);
    assert!((out.a / elem.a - 1.0).abs() < 1e-10);
    assert!((out.e - elem.e).abs() < 1e-10);
    assert!((recovered.pos - state.pos).norm() < 1e-8);
    assert!((recovered.vel - state.vel).norm() < 1e-12);
}
#[test]
fn no_snap_leaves_one_parameter_family() {
    let gm = GM_SUN * EARTH_MASS_SOLAR * 5.0;
    let elem = OrbitalElements {
        a: 500.0,
        e: 0.35,
        i: 0.4,
        omega: 1.2,
        omega_big: 2.1,
        mean_anomaly: 0.8,
    };
    let d = derivatives(&elem.to_state_vector(GM_SUN + gm), gm);
    for radius in [300.0, 500.0, 700.0] {
        let (s, m) = without_snap(&d, radius);
        let other = derivatives(&s, m);
        assert!((other.acceleration - d.acceleration).norm() / d.acceleration.norm() < 1e-12);
        assert!((other.jerk - d.jerk).norm() / d.jerk.norm() < 1e-12);
        assert!((other.snap - d.snap).norm() / d.snap.norm() > 0.01);
    }
}
