//! Headline reproduction of Iorio (2009), arXiv:0904.1562.

use approx::assert_relative_eq;
use nalgebra::Vector3;
use p9_2009_iorio_tidal::bounds::{
    ecliptic_profile, implied_rate, min_distance_au, peak_longitudes, pulsar_distance_au,
    sky_fraction_below, sky_map, Allowance, MAS_PER_CY,
};
use p9_2009_iorio_tidal::precession::{direction, PerihelionResponse};
use p9_2009_iorio_tidal::reference::{mars, CANDIDATES, PEAK_LONGITUDES_DEG};
use p9_core::constants::{GM_SUN, TWO_PI};
use p9_core::types::{cartesian_to_elements, elements_to_cartesian, StateVector};
use std::f64::consts::{FRAC_PI_2, PI};

fn pole_coefficient() -> f64 {
    PerihelionResponse::new(&mars()).coefficient(&direction(0.0, FRAC_PI_2))
}

fn wrap(angle: f64) -> f64 {
    (angle + PI).rem_euclid(TWO_PI) - PI
}

#[test]
fn table_2_z_axis_distances() {
    // Ours are 0.947-0.953 of the published values for all six masses. The
    // common factor is equivalent to a smaller allowed precession on the z axis
    // (see `table_2_implies_a_smaller_allowance`), so assert the ratio found.
    let k = Allowance::mars().k_max(pole_coefficient());
    for c in CANDIDATES {
        let ratio = min_distance_au(c.gm, k) / c.z_axis_au;
        assert!((0.94..0.96).contains(&ratio), "{}: {ratio}", c.label);
    }
}

#[test]
fn table_2_implies_a_smaller_allowance() {
    // Inverting Table 2 gives 0.34 mas/cy for every mass, where Table 1 allows
    // 0.4. The paper does not state its number. The 2% spread covers the
    // rounding of 70 AU, which is 2% in the cube.
    for c in CANDIDATES {
        let rate = implied_rate(c.gm, c.z_axis_au, pole_coefficient()) / MAS_PER_CY;
        assert_relative_eq!(rate, -0.340, max_relative = 0.02);
    }
}

#[test]
fn upper_distances_in_the_ecliptic() {
    // 2%: the published ends are rounded, and read off a sampled surface.
    let response = PerihelionResponse::new(&mars());
    for c in CANDIDATES {
        let peak = ecliptic_profile(&response, &Allowance::mars(), c.gm)
            .into_iter()
            .fold(0.0, f64::max);
        assert_relative_eq!(peak, c.upper_au, max_relative = 0.02);
    }
}

#[test]
fn ecliptic_peak_longitudes() {
    // Published "about" 0, 60, 150, 250 and 345 deg. A quadratic form has four
    // peaks, so the pair 345 and 0 corresponds to one of ours, at 336 deg.
    // 10 deg covers readings quoted to the nearest 5-10 deg from a plot.
    let response = PerihelionResponse::new(&mars());
    let profile = ecliptic_profile(&response, &Allowance::mars(), CANDIDATES[0].gm);
    let peaks = peak_longitudes(&profile);
    assert_eq!(peaks.len(), 4, "{peaks:?}");
    for peak in peaks {
        let nearest = PEAK_LONGITUDES_DEG
            .iter()
            .map(|p| wrap((peak as f64 - p).to_radians()).abs().to_degrees())
            .fold(f64::INFINITY, f64::min);
        assert!(nearest <= 10.0, "peak at {peak} deg is {nearest} deg off");
    }
}

#[test]
fn the_20_au_floor_depends_on_sampling() {
    // The paper finds 20 AU for a Mars mass "for just a few positions". The
    // coefficient changes sign, so there is no floor: finer sampling finds
    // ever smaller distances, while the area below 20 AU stays near 1.3%.
    let response = PerihelionResponse::new(&mars());
    let allowance = Allowance::mars();
    let smallest = |step: f64| {
        sky_map(&response, &allowance, CANDIDATES[0].gm, step)
            .iter()
            .map(|m| m.2)
            .fold(f64::INFINITY, f64::min)
    };
    assert!(smallest(10.0) > 10.0);
    assert!(smallest(1.0) < 2.0);
    let fine = sky_map(&response, &allowance, CANDIDATES[0].gm, 0.5);
    let fraction = sky_fraction_below(&fine, 20.0);
    assert!((0.010..0.017).contains(&fraction), "{fraction}");
}

#[test]
fn table_3_pulsar_distances() {
    // Earth, Jupiter and the Sun agree to the published rounding (2%). The
    // stated limit gives 1.26 AU for a Mars mass, not the printed 1.4.
    for c in CANDIDATES {
        let Some(published) = c.pulsar_au else {
            continue;
        };
        let ours = pulsar_distance_au(c.gm);
        if c.label == "Mars" {
            assert_relative_eq!(ours, 1.26, max_relative = 0.01);
        } else {
            assert_relative_eq!(ours, published, max_relative = 0.02);
        }
    }
}

#[test]
fn hooke_term_matches_eq_20() {
    let orbit = mars();
    let expected = -1.5 * (1.0 - orbit.e * orbit.e).sqrt() / orbit.mean_motion(GM_SUN);
    assert_relative_eq!(
        PerihelionResponse::new(&orbit).hooke,
        expected,
        max_relative = 1e-10
    );
}

#[test]
fn eq_37_has_the_opposite_sign_on_cos_2_omega() {
    // For X on the z axis the in-plane part of the rate is
    // (9/4) sqrt(1-e^2) sin^2 I (1 - (5/3) cos 2w) / n; the paper prints "+".
    // The node term of eq. (18), with dOmega/dt averaged, is the rest.
    let orbit = mars();
    let n = orbit.mean_motion(GM_SUN);
    let (e2, sin2_i) = (orbit.e * orbit.e, orbit.i.sin().powi(2));
    let s = (1.0 - e2).sqrt();
    let cos_2w = (2.0 * orbit.omega).cos();
    let eq_37 = |sign: f64| 2.25 * s * sin2_i / n * (1.0 + sign * 5.0 / 3.0 * cos_2w);
    let node_rate = 1.5 * orbit.i.cos() * (1.0 + 1.5 * e2 - 2.5 * e2 * cos_2w) / (n * s);
    let node_term = 2.0 * (orbit.i / 2.0).sin().powi(2) * node_rate;

    let response = PerihelionResponse::new(&orbit);
    let along_z = response.tensor[(2, 2)];
    assert_relative_eq!(along_z, eq_37(-1.0) + node_term, max_relative = 1e-8);
    assert!((along_z - eq_37(1.0) - node_term).abs() > 0.5 * along_z.abs());
}

/// Perihelion advance over one revolution from integrating eq. (5) directly.
fn integrated_advance(k: f64, n_x: &Vector3<f64>) -> f64 {
    const STEPS: usize = 4000;
    let orbit = mars();
    let start = elements_to_cartesian(&orbit, GM_SUN);
    let h = TWO_PI / orbit.mean_motion(GM_SUN) / STEPS as f64;
    let accel =
        |r: &Vector3<f64>| -r * (GM_SUN / r.norm().powi(3)) - r * k + n_x * (3.0 * k * r.dot(n_x));
    let (mut r, mut v) = (start.pos, start.vel);
    for _ in 0..STEPS {
        let (r1, a1) = (v, accel(&r));
        let (r2, a2) = (v + a1 * (h / 2.0), accel(&(r + r1 * (h / 2.0))));
        let (r3, a3) = (v + a2 * (h / 2.0), accel(&(r + r2 * (h / 2.0))));
        let (r4, a4) = (v + a3 * h, accel(&(r + r3 * h)));
        r += (r1 + r2 * 2.0 + r3 * 2.0 + r4) * (h / 6.0);
        v += (a1 + a2 * 2.0 + a3 * 2.0 + a4) * (h / 6.0);
    }
    let end = cartesian_to_elements(&StateVector::new(r, v), GM_SUN);
    wrap(end.longitude_of_perihelion() - orbit.longitude_of_perihelion())
}

#[test]
fn averaged_rate_matches_direct_integration() {
    // K = 1e-6 n^2 keeps second-order terms near 1e-5 of the advance.
    let orbit = mars();
    let n = orbit.mean_motion(GM_SUN);
    let k = 1e-6 * n * n;
    let response = PerihelionResponse::new(&orbit);
    for (lon, lat) in [(0.0, FRAC_PI_2), (0.4, 0.0), (1.2, 0.3), (4.0, -0.9)] {
        let n_x = direction(lon, lat);
        let predicted = k * response.coefficient(&n_x) * TWO_PI / n;
        assert_relative_eq!(integrated_advance(k, &n_x), predicted, max_relative = 1e-3);
    }
}

/// Table 2 says Eqs. 20/37 and Table 1 produced its polar limits. Even their
/// literal printed coefficient cannot give 147 AU for Earth from 0.4, 0.5,
/// or 0.6 mas/cy. The physical sign correction moves d by only 0.164%.
#[test]
fn printed_polar_equations_do_not_explain_table_two_normalization() {
    let orbit = mars();
    let n = orbit.mean_motion(GM_SUN);
    let s = (1.0 - orbit.e * orbit.e).sqrt();
    let printed = -1.5 * s / n
        + 2.25 * s * orbit.i.sin().powi(2) / n * (1.0 + 5.0 / 3.0 * (2.0 * orbit.omega).cos());
    let body = CANDIDATES[1];
    for allowance in [0.4, 0.5, 0.6] {
        let d = min_distance_au(body.gm, allowance * MAS_PER_CY / printed.abs());
        assert!(
            d < body.z_axis_au - 0.5,
            "not within Table 2 integer rounding: {d}"
        );
    }
    let printed_d = min_distance_au(body.gm, 0.4 * MAS_PER_CY / printed.abs());
    let physical_d = min_distance_au(body.gm, Allowance::mars().k_max(pole_coefficient()));
    assert!((printed_d / physical_d - 1.0).abs() < 0.002);
}
