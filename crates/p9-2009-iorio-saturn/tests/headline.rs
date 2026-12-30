//! Headline reproduction of Iorio (2009), arXiv:0907.4514.
//!
//! Tolerances: the paper prints K to one or two figures and distances to
//! three or four, and does not state Saturn's elements or the planetary
//! masses it used. Distances scale as K^(-1/3), so they are the sharp test:
//! 1.5% covers the integer rounding of the smallest ones (67 au) and the
//! spread between mean and osculating elements.

use p9_2009_iorio_saturn::published::*;
use p9_2009_iorio_saturn::tidal::{
    direction, distance_au, lon_lat_deg, secular_rates_per_k, sky_extrema, tidal_parameter,
};
use p9_2009_iorio_saturn::{
    candidate_gms, galactic_centre_ecliptic_deg, mass_solar_at, mond_minus_q,
    mond_transition_radius_au, saturn_mean_elements, sgr_a_tidal_parameter,
};
use p9_core::coords::sky::equatorial_to_ecliptic_deg;

const DISTANCE_TOL: f64 = 0.015;

fn f_at((lon, lat): (f64, f64)) -> f64 {
    secular_rates_per_k(&saturn_mean_elements(), &direction(lon, lat)).varpi
}

fn assert_distances(k: f64, rel_sigma_rate: f64, published: &[(f64, f64); 5], label: &str) {
    for ((name, gm), (r_pub, s_pub)) in candidate_gms().iter().zip(published) {
        let r = distance_au(*gm, k);
        let ratio = r / r_pub;
        eprintln!("{label} {name}: ours {r:.1} au, published {r_pub}, ratio {ratio:.4}");
        assert!(
            (ratio - 1.0).abs() < DISTANCE_TOL,
            "{label} {name}: {r} vs {r_pub}"
        );
        // r ~ K^(-1/3), so sigma_r = r sigma_K / (3 K). Printed as integers,
        // apparently truncated (7.5 -> 7, 15.8 -> 15), hence the 1 au floor.
        // Eq. (57) is skipped: its 2789 repeats eq. (63).
        if *s_pub != 2789.0 || *r_pub != 8300.0 {
            let s = r * rel_sigma_rate / 3.0;
            assert!(
                (s - s_pub).abs() < 1.0_f64.max(DISTANCE_TOL * s_pub),
                "{label} {name}: sigma {s} vs {s_pub}"
            );
        }
    }
}

/// Eqs (36)-(43) and (52)-(57): K and distances at the paper's "maximum K"
/// direction, the pole of the ecliptic.
#[test]
fn k_max_and_distances_reproduce() {
    let f = f_at(K_MAX_DIRECTION_DEG);
    for (i, ((rate, sigma), dist)) in [
        (DVARPI_PITJEVA_MAS_CY, &R_KMAX_PITJEVA_AU),
        (DVARPI_FIENGA_MAS_CY, &R_KMAX_FIENGA_AU),
    ]
    .into_iter()
    .enumerate()
    {
        let k = tidal_parameter(rate, f);
        eprintln!("K_max: ours {k:.3e}, published {:.1e}", K_MAX[i].0);
        // Published to one figure: (4 +/- 1)e-26 and (7 +/- 5)e-26.
        assert!((k / K_MAX[i].0 - 1.0).abs() < 0.05);
        assert_distances(k, sigma / rate.abs(), dist, "K_max");
    }
}

/// Eqs (44)-(51) and (58)-(63): K and distances at the paper's "minimum K"
/// direction, in the ecliptic at right angles to Saturn's apsidal line.
#[test]
fn k_min_and_distances_reproduce() {
    let f = f_at(K_MIN_DIRECTION_DEG);
    for (i, ((rate, sigma), dist)) in [
        (DVARPI_PITJEVA_MAS_CY, &R_KMIN_PITJEVA_AU),
        (DVARPI_FIENGA_MAS_CY, &R_KMIN_FIENGA_AU),
    ]
    .into_iter()
    .enumerate()
    {
        let k = tidal_parameter(rate, f);
        eprintln!("K_min: ours {k:.3e}, published {:.1e}", K_MIN[i].0);
        assert!((k / K_MIN[i].0 - 1.0).abs() < 0.05);
        assert_distances(k, sigma / rate.abs(), dist, "K_min");
    }
}

/// The paper's "minimum K" direction is the most negative F on the sky; we
/// find it within the grid step of eqs (44)-(45).
#[test]
fn most_retrograde_direction_matches_eqs_44_45() {
    let (lo, _) = sky_extrema(&saturn_mean_elements(), 0.5);
    eprintln!(
        "most negative F at ({}, {}), published ({}, {})",
        lo.lambda_deg, lo.beta_deg, K_MIN_DIRECTION_DEG.0, K_MIN_DIRECTION_DEG.1
    );
    // F is even in n_X: fold the antipode onto the published hemisphere.
    let (lon, lat) = if (lo.lambda_deg - K_MIN_DIRECTION_DEG.0).abs() > 90.0 {
        lon_lat_deg(&-direction(lo.lambda_deg, lo.beta_deg))
    } else {
        (lo.lambda_deg, lo.beta_deg)
    };
    assert!((lon - K_MIN_DIRECTION_DEG.0).abs() <= 0.75);
    assert!((lat - K_MIN_DIRECTION_DEG.1).abs() <= 0.75);
}

/// Not in the paper: K = rate / F has no maximum. F changes sign over the
/// sky, and the pole, where the paper puts the maximum of K, is a saddle of
/// F: tilting X toward the apsidal line raises F, tilting it across lowers
/// it.
#[test]
fn pole_is_a_saddle_and_k_is_unbounded() {
    let saturn = saturn_mean_elements();
    let (lo, hi) = sky_extrema(&saturn, 1.0);
    let pole = f_at(K_MAX_DIRECTION_DEG);
    assert!(lo.f_days < 0.0 && hi.f_days > 0.0, "F changes sign");
    assert!(lo.f_days < pole && pole < hi.f_days);
    // In-plane quadrupole: F runs from -3 to +4.5 in units of eta/n, and the
    // pole sits at -1.5.
    assert!((hi.f_days / lo.f_days.abs() - 1.5).abs() < 0.01);
    assert!((pole / lo.f_days - 0.5).abs() < 0.01);

    let varpi_deg = (saturn.omega_big + saturn.omega).to_degrees();
    let along_apsides = f_at((varpi_deg, -80.0));
    let across_apsides = f_at((varpi_deg + 90.0, -80.0));
    assert!(along_apsides > pole && across_apsides < pole);
}

/// Eqs (17)-(18). The paper's own eqs (12)-(16) give a point 0.11 deg in
/// longitude and 0.21 deg in latitude from the one it prints; p9-core's
/// rotation agrees with the equations, not with the printed values.
#[test]
fn galactic_centre_ecliptic_coordinates() {
    let (lon, lat) = galactic_centre_ecliptic_deg();
    eprintln!(
        "GC: ours ({lon:.3}, {lat:.3}), published ({}, {})",
        GC_ECLIPTIC_DEG.0, GC_ECLIPTIC_DEG.1
    );
    assert!((lon - GC_ECLIPTIC_DEG.0).abs() < 0.25);
    assert!((lat - GC_ECLIPTIC_DEG.1).abs() < 0.25);
    assert!((lon - 266.852).abs() < 0.002 && (lat + 5.617).abs() < 0.002);

    let (core_lon, core_lat) = equatorial_to_ecliptic_deg(GC_RA_HOURS * 15.0, GC_DEC_DEG);
    assert!((lon - core_lon).abs() < 0.02 && (lat - core_lat).abs() < 0.02);
}

/// Eqs (19)-(34): DOES NOT REPRODUCE at the Galactic Centre.
///
/// At the Galactic Centre's direction the model gives K = -1.44e-26 s^-2 for
/// the Pitjeva rate against a published +2.1e-26 (ratio -0.69): X would be
/// within 6 deg of Saturn's apsidal line and drive the perihelion forward.
/// The published value and its distances are what the model gives for
/// n_X = -x (lambda = 180 deg), the substitution of eq. (11).
#[test]
fn galactic_centre_k_has_the_wrong_sign() {
    let gc = galactic_centre_ecliptic_deg();
    let (rate, sigma) = DVARPI_PITJEVA_MAS_CY;

    let k_gc = tidal_parameter(rate, f_at(gc));
    eprintln!(
        "K at the GC: ours {k_gc:.3e}, published {:.1e}, ratio {:.2}",
        K_GC[0].0,
        k_gc / K_GC[0].0
    );
    assert!(f_at(gc) > 0.0, "prograde for a positive mass");
    assert!((k_gc / K_GC[0].0 + 0.69).abs() < 0.02);
    assert!(mond_minus_q(k_gc) < 0.0);

    let k_x = tidal_parameter(rate, f_at((180.0, 0.0)));
    eprintln!("K for n_X = -x: ours {k_x:.3e}");
    assert!((k_x / K_GC[0].0 - 1.0).abs() < 0.03);
    assert_distances(k_x, sigma / rate.abs(), &R_GC_PITJEVA_AU, "n_X = -x");
    let (rate_f, sigma_f) = DVARPI_FIENGA_MAS_CY;
    let k_x_f = tidal_parameter(rate_f, f_at((180.0, 0.0)));
    assert!((k_x_f / K_GC[1].0 - 1.0).abs() < 0.03);
    assert_distances(k_x_f, sigma_f / rate_f.abs(), &R_GC_FIENGA_AU, "n_X = -x");
}

/// Eqs (10), (21), (22): the MOND transition radius and, for n_X = -x, the
/// quadrupole parameter -q. Published to two and one figures.
#[test]
fn mond_quadrupole_parameter() {
    let rt = mond_transition_radius_au();
    assert!((rt / MOND_RT_AU - 1.0).abs() < 1e-3, "r_t = {rt}");

    let f = f_at((180.0, 0.0));
    let q_pit = mond_minus_q(tidal_parameter(DVARPI_PITJEVA_MAS_CY.0, f));
    let q_fie = mond_minus_q(tidal_parameter(DVARPI_FIENGA_MAS_CY.0, f));
    eprintln!("-q: ours {q_pit:.3}, {q_fie:.3}; published 0.34, 0.6");
    assert!((q_pit - MINUS_Q[0].0).abs() < 0.01);
    assert!((q_fie - MINUS_Q[1].0).abs() < 0.05);
}

/// Eq. (35): Sgr A*'s tidal parameter, published to one figure.
#[test]
fn sgr_a_tidal_parameter_is_negligible() {
    let k = sgr_a_tidal_parameter();
    eprintln!("K(Sgr A*): ours {k:.3e}, published {K_SGR_A:.0e}");
    assert!((k / K_SGR_A - 1.0).abs() < 0.05);
}

/// Section 4: "if our X had a distance of about 88 kau ... our result for
/// its tidal parameter would imply a mass of 300 M_sun". Our K_min gives
/// 358 M_sun (ratio 1.19) and K_max 715; the paper does not say which K it
/// used, and 300 corresponds to K = 1.7e-26 s^-2.
#[test]
fn mass_at_nemesis_distance() {
    let k_min = tidal_parameter(DVARPI_PITJEVA_MAS_CY.0, f_at(K_MIN_DIRECTION_DEG));
    let m = mass_solar_at(k_min, NEMESIS_DISTANCE_AU);
    eprintln!(
        "mass at 88 kau: ours {m:.0} M_sun, published {MASS_AT_NEMESIS_DISTANCE_SOLAR}, ratio {:.2}",
        m / MASS_AT_NEMESIS_DISTANCE_SOLAR
    );
    assert!((m / MASS_AT_NEMESIS_DISTANCE_SOLAR - 1.19).abs() < 0.03);
}
