//! Headline reproduction of Iorio (2009), arXiv:0907.4514.
//!
//! Tolerances: the paper prints K to one or two figures and distances to
//! three or four, and does not state Saturn's elements or the planetary
//! masses it used. Distances scale as K^(-1/3), so they are the sharp test:
//! 1.5% covers the integer rounding of the smallest ones (67 au) and the
//! spread between mean and osculating elements.

use p9_2009_iorio_saturn::published::*;
use p9_2009_iorio_saturn::{
    candidate_gms, galactic_centre_ecliptic_deg, mass_solar_at, mond_minus_q,
    mond_transition_radius_au, saturn_mean_elements, sgr_a_tidal_parameter,
};
use p9_core::analysis::tidal::{
    direction, distance_au, lon_lat_deg, secular_rates_per_k, sky_extrema, tidal_parameter,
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

/// Eqs (19)-(34) do not hold at the Galactic Centre.
///
/// At the Galactic Centre's direction the model gives K = -1.44e-26 s^-2 for
/// the Pitjeva rate against a published +2.1e-26 (ratio -0.69): X would be
/// within 6 deg of Saturn's apsidal line and drive the perihelion forward.
/// n_X = -x (lambda = 180 deg), the substitution of eq. (11), gives the
/// published value to 0.5%; the direction the paper printed before v6 gives
/// it more closely still (see
/// `published_k_belongs_to_the_direction_printed_before_v6`).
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

/// Eqs (19)-(34) belong to the direction the paper printed before v6.
///
/// arXiv v1-v5 and the journal print the Galactic Centre as lambda = 183.15,
/// beta = -5.61 deg; v6 corrects that to 266.744, -5.407 and leaves K and
/// every distance as they were. Our F at the two directions:
///
/// * (183.15, -5.61): K = +2.10e-26 and +3.50e-26 s^-2, the published 2.1
///   and 3.5, and all ten distances of eqs (25)-(34) within 1.1%, the
///   Jupiter, brown-dwarf and Sun rows within 0.05%.
/// * (266.744, -5.407): K = -1.44e-26 s^-2, the opposite sign.
///
/// n_X = -x (lambda = 180, beta = 0) gives nearly the same K (2.09e-26).
/// The brown-dwarf and Sun rows, printed to four or five figures, sit
/// 0.01-0.02% from the pre-v6 direction and 0.07-0.08% from n_X = -x. Saturn's
/// elements are not stated in the paper, so that preference is weak; what
/// the test establishes is the sign and the two-figure K.
#[test]
fn published_k_belongs_to_the_direction_printed_before_v6() {
    let f_before = f_at(GC_ECLIPTIC_BEFORE_V6_DEG);
    let f_v6 = f_at(GC_ECLIPTIC_DEG);
    assert!(
        f_before < 0.0 && f_v6 > 0.0,
        "the correction flips the sign of F"
    );

    for (i, ((rate, sigma), dist)) in [
        (DVARPI_PITJEVA_MAS_CY, &R_GC_PITJEVA_AU),
        (DVARPI_FIENGA_MAS_CY, &R_GC_FIENGA_AU),
    ]
    .into_iter()
    .enumerate()
    {
        let k_before = tidal_parameter(rate, f_before);
        let k_v6 = tidal_parameter(rate, f_v6);
        eprintln!(
            "K: at (183.15, -5.61) {k_before:.4e}, at (266.744, -5.407) {k_v6:.4e}, published {:.1e}",
            K_GC[i].0
        );
        // Published to two figures: 2.1 and 3.5.
        assert!((k_before / K_GC[i].0 - 1.0).abs() < 0.01);
        assert!((k_v6 / K_GC[i].0 + 0.685).abs() < 0.01);
        assert_distances(k_before, sigma / rate.abs(), dist, "pre-v6 direction");

        // The brown-dwarf and Sun rows, printed to four or five figures.
        let gms = candidate_gms();
        for row in 3..5 {
            let r_before = distance_au(gms[row].1, k_before);
            let r_minus_x = distance_au(gms[row].1, tidal_parameter(rate, f_at((180.0, 0.0))));
            let off_before = (r_before / dist[row].0 - 1.0).abs();
            let off_minus_x = (r_minus_x / dist[row].0 - 1.0).abs();
            eprintln!(
                "  {}: pre-v6 {r_before:.1}, n_X = -x {r_minus_x:.1}, published {}",
                gms[row].0, dist[row].0
            );
            assert!(off_before < 3.0e-4, "{off_before}");
            assert!(off_minus_x > 2.0 * off_before);
        }
    }

    // The MOND -q of eqs (21)-(22) follows K.
    let q = mond_minus_q(tidal_parameter(DVARPI_PITJEVA_MAS_CY.0, f_before));
    assert!((q - MINUS_Q[0].0).abs() < 0.005, "-q = {q}");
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
