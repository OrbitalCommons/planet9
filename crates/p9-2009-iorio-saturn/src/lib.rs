//! Reproduction of Iorio (2009), "The perihelion precession of Saturn, planet
//! X/Nemesis and MOND" (arXiv:0907.4514; The Open Astronomy Journal 3, 1,
//! 2010).
//!
//! # What the paper does
//!
//! Two ephemeris teams had reported a retrograde correction to Saturn's
//! perihelion rate from Cassini ranging: eq. (1) `-6 +/- 2 mas/cy` (Pitjeva,
//! EPM) and eq. (2) `-10 +/- 8 mas/cy` (Fienga et al., INPOP). The paper
//! attributes it to the tidal field of a distant point mass X,
//! `A = -K r + 3 K (r . n_X) n_X` with `K = G M_X / r_X^3` (eqs 3-4), averages
//! the Gauss equations over Saturn's orbit to get `<d varpi/dt> = K F(lambda_X,
//! beta_X)` (eq. 8), and reads off K, and from K the distance of X for five
//! masses, in three directions: the Galactic Centre, the direction where K is
//! largest and the direction where it is smallest.
//!
//! # Headline numbers (all from the paper)
//!
//! | quantity | published | where |
//! |---|---|---|
//! | Galactic Centre, ecliptic | lambda 266.744 deg, beta -5.407 deg (v6); 183.15, -5.61 (v1-v5 and the journal) | eqs 17-18 |
//! | K, X toward the Galactic Centre | (2.1 +/- 0.6)e-26 s^-2 (Pitjeva), (3.5 +/- 2.8)e-26 (Fienga) | eqs 19-20 |
//! | MOND quadrupole -q | 0.34 +/- 0.10, 0.6 +/- 0.4 | eqs 21-22 |
//! | MOND transition radius | 6.833 kau | eq. 10 |
//! | K_max, X at lambda 18.3, beta -89.9 | (4 +/- 1)e-26 s^-2 (Pitjeva), (7 +/- 5)e-26 (Fienga) | eqs 36-38, 52 |
//! | K_min, X at lambda 182.8, beta 1.7 | (2.0 +/- 0.7)e-26 s^-2 (Pitjeva), (3.5 +/- 2.7)e-26 (Fienga) | eqs 44-46, 58 |
//! | distance of a Mars / Earth / Jupiter / 80 M_J / Sun mass | 67-84 au, 141-178 au, 0.97-1.22 kau, 4.2-5.3 kau, 9.8-12.4 kau (Pitjeva) | eqs 25-34, 39-43, 47-51, 53-63 |
//! | K of Sgr A* | 3e-35 s^-2 | eq. 35 |
//! | mass X would need at Nemesis's 88 kau | 300 M_sun | Section 4 |
//!
//! All of them are in [`published`].
//!
//! # What reproduces and what does not
//!
//! * The two K values and the ten Pitjeva and ten Fienga distances at the
//!   paper's "maximum" and "minimum" directions reproduce to about a percent,
//!   as do the transition radius, the Sgr A* tidal parameter, the Galactic
//!   Centre's ecliptic coordinates and the 300 M_sun figure. The node formula
//!   eq. (64) agrees with a quadrature of eq. (7) to 1e-9.
//! * **The Galactic Centre row was computed for a direction that is not the
//!   Galactic Centre.** arXiv v1-v5 and the journal print eqs (17)-(18) as
//!   `lambda_GC = 183.15 deg, beta_GC = -5.61 deg` and continue "The GC
//!   longitude and latitude yield for the tidal parameter K ... K_Pit = (2.1
//!   +/- 0.6)e-26 s^-2". arXiv v6 (12 Jan 2011, comment "Typos in eq. (17)
//!   and eq. (18) corrected") replaces the direction with 266.744, -5.407 deg
//!   and changes nothing else: K, `-q` and the ten distances of eqs (19)-(34)
//!   are identical in every version. Our orbit-averaged F gives
//!
//!   | direction | K, Pitjeva | K, Fienga | published |
//!   |---|---|---|---|
//!   | 183.15, -5.61 (v1-v5, journal) | +2.098e-26 | +3.496e-26 | 2.1e-26, 3.5e-26 |
//!   | 266.744, -5.407 (v6) | -1.435e-26 | -2.391e-26 | 2.1e-26, 3.5e-26 |
//!
//!   and at the first direction the solar-mass distances are 12363 and 10428
//!   au against the published 12366 and 10430. So the published K, `-q` and
//!   distances belong to the direction printed before v6, and v6 corrected
//!   the coordinates without recomputing what depends on them. At the
//!   corrected direction (and at the 266.85, -5.62 deg that eqs (12)-(16)
//!   give) the perturber lies within 6 degrees of Saturn's apsidal line
//!   (perihelion at 92.6 deg), where a tidal stretch drives the perihelion
//!   *forward*: F > 0, so a retrograde correction needs K < 0 and no
//!   positive mass (and no MOND `-q > 0`) produces it. The text's "GC is
//!   approximately directed in the opposite direction of the ICRF x axis"
//!   and the substitution `n_X -> -x` of eq. (11) survive in v6 although
//!   they are true only of the first direction: by eqs (15)-(16) the Galactic
//!   Centre's x component is -0.054 and its y component -0.99. `n_X = -x`
//!   (lambda = 180 deg, beta = 0) gives K = 2.09e-26, also 2.1 to two
//!   figures; the four-figure distances sit 0.02% from the pre-v6 direction
//!   and 0.07% from `n_X = -x`, a weak preference because the paper does not
//!   state Saturn's elements. We do not know how 183.15 deg arose.
//!   Sources read: arXiv:0907.4514 v1, v5, v6 and the journal PDF
//!   (<https://benthamopenarchives.com/contents/pdf/TOAAJ/TOAAJ-3-1.pdf>);
//!   v2-v4 were not opened here.
//! * **"Maximum" and "minimum" are not the extrema of K over the sky.** F
//!   changes sign (it is `-(3 eta / 2n)(2 - 5 cos^2 phi)` for an in-plane
//!   perturber at angle phi from the perihelion), so K = rate / F is unbounded
//!   near the F = 0 curve and negative beyond it. The paper's "minimum" is the
//!   most negative F, which we find where the paper does. Its "maximum" is the
//!   pole of the ecliptic, 2.5 degrees from the pole of Saturn's orbit, which
//!   is a saddle of F.
//! * The Galactic Centre's printed ecliptic coordinates are 0.11 and 0.21
//!   degrees from what the paper's own eqs (12)-(16) give, and the 300 M_sun
//!   of Section 4 is 358 M_sun with our K_min (ratio 1.19).
//!
//! # Inputs the paper does not state
//!
//! Saturn's elements are not given. We use the JPL mean elements at J2000
//! ([`saturn_mean_elements`]). Masses are p9-core's; the Mars and Earth rows
//! come out 0.3-1.2% above the published integers, the Jupiter, brown-dwarf
//! and Sun rows within 0.1%.

use p9_core::analysis::tidal::tidal_parameter_of;
use p9_core::constants::{
    AU_M, DAY_S, DEG2RAD, EARTH_MASS_SOLAR, GM_MARS, GM_SUN, MASS_JUPITER_SOLAR, PC_AU, RAD2DEG,
};
use p9_core::types::OrbitalElements;

/// Saturn's mean Keplerian elements at J2000, mean ecliptic and equinox of
/// J2000: JPL "Approximate Positions of the Planets", Table 1 (1800-2050),
/// <https://ssd.jpl.nasa.gov/planets/approx_pos.html>:
/// a = 9.53667594 au, e = 0.05386179, I = 2.48599187 deg, long. peri. =
/// 92.59887831 deg, long. node = 113.66242448 deg.
pub fn saturn_mean_elements() -> OrbitalElements {
    let node_deg = 113.662_424_48;
    let varpi_deg = 92.598_878_31;
    OrbitalElements {
        a: 9.536_675_94,
        e: 0.053_861_79,
        i: 2.485_991_87 * DEG2RAD,
        omega_big: node_deg * DEG2RAD,
        omega: (varpi_deg - node_deg).rem_euclid(360.0) * DEG2RAD,
        mean_anomaly: 0.0,
    }
}

/// The five masses the paper places at the inferred distance, as
/// gravitational parameters in AU^3/day^2: Mars, Earth, Jupiter, an 80 M_J
/// brown dwarf, the Sun.
pub fn candidate_gms() -> [(&'static str, f64); 5] {
    [
        ("Mars", GM_MARS),
        ("Earth", GM_SUN * EARTH_MASS_SOLAR),
        ("Jupiter", GM_SUN * MASS_JUPITER_SOLAR),
        ("80 M_J", GM_SUN * MASS_JUPITER_SOLAR * 80.0),
        ("Sun", GM_SUN),
    ]
}

/// Ecliptic longitude and latitude (degrees) of the Galactic Centre from the
/// paper's eqs (12)-(16): Sgr A* at alpha = 17h 45m 40.045s, delta =
/// -29d 0' 28.1", obliquity 23.43 deg.
pub fn galactic_centre_ecliptic_deg() -> (f64, f64) {
    let alpha = published::GC_RA_HOURS * 15.0 * DEG2RAD;
    let delta = published::GC_DEC_DEG * DEG2RAD;
    let eps = published::OBLIQUITY_DEG * DEG2RAD;
    let sin_beta = eps.cos() * delta.sin() - alpha.sin() * delta.cos() * eps.sin();
    let x = alpha.cos() * delta.cos();
    let y = eps.sin() * delta.sin() + alpha.sin() * delta.cos() * eps.cos();
    (
        (y.atan2(x) * RAD2DEG).rem_euclid(360.0),
        sin_beta.asin() * RAD2DEG,
    )
}

/// MOND transition radius `r_t = sqrt(G M_sun / A_0)` in AU, eq. (10).
pub fn mond_transition_radius_au() -> f64 {
    let gm_sun_si = GM_SUN * AU_M.powi(3) / (DAY_S * DAY_S);
    (gm_sun_si / published::MOND_A0_M_S2).sqrt() / AU_M
}

/// MOND external-field quadrupole parameter `-q` equivalent to a tidal
/// parameter `k_si` (s^-2): eq. (10), `K = -q A_0 / (2 r_t)`.
pub fn mond_minus_q(k_si: f64) -> f64 {
    2.0 * k_si * mond_transition_radius_au() * AU_M / published::MOND_A0_M_S2
}

/// Tidal parameter (s^-2) of Sgr A* at the Sun, eq. (35): 4e6 M_sun at
/// 8.5 kpc.
pub fn sgr_a_tidal_parameter() -> f64 {
    tidal_parameter_of(
        GM_SUN * published::SGR_A_MASS_SOLAR,
        published::SGR_A_DISTANCE_KPC * 1.0e3 * PC_AU,
    )
}

/// Mass (solar masses) a body at `r_au` needs to have tidal parameter
/// `k_si` (s^-2).
pub fn mass_solar_at(k_si: f64, r_au: f64) -> f64 {
    k_si * DAY_S * DAY_S * r_au.powi(3) / GM_SUN
}

/// Numbers printed in arXiv:0907.4514v6, with the equation each comes from.
/// Only eqs (17)-(18) differ between versions; both readings are here.
pub mod published {
    /// Eq. (1): Pitjeva's correction to Saturn's perihelion rate, mas/cy
    /// (value, 1-sigma).
    pub const DVARPI_PITJEVA_MAS_CY: (f64, f64) = (-6.0, 2.0);
    /// Eq. (2): Fienga et al.'s correction, mas/cy.
    pub const DVARPI_FIENGA_MAS_CY: (f64, f64) = (-10.0, 8.0);

    /// Eq. (12): right ascension of Sgr A*, hours (17h 45m 40.045s).
    pub const GC_RA_HOURS: f64 = 17.0 + 45.0 / 60.0 + 40.045 / 3600.0;
    /// Eq. (13): declination of Sgr A*, degrees (-29d 0' 28.1").
    pub const GC_DEC_DEG: f64 = -(29.0 + 0.0 / 60.0 + 28.1 / 3600.0);
    /// Obliquity used with eqs (14)-(16), degrees.
    pub const OBLIQUITY_DEG: f64 = 23.43;
    /// Eqs (17)-(18): the Galactic Centre in ecliptic coordinates, degrees.
    pub const GC_ECLIPTIC_DEG: (f64, f64) = (266.744, -5.407);
    /// Eqs (17)-(18) as printed in arXiv v1-v5 (eqs 15-16 in v1) and in the
    /// journal (The Open Astronomy Journal 3, 1): "lambda_GC = 183.15 deg,
    /// beta_GC = -5.61 deg". v6 (12 Jan 2011, "Typos in eq. (17) and eq. (18)
    /// corrected") replaced them with [`GC_ECLIPTIC_DEG`] and changed no
    /// other number.
    pub const GC_ECLIPTIC_BEFORE_V6_DEG: (f64, f64) = (183.15, -5.61);

    /// Eq. (10): MOND acceleration scale, m/s^2.
    pub const MOND_A0_M_S2: f64 = 1.27e-10;
    /// Eq. (10): MOND transition radius, AU.
    pub const MOND_RT_AU: f64 = 6833.0;
    /// Eqs (21)-(22): `-q` from the Pitjeva and Fienga rates.
    pub const MINUS_Q: [(f64, f64); 2] = [(0.34, 0.10), (0.6, 0.4)];

    /// Eqs (19)-(20): K toward the Galactic Centre, s^-2 (Pitjeva, Fienga).
    pub const K_GC: [(f64, f64); 2] = [(2.1e-26, 0.6e-26), (3.5e-26, 2.8e-26)];
    /// Eqs (36)-(37): direction of the paper's maximum K, degrees.
    pub const K_MAX_DIRECTION_DEG: (f64, f64) = (18.3, -89.9);
    /// Eqs (38), (52): maximum K, s^-2 (Pitjeva, Fienga).
    pub const K_MAX: [(f64, f64); 2] = [(4.0e-26, 1.0e-26), (7.0e-26, 5.0e-26)];
    /// Eqs (44)-(45): direction of the paper's minimum K, degrees.
    pub const K_MIN_DIRECTION_DEG: (f64, f64) = (182.8, 1.7);
    /// Eqs (46), (58): minimum K, s^-2 (Pitjeva, Fienga).
    pub const K_MIN: [(f64, f64); 2] = [(2.0e-26, 0.7e-26), (3.5e-26, 2.7e-26)];

    /// Distances in AU (value, 1-sigma) for a Mars, Earth, Jupiter, 80 M_J
    /// and solar mass. Eqs (25), (27), (29), (31), (33): Galactic Centre,
    /// Pitjeva.
    pub const R_GC_PITJEVA_AU: [(f64, f64); 5] = [
        (84.0, 9.0),
        (178.0, 20.0),
        (1218.0, 135.0),
        (5246.0, 583.0),
        (12366.0, 1374.0),
    ];
    /// Eqs (26), (28), (30), (32), (34): Galactic Centre, Fienga.
    pub const R_GC_FIENGA_AU: [(f64, f64); 5] = [
        (71.0, 19.0),
        (150.0, 40.0),
        (1027.0, 274.0),
        (4425.0, 1180.0),
        (10430.0, 2781.0),
    ];
    /// Eqs (39)-(43): maximum K, Pitjeva.
    pub const R_KMAX_PITJEVA_AU: [(f64, f64); 5] = [
        (67.0, 7.0),
        (141.0, 15.0),
        (969.0, 107.0),
        (4175.0, 463.0),
        (9841.0, 1093.0),
    ];
    /// Eqs (47)-(51): minimum K, Pitjeva.
    pub const R_KMIN_PITJEVA_AU: [(f64, f64); 5] = [
        (84.0, 9.0),
        (178.0, 19.0),
        (1220.0, 135.0),
        (5261.0, 584.0),
        (12400.0, 1377.0),
    ];
    /// Eqs (53)-(57): maximum K, Fienga. The 2789 AU uncertainty on the
    /// solar-mass row (eq. 57) repeats eq. (63)'s; the other rows have
    /// sigma/r = 0.267, which gives 2213 AU.
    pub const R_KMAX_FIENGA_AU: [(f64, f64); 5] = [
        (57.0, 15.0),
        (120.0, 32.0),
        (817.0, 218.0),
        (3521.0, 939.0),
        (8300.0, 2789.0),
    ];
    /// Eqs (59)-(63): minimum K, Fienga.
    pub const R_KMIN_FIENGA_AU: [(f64, f64); 5] = [
        (72.0, 19.0),
        (151.0, 40.0),
        (1030.0, 274.0),
        (4437.0, 1183.0),
        (10459.0, 2789.0),
    ];

    /// Eq. (35) inputs: mass of Sgr A* (solar masses) and its distance (kpc).
    pub const SGR_A_MASS_SOLAR: f64 = 4.0e6;
    pub const SGR_A_DISTANCE_KPC: f64 = 8.5;
    /// Eq. (35): tidal parameter of Sgr A*, s^-2.
    pub const K_SGR_A: f64 = 3.0e-35;

    /// Section 4 and footnote 4: Nemesis's predicted distance, AU, and the
    /// mass X would need there, solar masses.
    pub const NEMESIS_DISTANCE_AU: f64 = 88_000.0;
    pub const MASS_AT_NEMESIS_DISTANCE_SOLAR: f64 = 300.0;
}
