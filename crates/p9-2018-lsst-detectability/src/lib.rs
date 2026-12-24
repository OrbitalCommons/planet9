//! Trilling, Bellm & Malhotra (2018), On the detectability of Planet X with
//! LSST, arXiv:1804.07713v2, https://arxiv.org/abs/1804.07713.
//!
//! Scope: population selection, limiting-mass grid, and analytic motion;
//! not a rerun of minion_1016. The 2021 reference posterior and the workspace
//! Rubin footprint are explicitly later comparison models, NOT 2018 inputs.
//! Section 3 / Figure 1 uses albedo 0.5 and Earth density (5.5 g/cm^3);
//! the grid below computes brightness independently over mass 5-20 Earths,
//! perihelion 150-350 AU and aphelion 600-1600 AU, with uniform grid weights.
//! The paper says all its perihelion rectangle and most of its aphelion
//! rectangle are detectable. Grid weights are not an orbital posterior.
//! Section 2.1 supplies 63% surveyed and 96.9% cadence success; their product
//! is compared with the stated 61% full-sky coverage. The two input fractions
//! are published measurements, not independently simulated here.
//! Section 2.2 gives 30-minute pairs, a 1 arcsec separation, and ~75 AU reach.
//! Figure 1 distinguishes circular-orbit motion from eccentric limits. We
//! compute both a reflex-only approximation and the prograde circular case:
//! the latter does NOT reproduce 75 AU at 2 arcsec/hour. No parameters are fit.
//! No injection/recovery, crowded-field losses or modern Rubin forecast is made.
use p9_core::constants::{GM_SUN, PC_AU};

pub fn searchable_sky_fraction(surveyed: f64, cadence_success: f64) -> f64 {
    surveyed * cadence_success
}
/// Opposition sky speed, accounting for Earth's and the body's circular velocities.
pub fn circular_motion_arcsec_hour(distance_au: f64) -> f64 {
    assert!(distance_au > 1.0);
    GM_SUN.sqrt() * (1.0 - distance_au.sqrt().recip()) / (distance_au - 1.0) * PC_AU / 24.0
}
/// Distant-body reflex-only limit, neglecting body motion and the 1 AU offset.
pub fn reflex_reach_au(separation_arcsec: f64, gap_hours: f64) -> f64 {
    GM_SUN.sqrt() * PC_AU / 24.0 * gap_hours / separation_arcsec
}
pub fn circular_reach_au(separation_arcsec: f64, gap_hours: f64) -> f64 {
    let (mut lo, mut hi) = (1.0001, 1e6);
    for _ in 0..80 {
        let mid = (lo + hi) / 2.0;
        if circular_motion_arcsec_hour(mid) * gap_hours > separation_arcsec {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    (lo + hi) / 2.0
}

use p9_2023_lsst_strategy::{discoverable::dec_and_galactic_lat_deg, strategy::LsstStrategy};
use p9_core::analysis::photometry::{absolute_magnitude, apparent_magnitude, SOLAR_V_MINUS_R};
use p9_core::constants::EARTH_RADIUS_KM;
use p9_core::data::reference_population::generate_reference_population;
use p9_core::types::OrbitalElements;
use rand::{rngs::StdRng, SeedableRng};

/// Fraction of the BB21 reference posterior that lies in the workspace Rubin
/// footprint and is above the 2018 paper's ideal step-function r=24.5 limit.
/// Returns (footprint probability, footprint AND brightness probability).
/// Does not multiply in the paper's 96.9% cadence result.
pub fn reference_selection(n: usize, seed: u64, r_limit: f64) -> (f64, f64) {
    assert!(n > 0);
    let mut rng = StdRng::seed_from_u64(seed);
    let footprint = LsstStrategy::baseline().footprint();
    let mut sky = 0.0;
    let mut found = 0.0;
    for p in generate_reference_population(n, &mut rng) {
        let elements = OrbitalElements {
            a: p.a,
            e: p.e,
            i: p.i,
            omega: p.omega,
            omega_big: p.omega_big,
            mean_anomaly: p.mean_anomaly,
        };
        let (dec, b) = dec_and_galactic_lat_deg(&elements);
        if footprint.accepts(dec, b) {
            sky += footprint.coverage_fraction;
            if p.v_magnitude - SOLAR_V_MINUS_R <= r_limit {
                found += footprint.coverage_fraction;
            }
        }
    }
    (sky / n as f64, found / n as f64)
}
/// Figure 1 Earth-density radius scaling with section 3's fixed geometric albedo.
/// Solar V-r=0.36 assumes a neutral reflector; opposition Delta=r-1 AU.
pub fn paper_grid_magnitude(mass_earth: f64, r_au: f64) -> f64 {
    let radius = EARTH_RADIUS_KM * mass_earth.cbrt();
    apparent_magnitude(absolute_magnitude(radius, 0.5), r_au, r_au - 1.0) - SOLAR_V_MINUS_R
}
/// Uniform midpoint quadrature of the rectangular Figure 1 mass/distance region.
pub fn rectangle_detectable_fraction(r_min: f64, r_max: f64, depth: f64, steps: usize) -> f64 {
    assert!(steps > 0 && r_min > 1.0 && r_max > r_min);
    let mut detected = 0;
    for i in 0..steps {
        let mass = 5.0 + 15.0 * (i as f64 + 0.5) / steps as f64;
        for j in 0..steps {
            let r = r_min + (r_max - r_min) * (j as f64 + 0.5) / steps as f64;
            detected += usize::from(paper_grid_magnitude(mass, r) <= depth);
        }
    }
    detected as f64 / (steps * steps) as f64
}
