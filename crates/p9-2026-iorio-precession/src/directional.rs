//! Iorio (2026), arXiv:2602.00802, Table 1 and Fig. 4.
//!
//! Apply all four fixed-direction tidal rates to the paper's two sky bands.
//! Bounds are ten times the EPM2017 formal uncertainties (paper §4), not the
//! legacy crate's single representative perihelion allowance. Saturn is the
//! core DE440 J2000 state, rotated to ICRF; exact paper state is unprinted.

use p9_core::analysis::tidal::{direction, OrbitSamples};
use p9_core::constants::{EARTH_MASS_SOLAR, GM_SUN, RAD2DEG};
use p9_core::coords::sky::ecliptic_to_equatorial_matrix;
use p9_core::initial_conditions::planets::saturn_j2000;
use p9_core::types::{cartesian_to_elements, StateVector};
use p9_core::units::DAYS_PER_CENTURY;
use serde::Serialize;

/// Table 1: e, I, Omega, varpi, in mas/cy. For e this is the dimensionless
/// eccentricity rate expressed in the same angular-unit convention as the paper.
pub const FORMAL_ERRORS_MAS_CY: [f64; 4] = [0.0023, 0.063, 1.806, 0.067];
pub const ERROR_INFLATION: f64 = 10.0;
pub const MASSES_EARTH: [f64; 2] = [4.9, 8.4];

#[derive(Debug, Clone, Copy, Serialize)]
pub struct SkyRegion {
    pub name: &'static str,
    pub ra_deg: [f64; 2],
    pub dec_deg: [f64; 2],
    /// Approximate distance summaries in §4, light/heavy cases; comparison only.
    pub published_min_au: [f64; 2],
}

/// §4 / Fig. 4 upper and middle rows. No orbital phase or inclination prior
/// is silently applied in addition to these explicit RA/declination windows.
pub const REGIONS: [SkyRegion; 2] = [
    SkyRegion {
        name: "Brown–Batygin sky band",
        ra_deg: [0.0, 360.0],
        dec_deg: [-12.0, 12.0],
        published_min_au: [560.0, 670.0],
    },
    SkyRegion {
        name: "Holman–Payne sky band",
        ra_deg: [20.0, 60.0],
        dec_deg: [-35.0, 5.0],
        published_min_au: [600.0, 700.0],
    },
];

pub struct SaturnConstraints {
    samples: OrbitSamples,
}

impl Default for SaturnConstraints {
    fn default() -> Self {
        let state = saturn_j2000().state;
        let rotation = ecliptic_to_equatorial_matrix();
        let equatorial = StateVector::new(rotation * state.pos, rotation * state.vel);
        Self {
            samples: OrbitSamples::new(&cartesian_to_elements(&equatorial, GM_SUN)),
        }
    }
}

impl SaturnConstraints {
    /// All four rates, ordered e/I/node/perihelion, in the paper's mas/cy units.
    pub fn rates_mas_cy(
        &self,
        mass_earth: f64,
        distance_au: f64,
        ra_deg: f64,
        dec_deg: f64,
    ) -> [f64; 4] {
        // `direction` is a spherical unit vector; here both it and Saturn's
        // orbit are equatorial, as required by the Fig. 4 caption.
        let c = self.samples.rates_per_k(&direction(ra_deg, dec_deg));
        let scale = GM_SUN * EARTH_MASS_SOLAR * mass_earth / distance_au.powi(3)
            * RAD2DEG
            * 3_600_000.0
            * DAYS_PER_CENTURY;
        [c.eccentricity, c.inclination, c.node, c.varpi].map(|v| v * scale)
    }

    /// Smallest distance satisfying every absolute rate limit. Since each
    /// rate is proportional to m/r^3, inversion is exact for a fixed direction.
    pub fn minimum_distance_au(&self, mass_earth: f64, ra_deg: f64, dec_deg: f64) -> f64 {
        let at_one_au = self.rates_mas_cy(mass_earth, 1.0, ra_deg, dec_deg);
        at_one_au
            .iter()
            .zip(FORMAL_ERRORS_MAS_CY)
            .map(|(rate, error)| rate.abs() / (ERROR_INFLATION * error))
            .fold(0.0_f64, f64::max)
            .cbrt()
    }
}

#[derive(Debug, Clone, Copy, Serialize)]
pub struct Minimum {
    pub distance_au: f64,
    pub ra_deg: f64,
    pub dec_deg: f64,
}

#[derive(Serialize)]
pub struct RegionScan {
    pub region: SkyRegion,
    pub step_deg: f64,
    pub ra_deg: Vec<f64>,
    /// At each RA choose the least restrictive declination in this band.
    /// Values at one Earth mass; exact m^(1/3) scaling supplies either case.
    pub profile_per_earth_mass_au: Vec<f64>,
    pub minimum_per_earth_mass: Minimum,
}

impl RegionScan {
    pub fn minimum(&self, mass_earth: f64) -> Minimum {
        Minimum {
            distance_au: self.minimum_per_earth_mass.distance_au * mass_earth.cbrt(),
            ..self.minimum_per_earth_mass
        }
    }
    pub fn profile_au(&self, mass_earth: f64) -> Vec<f64> {
        self.profile_per_earth_mass_au
            .iter()
            .map(|r| r * mass_earth.cbrt())
            .collect()
    }
}

pub fn scan_region(region: SkyRegion, step_deg: f64) -> RegionScan {
    assert!(step_deg.is_finite() && step_deg > 0.0 && step_deg <= 1.0);
    let count = |bounds: [f64; 2]| {
        let n = (bounds[1] - bounds[0]) / step_deg;
        assert!(
            (n - n.round()).abs() < 1e-9,
            "step must divide the sky window"
        );
        n.round() as usize
    };
    let constraint = SaturnConstraints::default();
    let ra_deg: Vec<f64> = (0..=count(region.ra_deg))
        .map(|i| region.ra_deg[0] + i as f64 * step_deg)
        .collect();
    let mut best = Minimum {
        distance_au: f64::INFINITY,
        ra_deg: 0.0,
        dec_deg: 0.0,
    };
    let profile_per_earth_mass_au = ra_deg
        .iter()
        .map(|ra| {
            let mut nearest = f64::INFINITY;
            for j in 0..=count(region.dec_deg) {
                let dec = region.dec_deg[0] + j as f64 * step_deg;
                let distance = constraint.minimum_distance_au(1.0, *ra, dec);
                nearest = nearest.min(distance);
                if distance < best.distance_au {
                    best = Minimum {
                        distance_au: distance,
                        ra_deg: *ra,
                        dec_deg: dec,
                    };
                }
            }
            nearest
        })
        .collect();
    RegionScan {
        region,
        step_deg,
        ra_deg,
        profile_per_earth_mass_au,
        minimum_per_earth_mass: best,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn inverted_limit_satisfies_all_four_bounds_and_one_is_active() {
        let model = SaturnConstraints::default();
        for (ra, dec) in [(20.0, -12.0), (103.5, -12.0), (35.5, -35.0), (240.0, 5.0)] {
            let distance = model.minimum_distance_au(4.9, ra, dec);
            let ratios = model
                .rates_mas_cy(4.9, distance, ra, dec)
                .into_iter()
                .zip(FORMAL_ERRORS_MAS_CY)
                .map(|(rate, error)| rate.abs() / (ERROR_INFLATION * error))
                .collect::<Vec<_>>();
            assert!(ratios.iter().all(|x| *x <= 1.0 + 1e-12));
            assert!((ratios.into_iter().fold(0.0, f64::max) - 1.0).abs() < 1e-12);
            let closer = model.rates_mas_cy(4.9, distance * 0.99, ra, dec);
            assert!(closer
                .iter()
                .zip(FORMAL_ERRORS_MAS_CY)
                .any(|(r, s)| r.abs() > ERROR_INFLATION * s));
        }
    }

    #[test]
    fn figure_four_headlines_and_remaining_holman_payne_misses() {
        for (j, region) in REGIONS.into_iter().enumerate() {
            let coarse = scan_region(region, 0.25);
            let fine = scan_region(region, 0.125);
            for (i, mass) in MASSES_EARTH.into_iter().enumerate() {
                let minimum = fine.minimum(mass);
                let paper = region.published_min_au[i];
                eprintln!(
                    "{}: {mass} Mearth minimum {minimum:?}, published ~{paper}, profile max {}",
                    region.name,
                    fine.profile_au(mass).into_iter().fold(0.0, f64::max)
                );
                assert!((coarse.minimum(mass).distance_au - minimum.distance_au).abs() < 2.0);
                if j == 0 {
                    assert!((minimum.distance_au / paper - 1.0).abs() < 0.02);
                } else {
                    // Preserve the >5% residual versus the coarse prose
                    // summary. Fig. 4's middle row visibly extends below its
                    // 600/700-AU labels; no geometry fit is made.
                    assert!((0.90..0.95).contains(&(minimum.distance_au / paper)));
                }
            }
        }
    }
}
