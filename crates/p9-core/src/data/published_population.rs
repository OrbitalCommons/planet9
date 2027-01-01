//! Original BB21 orbit/physical inputs, without the later DES recovery labels.
//! Source, epoch and binary layout are documented in data/bb21/README.md.
use crate::analysis::photometry::{absolute_magnitude, apparent_magnitude};
use crate::constants::{EARTH_RADIUS_KM, GM_SUN};
use crate::coords::sky::ecliptic_to_equatorial_matrix;
use crate::types::{elements_to_cartesian, OrbitalElements};
use std::sync::LazyLock;

pub const POPULATION_EPOCH_JD: f64 = 2458270.0;
#[derive(Clone, Debug)]
pub struct PublishedPlanet {
    pub mass_earth: f64,
    pub elements: OrbitalElements,
    pub radius_earth: f64,
    pub albedo: f64,
    /// Earlier survey's published outcome, a conditional prior for DES only.
    /// This is never presented as a new ZTF reproduction.
    pub published_ztf_detected: bool,
}
/// Geometric position and zero-phase reflected magnitude at the stored epoch.
/// The observer vector is heliocentric equatorial J2000, in AU. This does not
/// propagate to survey dates or apply aberration/light time.
/// Returns (RA degrees, declination degrees, heliocentric AU, V magnitude).
pub fn catalogue_observables(
    planet: &PublishedPlanet,
    observer_icrs_au: [f64; 3],
) -> (f64, f64, f64, f64) {
    let position = elements_to_cartesian(&planet.elements, GM_SUN).pos;
    let mut geo = ecliptic_to_equatorial_matrix() * position;
    for (k, x) in observer_icrs_au.iter().enumerate() {
        geo[k] -= x;
    }
    let delta = geo.norm();
    let ra = geo.y.atan2(geo.x).to_degrees().rem_euclid(360.0);
    let dec = (geo.z / delta).asin().to_degrees();
    let h = absolute_magnitude(planet.radius_earth * EARTH_RADIUS_KM, planet.albedo);
    (
        ra,
        dec,
        position.norm(),
        apparent_magnitude(h, position.norm(), delta),
    )
}
pub static BB21_POPULATION: LazyLock<Vec<PublishedPlanet>> = LazyLock::new(|| {
    let bytes = include_bytes!("../../data/bb21/inputs.bin");
    assert_eq!(bytes.len(), 37 * 100_000);
    bytes
        .chunks_exact(37)
        .map(|row| {
            let v: Vec<f64> = row[..36]
                .chunks_exact(4)
                .map(|b| f32::from_le_bytes(b.try_into().unwrap()) as f64)
                .collect();
            PublishedPlanet {
                mass_earth: v[0],
                elements: OrbitalElements {
                    a: v[1],
                    e: v[2],
                    i: v[3].to_radians(),
                    omega: (v[4] - v[5]).to_radians(),
                    omega_big: v[5].to_radians(),
                    mean_anomaly: v[6].to_radians(),
                },
                radius_earth: v[7],
                albedo: v[8],
                published_ztf_detected: row[36] == 1,
            }
        })
        .collect()
});
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn input_catalogue_has_physical_orbits_and_prior_only() {
        assert_eq!(BB21_POPULATION.len(), 100000);
        for p in BB21_POPULATION.iter() {
            assert!(p.elements.a > 0.0 && (0.0..1.0).contains(&p.elements.e));
            assert!((0.19..0.76).contains(&p.albedo));
            assert!((p.radius_earth - p.mass_earth / 3.0).abs() < 0.01);
        }
        // Public row zero: varpi=252.85, Omega=48.03, so argument=204.82.
        assert!((BB21_POPULATION[0].elements.omega.to_degrees() - 204.82).abs() < 0.0001);
    }
}
