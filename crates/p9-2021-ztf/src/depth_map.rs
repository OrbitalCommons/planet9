//! Static coverage diagnostic from the published ZTF-only 95%-depth map.
//!
//! This is NOT a model of seven nightly detections or a new exclusion fraction.
//! The map does not contain the nightly asteroid recovery probabilities needed
//! for that computation. Never use this threshold classification as that result.
use p9_core::analysis::photometry::{absolute_magnitude, apparent_magnitude};
use p9_core::constants::{EARTH_RADIUS_KM, GM_SUN};
use p9_core::coords::healpix::ang2pix_ring;
use p9_core::coords::sky::ecliptic_to_equatorial_matrix;
use p9_core::data::published_population::{PublishedPlanet, BB21_POPULATION};
use p9_core::types::elements_to_cartesian;
use serde::{Deserialize, Serialize};
use std::sync::LazyLock;

/// Brown & Batygin, AJ 163:102, sections 3, 5–6: 56,373 have sufficient
/// injected detections, but only 56,173 are linked; the latter is exclusion.
pub const PUBLISHED_LINKED_FRACTION: f64 = 56_173.0 / 100_000.0;

static DEPTH: LazyLock<Vec<f64>> = LazyLock::new(|| {
    include_bytes!("../data/depth.bin")
        .chunks_exact(4)
        .map(|b| f32::from_le_bytes(b.try_into().unwrap()) as f64)
        .collect()
});
#[derive(Deserialize)]
struct Source {
    observer_heliocentric_icrs_au: [f64; 3],
}
static SOURCE: LazyLock<Source> = LazyLock::new(|| {
    serde_json::from_str(include_str!("../data/source.json")).expect("checked source metadata")
});

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum DepthClass {
    BrighterThanLimit,
    FainterThanLimit,
    NoPositiveThreshold,
    MissingCalibration,
}
fn classify(magnitude: f64, limit: f64) -> DepthClass {
    if !limit.is_finite() {
        DepthClass::MissingCalibration
    } else if limit <= 0.0 {
        DepthClass::NoPositiveThreshold
    } else if magnitude <= limit {
        DepthClass::BrighterThanLimit
    } else {
        DepthClass::FainterThanLimit
    }
}
#[derive(Debug, Serialize)]
pub struct MapObject {
    pub row: usize,
    pub ra_deg: f64,
    pub dec_deg: f64,
    pub v_mag: f64,
    pub limit_v: Option<f64>,
    pub class: DepthClass,
}
/// Project the physical orbit at its catalogue epoch, without consulting any
/// published recovery flag. Geocentric, zero phase, no light-time correction;
/// the intentionally static map has neither trajectories nor per-night depths.
pub fn evaluate(row: usize, planet: &PublishedPlanet) -> MapObject {
    let position = elements_to_cartesian(&planet.elements, GM_SUN).pos;
    let mut geo = ecliptic_to_equatorial_matrix() * position;
    for (k, x) in SOURCE.observer_heliocentric_icrs_au.iter().enumerate() {
        geo[k] -= x;
    }
    let delta = geo.norm();
    let ra_deg = geo.y.atan2(geo.x).to_degrees().rem_euclid(360.0);
    let dec_deg = (geo.z / delta).asin().to_degrees();
    let h = absolute_magnitude(planet.radius_earth * EARTH_RADIUS_KM, planet.albedo);
    let v_mag = apparent_magnitude(h, position.norm(), delta);
    let limit = DEPTH[ang2pix_ring(32, ra_deg, dec_deg)];
    MapObject {
        row,
        ra_deg,
        dec_deg,
        v_mag,
        limit_v: (limit.is_finite() && limit > 0.0).then_some(limit),
        class: classify(v_mag, limit),
    }
}
pub fn evaluate_population() -> Vec<MapObject> {
    BB21_POPULATION
        .iter()
        .enumerate()
        .map(|(i, p)| evaluate(i, p))
        .collect()
}
#[derive(Debug, Serialize)]
pub struct Coverage {
    pub total: usize,
    pub brighter: usize,
    pub fainter: usize,
    pub no_positive_threshold: usize,
    pub missing_calibration: usize,
    pub brighter_fraction: f64,
}
pub fn coverage(objects: &[MapObject]) -> Coverage {
    let count = |class| objects.iter().filter(|o| o.class == class).count();
    let brighter = count(DepthClass::BrighterThanLimit);
    Coverage {
        total: objects.len(),
        brighter,
        fainter: count(DepthClass::FainterThanLimit),
        no_positive_threshold: count(DepthClass::NoPositiveThreshold),
        missing_calibration: count(DepthClass::MissingCalibration),
        brighter_fraction: if objects.is_empty() {
            0.0
        } else {
            brighter as f64 / objects.len() as f64
        },
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn unknown_is_not_faint_or_a_nondetection() {
        assert_eq!(classify(19.0, f64::NAN), DepthClass::MissingCalibration);
        assert_eq!(classify(19.0, 0.0), DepthClass::NoPositiveThreshold);
        assert_eq!(classify(19.0, 19.0), DepthClass::BrighterThanLimit);
        assert_eq!(classify(19.01, 19.0), DepthClass::FainterThanLimit);
    }
    #[test]
    fn predictions_do_not_read_published_outcomes() {
        for i in [0, 100, 999, 99999] {
            let mut p = BB21_POPULATION[i].clone();
            let a = evaluate(i, &p);
            p.published_ztf_detected = !p.published_ztf_detected;
            assert_eq!(
                serde_json::to_value(a).unwrap(),
                serde_json::to_value(evaluate(i, &p)).unwrap()
            );
        }
    }
    #[test]
    fn static_coverage_agrees_with_independent_numpy_astropy_projection() {
        let c = coverage(&evaluate_population());
        // Independent Kepler/Newton + astropy-healpix RING calculation,
        // not the published recovery total and not an exclusion regression.
        assert_eq!(c.total, 100000);
        assert_eq!(c.brighter, 50916);
        assert_eq!(c.fainter, 44856);
        assert_eq!(c.no_positive_threshold + c.missing_calibration, 4228);
    }
}
