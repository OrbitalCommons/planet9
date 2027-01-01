//! Exposure-level DES recovery on the published, correlated BB21 population.
//! See data/README.md: real dates, efficiencies and CCD presence; mean camera
//! geometry (few-arcsecond scatter), Keplerian propagation and no fitted knobs.
use nalgebra::Vector3;
use p9_core::analysis::photometry::apparent_magnitude;
use p9_core::analysis::survey_footprint::SphericalPolygon;
use p9_core::constants::{EARTH_RADIUS_KM, GM_SUN};
use p9_core::coords::observer::apparent_direction_from;
use p9_core::coords::sky::{ecliptic_to_equatorial_matrix, equatorial_to_ecliptic_matrix};
use p9_core::data::published_population::{PublishedPlanet, BB21_POPULATION, POPULATION_EPOCH_JD};
use p9_core::types::OrbitalElements;
use rand::{Rng, SeedableRng};
use serde::{Deserialize, Serialize};
use std::sync::LazyLock;

/// Belyakov et al. 2022 section 2.2, independent transient selection efficiency.
pub const TRANSIENT_EFFICIENCY: f64 = 0.95529;
pub const MIN_NIGHTS: usize = 7;
/// Paper-era DESTNOSIM 13e8c80 (2021-10-19); changed to 0.4 d in August 2022.
pub const NIGHT_SEPARATION_DAYS: f64 = 0.1;
pub const MIN_ARCCUT_DAYS: f64 = 180.0;
pub const MAX_TRIPLET_GAP_DAYS: f64 = 90.0;
/// DESTNOSIM magnitude_physical, citing Willmer 2018 solar AB magnitudes.
pub const SOLAR_G_MAG: f64 = -26.52;
/// DESTNOSIM createObservationsSpacerocks: initial field-radius selection.
pub const FIELD_RADIUS_DEG: f64 = 1.1;
const BAND_OFFSETS: [f64; 4] = [0.0, 0.44, 0.53, 0.55];

#[derive(Debug)]
pub struct Exposure {
    pub id: u32,
    pub jd: f64,
    pub ra_deg: f64,
    pub dec_deg: f64,
    pub observer: Vector3<f64>,
    pub m50: f64,
    pub k: f64,
    pub c: f64,
    pub ccd_mask: u64,
    pub band: usize,
    centre: Vector3<f64>,
    east: Vector3<f64>,
    north: Vector3<f64>,
}
#[derive(Deserialize)]
struct Camera {
    ccds: Vec<Chip>,
    population_epoch_jd: f64,
    epoch_observer_heliocentric_icrs_au: [f64; 3],
}
#[derive(Deserialize)]
struct Chip {
    id: usize,
    vertices_tan_deg: Vec<[f64; 2]>,
}
static CAMERA_DATA: LazyLock<Camera> =
    LazyLock::new(|| serde_json::from_str(include_str!("../data/camera.json")).unwrap());
static CAMERA: LazyLock<Vec<(usize, SphericalPolygon)>> = LazyLock::new(|| {
    CAMERA_DATA
        .ccds
        .iter()
        .map(|chip| {
            let vertices: Vec<_> = chip
                .vertices_tan_deg
                .iter()
                .map(|v| {
                    let (x, y) = (v[0].to_radians(), v[1].to_radians());
                    [
                        x.atan().to_degrees(),
                        (y / (1.0 + x * x).sqrt()).atan().to_degrees(),
                    ]
                })
                .collect();
            (chip.id, SphericalPolygon::new(&vertices))
        })
        .collect()
});
pub static EXPOSURES: LazyLock<Vec<Exposure>> = LazyLock::new(|| {
    let eq_to_ecl = equatorial_to_ecliptic_matrix();
    let data = include_bytes!("../data/exposures.bin");
    assert_eq!(data.len() % 73, 0);
    data.chunks_exact(73)
        .map(|b| {
            let f64at = |i| f64::from_le_bytes(b[i..i + 8].try_into().unwrap());
            let f32at = |i| f32::from_le_bytes(b[i..i + 4].try_into().unwrap()) as f64;
            let (ra, dec) = (f64at(12), f64at(20));
            let (a, d) = (ra.to_radians(), dec.to_radians());
            Exposure {
                id: u32::from_le_bytes(b[..4].try_into().unwrap()),
                jd: f64at(4) + 2400000.5,
                ra_deg: ra,
                dec_deg: dec,
                observer: eq_to_ecl * Vector3::new(f64at(28), f64at(36), f64at(44)),
                m50: f32at(52),
                k: f32at(56),
                c: f32at(60),
                ccd_mask: u64::from_le_bytes(b[64..72].try_into().unwrap()),
                band: b[72] as usize,
                centre: Vector3::new(d.cos() * a.cos(), d.cos() * a.sin(), d.sin()),
                east: Vector3::new(-a.sin(), a.cos(), 0.0),
                north: Vector3::new(-d.sin() * a.cos(), -d.sin() * a.sin(), d.cos()),
            }
        })
        .collect()
});
static EPOCH_RANGE: LazyLock<(f64, f64)> = LazyLock::new(|| {
    (
        EXPOSURES.iter().map(|e| e.jd).fold(f64::INFINITY, f64::min),
        EXPOSURES
            .iter()
            .map(|e| e.jd)
            .fold(f64::NEG_INFINITY, f64::max),
    )
});
static LATITUDE_BINS: LazyLock<Vec<Vec<usize>>> = LazyLock::new(|| {
    let mut bins = vec![vec![]; 180];
    for (i, e) in EXPOSURES.iter().enumerate() {
        bins[latitude_bin(e.dec_deg)].push(i);
    }
    bins
});
fn latitude_bin(d: f64) -> usize {
    ((d + 90.0).floor() as usize).min(179)
}

#[derive(Clone, Debug, Serialize)]
pub struct Observation {
    pub jd: f64,
    pub probability: f64,
    pub g_mag: f64,
    pub on_ccd: bool,
}

impl Exposure {
    fn covers(&self, direction: &Vector3<f64>) -> bool {
        let local = Vector3::new(
            self.centre.dot(direction),
            self.east.dot(direction),
            self.north.dot(direction),
        );
        local.x > 0.0
            && CAMERA
                .iter()
                .any(|(id, p)| self.ccd_mask & (1u64 << id) != 0 && p.contains_vector(&local))
    }
    pub fn probability(&self, magnitude: f64) -> f64 {
        // Original simulator compares its logit directly with U[0,1]. A few
        // fitted c values exceed one; clip BEFORE the separate transient draw.
        (self.c / (1.0 + (self.k * (magnitude - self.m50)).exp())).clamp(0.0, 1.0)
            * TRANSIENT_EFFICIENCY
    }
}

/// Exposure intersections, with light-time but without stellar aberration:
/// catalogue-calibrated ICRS astrometry is an astrometric rather than an
/// apparent-of-date direction. The stored observatory is topocentric.
pub fn observations(planet: &PublishedPlanet) -> Vec<Observation> {
    observations_impl(planet, true)
}
fn observations_impl(planet: &PublishedPlanet, indexed: bool) -> Vec<Observation> {
    let diameter = 2.0 * planet.radius_earth * EARTH_RADIUS_KM;
    let h_g = SOLAR_G_MAG - 2.5 * (planet.albedo * diameter * diameter / 9e16).log10();
    observations_orbit_impl(
        &planet.elements,
        POPULATION_EPOCH_JD,
        h_g,
        BAND_OFFSETS,
        indexed,
    )
}

/// Exposure replay for a heliocentric orbit at a supplied epoch and photometry.
/// `g_minus_band` is [0, g-r, g-i, g-z]; the original BB21 entry point binds
/// its radius/albedo model and solar colours separately. Uses the same dates,
/// camera, efficiencies and indexing as the Planet Nine replay.
pub fn observations_for_orbit(
    el: &OrbitalElements,
    epoch_jd: f64,
    h_g: f64,
    g_minus_band: [f64; 4],
) -> Vec<Observation> {
    observations_orbit_impl(el, epoch_jd, h_g, g_minus_band, true)
}
fn observations_orbit_impl(
    el: &OrbitalElements,
    epoch_jd: f64,
    h_g: f64,
    g_minus_band: [f64; 4],
    indexed: bool,
) -> Vec<Observation> {
    let eq = ecliptic_to_equatorial_matrix();
    let el = *el;
    let initial = eq * el.to_state_vector(GM_SUN).pos;
    let unit = initial.normalize();
    let lat = unit.z.asin().to_degrees();
    let q = el.a * (1.0 - el.e);
    let omega_max = (GM_SUN * el.a * (1.0 - el.e * el.e)).sqrt() / (q * q);
    let max_dt = (EPOCH_RANGE.0 - epoch_jd)
        .abs()
        .max((EPOCH_RANGE.1 - epoch_jd).abs());
    // Conservative orbital angular-speed bound plus parallax and detector
    // radius. Candidate filtering never uses a fitted population window.
    let radius = (omega_max * (max_dt + 50.0) + (1.02 / q).min(1.0).asin() + 1.3_f64.to_radians())
        .min(std::f64::consts::PI);
    let rdeg = radius.to_degrees();
    let threshold = radius.cos();
    let start = if indexed {
        latitude_bin((lat - rdeg).max(-90.0))
    } else {
        0
    };
    let end = if indexed {
        latitude_bin((lat + rdeg).min(90.0))
    } else {
        179
    };
    let n = (GM_SUN / el.a.powi(3)).sqrt();
    let mut out = Vec::new();
    for bin in &LATITUDE_BINS[start..=end] {
        for &i in bin {
            let e = &EXPOSURES[i];
            if indexed && unit.dot(&e.centre) < threshold {
                continue;
            }
            let dt = e.jd - epoch_jd;
            let state = (e.observer, Vector3::zeros());
            let geo = apparent_direction_from(&state, |retard| {
                let mut advanced = el;
                advanced.mean_anomaly =
                    (el.mean_anomaly + n * (dt + retard)).rem_euclid(std::f64::consts::TAU);
                advanced.to_state_vector(GM_SUN).pos
            });
            let direction = eq * geo;
            if e.centre.dot(&direction) / direction.norm() < FIELD_RADIUS_DEG.to_radians().cos() {
                continue;
            }
            let on_ccd = e.covers(&direction);
            let g = apparent_magnitude(h_g, (geo + e.observer).norm(), geo.norm());
            out.push(Observation {
                jd: e.jd,
                probability: if on_ccd {
                    e.probability(g - g_minus_band[e.band])
                } else {
                    0.0
                },
                g_mag: g,
                on_ccd,
            });
        }
    }
    out.sort_by(|a, b| a.jd.total_cmp(&b.jd));
    out
}

/// Belyakov section 2.2 with the operational DESTNOSIM night definitions:
/// unique detections separated by 0.1 d in the pre-paper code; ARCCUT drops the whole endpoint
/// night (0.7 d), not only one same-night exposure as the paper prose suggests.
/// The default follows DESTNOSIM's operational paired-minimum triplet test,
/// which is stricter than literal existence of any qualifying triplet.
pub fn recoverable(times: &[f64]) -> bool {
    recovery_policy(times, false, NIGHT_SEPARATION_DAYS, MAX_TRIPLET_GAP_DAYS)
}

/// Y6 catalogue distance-dependent triplet window (Bernardinelli §2.8).
/// Supply the heliocentric discovery distance, not semimajor axis.
pub fn recoverable_at_distance(times: &[f64], distance_au: f64) -> bool {
    recovery_policy(
        times,
        false,
        NIGHT_SEPARATION_DAYS,
        if distance_au > 50.0 { 90.0 } else { 60.0 },
    )
}
fn recovery_policy(
    times: &[f64],
    any_triplet: bool,
    night_separation: f64,
    max_gap_days: f64,
) -> bool {
    if times.len() < MIN_NIGHTS {
        return false;
    }
    let mut t = times.to_vec();
    t.sort_by(f64::total_cmp);
    let mut nights = vec![t[0]];
    for pair in t.windows(2) {
        if pair[1] - pair[0] >= night_separation {
            nights.push(pair[1]);
        }
    }
    if nights.len() < MIN_NIGHTS {
        return false;
    }
    // NUNIQUE uses >= separation, while find_triplet_time uses strictly >.
    // Preserve that source boundary even though real exposure times rarely
    // differ by exactly this many floating-point days.
    let mut nights = vec![t[0]];
    for pair in t.windows(2) {
        if pair[1] - pair[0] > night_separation {
            nights.push(pair[1]);
        }
    }
    let first = t[0];
    let last = t[t.len() - 1];
    let second = *t.iter().find(|&&x| x - first > 0.7).unwrap_or(&last);
    let penultimate = *t.iter().rev().find(|&&x| last - x > 0.7).unwrap_or(&first);
    if (last - second).min(penultimate - first) < MIN_ARCCUT_DAYS {
        return false;
    }
    if any_triplet {
        return nights
            .windows(3)
            .any(|w| w[1] - w[0] < max_gap_days && w[2] - w[1] < max_gap_days);
    }
    // Exact find_triplet_time policy at the pinned public source commit:
    // update only when BOTH adjacent gaps improve, in chronological order.
    let (mut first_pair, mut second_pair) = (999.0, 999.0);
    for w in nights.windows(3) {
        let (next, prev) = (w[2] - w[1], w[1] - w[0]);
        if next < first_pair && prev < second_pair {
            first_pair = next;
            second_pair = prev;
        }
    }
    first_pair < max_gap_days && second_pair < max_gap_days
}

#[derive(Debug, Serialize)]
pub struct ObservedRecovery {
    pub n_population: usize,
    pub n_crossing: usize,
    pub n_crossing_ccd: usize,
    pub n_recovered: usize,
    pub n_unique_des: usize,
    pub n_published_ztf: usize,
    pub n_recovered_any_triplet: usize,
    pub n_recovered_later_nights: usize,
    pub recovery_fraction: f64,
    pub unique_fraction: f64,
    pub crossing_fraction: f64,
}
#[derive(Debug, Serialize)]
pub struct Outcome {
    pub index: usize,
    pub crosses_field: bool,
    pub crosses_ccd: bool,
    pub recovered: bool,
    pub recovered_any_triplet: bool,
    pub recovered_later_nights: bool,
    pub published_ztf: bool,
    pub ra_deg: f64,
    pub dec_deg: f64,
    pub g_mag: f64,
}
/// A seeded draw per exposure, as in the paper. n<100k uses an evenly
/// spaced subset; no recovery labels from the input publication are read.
pub fn simulate(n: usize, seed: u64) -> Vec<Outcome> {
    assert!(n > 0 && n <= BB21_POPULATION.len());
    let mut rng = rand::rngs::StdRng::seed_from_u64(seed);
    let eq = ecliptic_to_equatorial_matrix();
    assert_eq!(CAMERA_DATA.population_epoch_jd, POPULATION_EPOCH_JD);
    let epoch_observer = equatorial_to_ecliptic_matrix()
        * Vector3::from_row_slice(&CAMERA_DATA.epoch_observer_heliocentric_icrs_au);
    (0..n)
        .map(|j| {
            let index = j * BB21_POPULATION.len() / n;
            let planet = &BB21_POPULATION[index];
            let obs = observations(planet);
            let detected: Vec<_> = obs
                .iter()
                .filter(|o| rng.gen::<f64>() < o.probability)
                .map(|o| o.jd)
                .collect();
            let helio = planet.elements.to_state_vector(GM_SUN).pos;
            let geo = helio - epoch_observer;
            let direction = eq * geo;
            let diameter = 2.0 * planet.radius_earth * EARTH_RADIUS_KM;
            let h = SOLAR_G_MAG - 2.5 * (planet.albedo * diameter * diameter / 9e16).log10();
            Outcome {
                index,
                crosses_field: !obs.is_empty(),
                crosses_ccd: obs.iter().any(|o| o.on_ccd),
                recovered: recoverable(&detected),
                recovered_later_nights: recovery_policy(
                    &detected,
                    false,
                    0.4,
                    MAX_TRIPLET_GAP_DAYS,
                ),
                recovered_any_triplet: recovery_policy(
                    &detected,
                    true,
                    NIGHT_SEPARATION_DAYS,
                    MAX_TRIPLET_GAP_DAYS,
                ),
                published_ztf: planet.published_ztf_detected,
                ra_deg: direction
                    .y
                    .atan2(direction.x)
                    .to_degrees()
                    .rem_euclid(360.0),
                dec_deg: (direction.z / direction.norm()).asin().to_degrees(),
                g_mag: apparent_magnitude(h, helio.norm(), geo.norm()),
            }
        })
        .collect()
}
impl ObservedRecovery {
    pub fn from_outcomes(outcomes: &[Outcome]) -> Self {
        let n = outcomes.len();
        assert!(n > 0);
        let count = |f: fn(&Outcome) -> bool| outcomes.iter().filter(|o| f(o)).count();
        let cross = count(|o| o.crosses_field);
        let found = count(|o| o.recovered);
        let unique = count(|o| o.recovered && !o.published_ztf);
        Self {
            n_population: n,
            n_crossing: cross,
            n_crossing_ccd: count(|o| o.crosses_ccd),
            n_recovered: found,
            n_unique_des: unique,
            n_published_ztf: count(|o| o.published_ztf),
            n_recovered_any_triplet: count(|o| o.recovered_any_triplet),
            n_recovered_later_nights: count(|o| o.recovered_later_nights),
            recovery_fraction: if cross > 0 {
                found as f64 / cross as f64
            } else {
                0.0
            },
            unique_fraction: unique as f64 / n as f64,
            crossing_fraction: cross as f64 / n as f64,
        }
    }
}
pub fn run(n: usize, seed: u64) -> ObservedRecovery {
    ObservedRecovery::from_outcomes(&simulate(n, seed))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn recovery_cuts_are_distinct_and_not_a_calibrated_probability() {
        assert!(recoverable(&[0., 10., 20., 200., 210., 220., 230.]));
        assert!(!recoverable(&[0., 10., 20., 30., 40., 50., 60.]));
        assert!(!recoverable(&[0., 100., 200., 300., 400., 500., 600.]));
        assert!(!recoverable(&[0., 0.01, 10., 20., 200., 210., 220.]));
        assert!(!recoverable(&[0., 10., 20., 30., 40., 50., 300.]));
    }
    #[test]
    fn source_triplet_policy_can_reject_a_literal_valid_triplet() {
        let times = [0., 10., 210., 260., 340., 500., 700.];
        assert!(recovery_policy(
            &times,
            true,
            NIGHT_SEPARATION_DAYS,
            MAX_TRIPLET_GAP_DAYS
        ));
        assert!(!recoverable(&times));
    }
    #[test]
    fn independent_full_population_is_close_to_published_counts() {
        let result = run(100000, 2022);
        // Own-output regression: the configurable API must preserve the BB21 replay.
        assert_eq!(result.n_recovered, 10184);
        // Public inputs and operational cuts are fixed independently of these
        // targets; allow the documented geometry/propagation and random-draw
        // differences. No original DES outcome flag is retained in the inputs.
        assert!((result.n_crossing as f64 / 100000.0 - 0.11709).abs() < 0.002);
        assert!((result.recovery_fraction - 0.870).abs() < 0.01);
        assert!((result.unique_fraction - 0.05032).abs() < 0.002);
        assert!(result.n_crossing_ccd < result.n_crossing);
        assert!(result.n_recovered_any_triplet > result.n_recovered);
    }
    #[test]
    fn public_exposures_are_real_and_probabilities_are_bounded() {
        assert_eq!(EXPOSURES.len(), 63853);
        assert_eq!(EXPOSURES[0].id, 226650);
        for e in EXPOSURES.iter() {
            assert!(e.ccd_mask != 0 && e.band < 4);
            assert!((0.9..1.1).contains(&e.observer.norm()));
            assert!((0.0..=TRANSIENT_EFFICIENCY).contains(&e.probability(15.0)));
        }
    }
    #[test]
    fn near_tnos_need_shorter_triplets() {
        let times = [0., 70., 140., 300., 370., 440., 600.];
        assert!(recoverable(&times));
        assert!(!recoverable_at_distance(&times, 50.));
        assert!(recoverable_at_distance(&times, 50.001));
    }
    #[test]
    fn configurable_replay_preserves_default_and_checks_epoch_index() {
        let p = &BB21_POPULATION[4];
        let diameter = 2.0 * p.radius_earth * EARTH_RADIUS_KM;
        let h = SOLAR_G_MAG - 2.5 * (p.albedo * diameter * diameter / 9e16).log10();
        let old = observations(p);
        let explicit = observations_for_orbit(&p.elements, POPULATION_EPOCH_JD, h, BAND_OFFSETS);
        assert_eq!(
            serde_json::to_value(old).unwrap(),
            serde_json::to_value(explicit).unwrap()
        );
        let a = observations_orbit_impl(&p.elements, 2457389.0, h, BAND_OFFSETS, true);
        let b = observations_orbit_impl(&p.elements, 2457389.0, h, BAND_OFFSETS, false);
        assert_eq!(
            serde_json::to_value(a).unwrap(),
            serde_json::to_value(b).unwrap()
        );
    }
    #[test]
    fn near_tno_spatial_index_preserves_full_scan_with_real_node_geometry() {
        let mut total = 0;
        for node in [45_f64, 90., 135.] {
            let el = OrbitalElements {
                a: 170.,
                e: 0.8,
                i: 30_f64.to_radians(),
                omega: 270_f64.to_radians(),
                omega_big: node.to_radians(),
                mean_anomaly: 0.,
            };
            let indexed = observations_orbit_impl(&el, 2457389.0, 6., BAND_OFFSETS, true);
            let full = observations_orbit_impl(&el, 2457389.0, 6., BAND_OFFSETS, false);
            total += full.len();
            assert_eq!(
                serde_json::to_value(indexed).unwrap(),
                serde_json::to_value(full).unwrap()
            );
        }
        assert!(
            total > 0,
            "control must exercise actual exposure intersections"
        );
    }
    #[test]
    fn spatial_index_preserves_intersections_at_footprint_edges() {
        for i in [0, 4, 5, 8, 15, 99] {
            let a = observations_impl(&BB21_POPULATION[i], true);
            let b = observations_impl(&BB21_POPULATION[i], false);
            assert_eq!(a.len(), b.len(), "row {i}");
            assert!(a.iter().zip(b).all(|(a, b)| a.jd == b.jd));
        }
    }
}
