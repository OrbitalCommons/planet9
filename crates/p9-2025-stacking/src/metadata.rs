//! Weighted depth on real public ZTF science-image intersections.
//!
//! This is an independent, seeded subset of the *surviving* original BB21
//! population. Previous-survey flags select the conditional input population;
//! they are never a new prediction or a validation target. Science-image
//! limiting magnitudes replace the paper's measured difference-image pixel
//! noise, so these results are a diagnostic, not a Fig. 6 reproduction.
use nalgebra::Vector3;
use p9_core::analysis::photometry::{
    absolute_magnitude, apparent_magnitude_with_phase, phase_angle, DEFAULT_SLOPE_G,
};
use p9_core::analysis::stacking::matched_filter::combine_snr;
use p9_core::constants::{EARTH_RADIUS_KM, GM_SUN};
use p9_core::coords::sky::ecliptic_to_equatorial_matrix;
use p9_core::data::published_population::{
    catalogue_observables, BB21_POPULATION, POPULATION_EPOCH_JD,
};
use p9_core::integrator::kepler_step::kepler_drift;
use serde::{Deserialize, Serialize};

/// Section VII.1, Makemake colours, arXiv:2509.25428v1 footnote 8.
pub const V_MINUS_R: f64 = 0.24;
pub const V_MINUS_G: f64 = -0.37;
/// Section VII.2: expected local significance, not a detection completeness.
pub const STACK_THRESHOLD: f64 = 10.0;
const BYTES_PER_EXPOSURE: usize = 65;

#[derive(Deserialize)]
struct Sample {
    population: usize,
    prior_survivors: usize,
    rows: Vec<SampleRow>,
}
#[derive(Deserialize)]
struct SampleRow {
    index: usize,
    offset: usize,
    count: usize,
}
#[derive(Debug)]
struct Exposure {
    jd_tdb: f64,
    limit: f64,
    wcs: [f64; 8],
    earth: Vector3<f64>,
    filter: u8,
}
impl Exposure {
    fn read(b: &[u8]) -> Self {
        assert_eq!(b.len(), BYTES_PER_EXPOSURE);
        let floats: Vec<_> = b[16..64]
            .chunks_exact(4)
            .map(|x| f32::from_le_bytes(x.try_into().unwrap()) as f64)
            .collect();
        assert!(floats.iter().all(|x| x.is_finite()));
        let jd_tdb = f64::from_le_bytes(b[..8].try_into().unwrap());
        assert!((2458197.0..2460372.0).contains(&jd_tdb));
        assert!((10.0..30.0).contains(&floats[0]));
        assert!([1, 2].contains(&b[64]));
        Self {
            jd_tdb,
            limit: floats[0],
            wcs: floats[1..9].try_into().unwrap(),
            earth: Vector3::new(floats[9], floats[10], floats[11]),
            filter: b[64],
        }
    }
    /// TAN projection, as in the paper, with no TPV distortion terms.
    fn pixel(&self, geo: Vector3<f64>) -> (f64, f64) {
        let ra = geo.y.atan2(geo.x);
        let dec = (geo.z / geo.norm()).asin();
        let [cx, cy, ra0, dec0, a, b, c, d] = self.wcs;
        let (ra0, dec0) = (ra0.to_radians(), dec0.to_radians());
        let dr = ra - ra0;
        let den = dec.sin() * dec0.sin() + dec.cos() * dec0.cos() * dr.cos();
        assert!(den > 0.0);
        let xi = (dec.cos() * dr.sin() / den).to_degrees();
        let eta = ((dec.sin() * dec0.cos() - dec.cos() * dec0.sin() * dr.cos()) / den).to_degrees();
        let determinant = a * d - b * c;
        assert!(determinant.abs() > 1e-12);
        (
            (d * xi - b * eta) / determinant + cx,
            (-c * xi + a * eta) / determinant + cy,
        )
    }
}
#[derive(Serialize, Debug)]
pub struct OrbitResult {
    pub input_row: usize,
    pub visits: usize,
    pub catalogue_v: f64,
    pub ra_deg: f64,
    pub dec_deg: f64,
    pub absolute_v: f64,
    pub snr: f64,
    pub h10: Option<f64>,
    pub equivalent_v10: Option<f64>,
    pub within_reach: bool,
    /// Smallest distance to a chip edge, independent Rust geometry check.
    pub min_edge_pixels: Option<f64>,
}
#[derive(Serialize, Debug)]
pub struct Forecast {
    pub population: usize,
    pub published_prior_survivors: usize,
    pub sample_size: usize,
    pub visits: usize,
    pub reached: usize,
    pub without_visits: usize,
    pub conditional_fraction: f64,
    pub newly_reachable_fraction: f64,
    pub sampling_interval_95: [f64; 2],
    pub rows: Vec<OrbitResult>,
}
/// Wilson interval for a binomial sample; it does not include depth/model
/// uncertainty or uncertainty in the published earlier-survey prior.
pub fn wilson_interval(k: usize, n: usize) -> [f64; 2] {
    assert!(n > 0 && k <= n);
    let z: f64 = 1.959963984540054;
    let n = n as f64;
    let p = k as f64 / n;
    let den = 1.0 + z * z / n;
    let center = (p + z * z / (2.0 * n)) / den;
    let half = z * (p * (1.0 - p) / n + z * z / (4.0 * n * n)).sqrt() / den;
    [(center - half).max(0.0), (center + half).min(1.0)]
}

pub fn forecast() -> Forecast {
    let sample: Sample = serde_json::from_str(include_str!("../data/sample.json")).unwrap();
    let bytes = include_bytes!("../data/exposures.bin");
    assert_eq!(sample.population, BB21_POPULATION.len());
    let mut rows = Vec::new();
    // Same fixed catalogue-epoch ERFA observer as the earlier population audits.
    // Only used for plotting catalogue V/position, never for exposure scoring.
    let observer = [
        -0.3510124166165606,
        -0.8726735906996863,
        -0.3783063480421341,
    ];
    for selected in &sample.rows {
        let planet = &BB21_POPULATION[selected.index];
        let h = absolute_magnitude(planet.radius_earth * EARTH_RADIUS_KM, planet.albedo);
        let (ra_deg, dec_deg, _, catalogue_v) = catalogue_observables(planet, observer);
        let state_at_epoch = planet.elements.to_state_vector(GM_SUN);
        let mut snrs = Vec::new();
        let mut edge = f64::INFINITY;
        let start = selected.offset;
        let end = start + selected.count * BYTES_PER_EXPOSURE;
        for data in bytes[start..end].chunks_exact(BYTES_PER_EXPOSURE) {
            let exp = Exposure::read(data);
            let helio = ecliptic_to_equatorial_matrix()
                * kepler_drift(&state_at_epoch, exp.jd_tdb - POPULATION_EPOCH_JD, GM_SUN).pos;
            let geo = helio - exp.earth;
            let (x, y) = exp.pixel(geo);
            // The recipe selected using double-precision WCS. This fixture
            // stores WCS in f32: permit 0.1 pixel rounding at the boundary.
            let margin = (x - 0.5).min(3072.5 - x).min(y - 0.5).min(3080.5 - y);
            assert!(
                margin > -0.1,
                "row {}: outside chip by {} px",
                selected.index,
                -margin
            );
            edge = edge.min(margin);
            let phase = phase_angle(helio.norm(), geo.norm(), exp.earth.norm());
            let v =
                apparent_magnitude_with_phase(h, helio.norm(), geo.norm(), phase, DEFAULT_SLOPE_G);
            let band = v - if exp.filter == 1 {
                V_MINUS_G
            } else {
                V_MINUS_R
            };
            snrs.push(5.0 * 10f64.powf(0.4 * (exp.limit - band)));
        }
        let snr = combine_snr(&snrs);
        let offset = (snr > 0.0).then(|| 2.5 * (snr / STACK_THRESHOLD).log10());
        rows.push(OrbitResult {
            input_row: selected.index,
            visits: snrs.len(),
            catalogue_v,
            ra_deg,
            dec_deg,
            absolute_v: h,
            snr,
            h10: offset.map(|x| h + x),
            equivalent_v10: offset.map(|x| catalogue_v + x),
            within_reach: snr >= STACK_THRESHOLD,
            min_edge_pixels: edge.is_finite().then_some(edge),
        });
    }
    let reached = rows.iter().filter(|r| r.within_reach).count();
    let prior = sample.prior_survivors as f64 / sample.population as f64;
    let conditional_fraction = reached as f64 / rows.len() as f64;
    Forecast {
        population: sample.population,
        published_prior_survivors: sample.prior_survivors,
        sample_size: rows.len(),
        visits: rows.iter().map(|r| r.visits).sum(),
        reached,
        without_visits: rows.iter().filter(|r| r.visits == 0).count(),
        conditional_fraction,
        newly_reachable_fraction: prior * conditional_fraction,
        sampling_interval_95: wilson_interval(reached, rows.len()).map(|x| prior * x),
        rows,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn wilson_small_counts_are_not_exact_probabilities() {
        let zero = wilson_interval(0, 64);
        let all = wilson_interval(64, 64);
        assert!(zero[1] > 0.05 && all[0] < 0.95);
        assert!((zero[1] + all[0] - 1.0).abs() < 1e-12);
        let half = wilson_interval(32, 64);
        assert!((half[0] + half[1] - 1.0).abs() < 1e-12);
    }
    #[test]
    fn archived_intersections_pass_independent_rust_geometry() {
        let r = forecast();
        assert_eq!(r.sample_size, 64);
        assert!(r.visits > 0);
        assert_eq!(r.rows.iter().map(|x| x.visits).sum::<usize>(), r.visits);
        assert!(r.rows.iter().all(|x| x.snr.is_finite()));
        assert!(r
            .rows
            .iter()
            .filter(|x| x.visits == 0)
            .all(|x| x.h10.is_none()));
    }
}
