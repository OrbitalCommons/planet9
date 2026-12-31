//! Full Galactic field of Sect. 2. `tools/full_model.py` builds the potential
//! and integrates the orbits; this module rotates the Cartesian Hessians into
//! the tide parameters of Eq. 13 and summarises them. The stored fields are
//! our own calculation: no value of the authors' series enters them.
use nalgebra::{Matrix3, Vector3};
use serde::Deserialize;
use std::f64::consts::PI;

#[derive(Deserialize)]
pub struct Orbit {
    pub times_myr: Vec<f64>,
    pub positions_kpc: Vec<[f64; 3]>,
    /// xx, yy, zz, xy, yz, zx in (km/s)^2/kpc^2.
    pub hessian: Vec<[f64; 6]>,
}
/// One orbit drawn from the initial-condition uncertainties of Eq. 20-22.
#[derive(Deserialize)]
pub struct Sample {
    /// Extrema of G3 along the orbit, in (km/s)^2/kpc^2.
    pub g3_range: [f64; 2],
    /// Extrema of the local density along the orbit, in Msun/pc^3.
    pub density_range: [f64; 2],
    /// Largest |Gi/G3| along the orbit for i = 1, 2, 4, 5, 6.
    pub ratios_max: [f64; 5],
}
/// Our field evaluated at the rows of the authors' nominal series, with the
/// components switched on one at a time. Same Hessian layout as [`Orbit`].
#[derive(Deserialize)]
pub struct AtPublished {
    pub axisymmetric: Vec<[f64; 6]>,
    pub barred: Vec<[f64; 6]>,
    /// The full model: closed-form arms with the 0.5 kpc taper.
    pub analytic_arms: Vec<[f64; 6]>,
    /// The full model as this crate built it before: arms solved from their
    /// density cut at 0.13 kpc, with the linked example's taper widths.
    pub solved_arms: Vec<[f64; 6]>,
}
#[derive(Deserialize)]
pub struct FullRun {
    pub agama_commit: String,
    pub time_unit_myr: f64,
    pub agama_g: f64,
    pub arms: String,
    pub density_solar: f64,
    pub density_plane: f64,
    pub nominal: Orbit,
    /// Eq. 23's alternative initial velocity, same model.
    pub alternative: Orbit,
    pub axisymmetric: Orbit,
    pub barred: Orbit,
    pub at_published: AtPublished,
    pub at_published_alternative: Vec<[f64; 6]>,
    pub ensemble: Vec<Sample>,
    pub ensemble_axisymmetric: Vec<Sample>,
}
/// The coarse-grid, half-step-count file holds only the nominal orbit.
#[derive(Deserialize)]
pub struct NominalRun {
    pub time_unit_myr: f64,
    pub nominal: Orbit,
}
/// Rotate the Hessian into the Sun-centred frame of Eq. 3-5: x' points to the
/// Galactic centre, y' lies in the plane against the azimuthal direction, and
/// z' completes the right-handed set on the north side.
pub fn rotate(position: [f64; 3], h: [f64; 6]) -> Matrix3<f64> {
    let p = Vector3::from(position);
    let outward = p.normalize();
    let azimuthal = Vector3::new(-p.y, p.x, 0.0).normalize();
    let b = Matrix3::from_columns(&[-outward, -azimuthal, outward.cross(&azimuthal)]);
    let h = Matrix3::new(h[0], h[3], h[5], h[3], h[1], h[4], h[5], h[4], h[2]);
    b.transpose() * h * b
}
/// G1..G6 of Eq. 13, in the units of the Hessian.
pub fn tide_parameters(position: [f64; 3], h: [f64; 6]) -> [f64; 6] {
    let t = rotate(position, h);
    [
        t[(0, 0)],
        t[(1, 1)],
        t[(2, 2)],
        t[(0, 1)],
        t[(0, 2)],
        t[(1, 2)],
    ]
}
/// Factor from (km/s)^2/kpc^2 to Gyr^-2, the unit of the authors' series.
pub fn per_gyr2(time_unit_myr: f64) -> f64 {
    (1000.0 / time_unit_myr).powi(2)
}
/// Poisson's equation (Eq. 15): local density in Msun/pc^3 from the trace.
pub fn density_msun_pc3(h: [f64; 6], agama_g: f64) -> f64 {
    (h[0] + h[1] + h[2]) / (4.0 * PI * agama_g) / 1e9
}
#[derive(Debug, Clone, Copy)]
pub struct Summary {
    pub g3_range_per_year2: [f64; 2],
    pub variation: f64,
    /// Largest |Gi/G3| for i = 1, 2, 4, 5, 6.
    pub ratios: [f64; 5],
}
/// Extrema of a G1..G6 series given in Gyr^-2.
pub fn summarize_tides(tides_per_gyr2: &[[f64; 6]]) -> Summary {
    let mut low = f64::INFINITY;
    let mut high = f64::NEG_INFINITY;
    let mut ratios = [0.0_f64; 5];
    for g in tides_per_gyr2 {
        assert!(g[2] > 0.0);
        low = low.min(g[2]);
        high = high.max(g[2]);
        for (ratio, i) in ratios.iter_mut().zip([0, 1, 3, 4, 5]) {
            *ratio = ratio.max((g[i] / g[2]).abs());
        }
    }
    Summary {
        g3_range_per_year2: [low / 1e18, high / 1e18],
        variation: high / low,
        ratios,
    }
}
/// G1..G6 along one of our orbits, in Gyr^-2.
pub fn tides_per_gyr2(orbit: &Orbit, time_unit_myr: f64) -> Vec<[f64; 6]> {
    assert_eq!(orbit.times_myr.len(), orbit.positions_kpc.len());
    assert_eq!(orbit.hessian.len(), orbit.positions_kpc.len());
    let factor = per_gyr2(time_unit_myr);
    orbit
        .positions_kpc
        .iter()
        .zip(&orbit.hessian)
        .map(|(&position, &h)| tide_parameters(position, h).map(|g| g * factor))
        .collect()
}
pub fn summarize(orbit: &Orbit, time_unit_myr: f64) -> Summary {
    summarize_tides(&tides_per_gyr2(orbit, time_unit_myr))
}
/// Extremes over a sample of orbits, the quantity Sect. 5.3 and Sect. 6 quote
/// for the million-orbit ensemble.
#[derive(Debug, Clone, Copy)]
pub struct Pooled {
    pub draws: usize,
    pub g3_range_per_year2: [f64; 2],
    pub density_range: [f64; 2],
    /// Largest per-orbit maximum of |Gi/G3|, i = 1, 2, 4, 5, 6.
    pub ratios_max: [f64; 5],
    /// Median per-orbit maximum, where the histograms of Fig. 14 peak.
    pub ratios_median: [f64; 5],
}
pub fn pool(samples: &[Sample], time_unit_myr: f64) -> Pooled {
    let per_year2 = per_gyr2(time_unit_myr) / 1e18;
    let fold = |pick: fn(&Sample) -> [f64; 2]| {
        samples
            .iter()
            .map(pick)
            .fold([f64::INFINITY, f64::NEG_INFINITY], |a, r| {
                [a[0].min(r[0]), a[1].max(r[1])]
            })
    };
    let g3 = fold(|s| s.g3_range);
    let mut ratios_max = [0.0_f64; 5];
    let mut ratios_median = [0.0_f64; 5];
    for i in 0..5 {
        let mut column: Vec<f64> = samples.iter().map(|s| s.ratios_max[i]).collect();
        column.sort_by(f64::total_cmp);
        ratios_max[i] = column[column.len() - 1];
        ratios_median[i] = 0.5 * (column[(column.len() - 1) / 2] + column[column.len() / 2]);
    }
    Pooled {
        draws: samples.len(),
        g3_range_per_year2: [g3[0] * per_year2, g3[1] * per_year2],
        density_range: fold(|s| s.density_range),
        ratios_max,
        ratios_median,
    }
}
pub fn archived() -> FullRun {
    serde_json::from_str(include_str!("../data/full-model-fine.json")).expect("full-field artifact")
}
pub fn archived_coarse() -> NominalRun {
    serde_json::from_str(include_str!("../data/full-model.json")).expect("coarse artifact")
}
