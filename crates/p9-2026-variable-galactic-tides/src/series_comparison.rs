//! Row-by-row comparison of our calculation with the authors' series.
//!
//! Two comparisons are kept apart. `compare_orbit` sets our own integration
//! against theirs, so it mixes field differences with the orbit drift they
//! cause. `compare_field` evaluates our field at their tabulated positions and
//! times, which isolates the field and lets components be switched.
use crate::full_model::{density_msun_pc3, per_gyr2, tide_parameters, Orbit};
use crate::published::PublishedSeries;

/// Differences of one column, as fractions of the rms of the published column.
/// Pointwise ratios are not used because G4, G5 and G6 cross zero.
#[derive(Debug, Clone, Copy)]
pub struct Difference {
    pub max: f64,
    pub rms: f64,
}
fn difference(ours: impl Iterator<Item = f64>, published: impl Iterator<Item = f64>) -> Difference {
    let (mut count, mut scale, mut sum, mut max) = (0.0, 0.0, 0.0, 0.0_f64);
    for (a, b) in ours.zip(published) {
        count += 1.0;
        scale += b * b;
        sum += (a - b) * (a - b);
        max = max.max((a - b).abs());
    }
    let scale = (scale / count).sqrt();
    Difference {
        max: max / scale,
        rms: (sum / count).sqrt() / scale,
    }
}
#[derive(Debug, Clone, Copy)]
pub struct FieldComparison {
    pub density: Difference,
    pub tides: [Difference; 6],
}
fn compare_columns(
    density: &[f64],
    tides: &[[f64; 6]],
    published: &PublishedSeries,
    rows: std::ops::Range<usize>,
) -> FieldComparison {
    FieldComparison {
        density: difference(
            density[rows.clone()].iter().copied(),
            published.density_msun_pc3[rows.clone()].iter().copied(),
        ),
        tides: std::array::from_fn(|i| {
            difference(
                tides[rows.clone()].iter().map(|g| g[i]),
                published.tides_per_gyr2[rows.clone()].iter().map(|g| g[i]),
            )
        }),
    }
}
/// Our Hessians, evaluated at the published positions and times, against the
/// published density and tide columns over the given rows.
pub fn compare_field(
    hessians: &[[f64; 6]],
    time_unit_myr: f64,
    agama_g: f64,
    published: &PublishedSeries,
    rows: std::ops::Range<usize>,
) -> FieldComparison {
    assert_eq!(hessians.len(), published.positions_kpc.len());
    let factor = per_gyr2(time_unit_myr);
    let density: Vec<f64> = hessians
        .iter()
        .map(|&h| density_msun_pc3(h, agama_g))
        .collect();
    let tides: Vec<[f64; 6]> = hessians
        .iter()
        .zip(&published.positions_kpc)
        .map(|(&h, &position)| tide_parameters(position, h).map(|g| g * factor))
        .collect();
    compare_columns(&density, &tides, published, rows)
}

#[derive(Debug, Clone, Copy)]
pub struct TrajectoryComparison {
    pub radius_max_pc: f64,
    pub radius_rms_pc: f64,
    pub height_max_pc: f64,
    pub height_rms_pc: f64,
    pub azimuth_max_deg: f64,
    pub azimuth_end_deg: f64,
    /// Plane crossings found in each series (equal when the phases stay locked).
    pub plane_crossings: [usize; 2],
    /// Ours minus theirs at the earliest common plane crossing, in Myr.
    pub vertical_drift_myr: f64,
    /// Ours minus theirs at the earliest common radial maximum, in Myr.
    pub radial_drift_myr: f64,
}
#[derive(Debug, Clone, Copy)]
pub struct OrbitComparison {
    pub trajectory: TrajectoryComparison,
    pub field: FieldComparison,
}
fn cylindrical(positions: &[[f64; 3]]) -> (Vec<f64>, Vec<f64>) {
    let radius = positions.iter().map(|p| p[0].hypot(p[1])).collect();
    let mut azimuth: Vec<f64> = Vec::with_capacity(positions.len());
    for p in positions {
        let mut angle = p[1].atan2(p[0]);
        if let Some(&previous) = azimuth.last() {
            angle += ((previous - angle) / std::f64::consts::TAU).round() * std::f64::consts::TAU;
        }
        azimuth.push(angle);
    }
    (radius, azimuth)
}
/// Times (Myr) at which a series changes sign, by linear interpolation.
fn zero_crossings(times_myr: &[f64], values: &[f64]) -> Vec<f64> {
    (1..values.len())
        .filter(|&i| values[i - 1] * values[i] < 0.0)
        .map(|i| {
            let fraction = values[i - 1] / (values[i - 1] - values[i]);
            times_myr[i - 1] + fraction * (times_myr[i] - times_myr[i - 1])
        })
        .collect()
}
/// Times (Myr) of the local maxima of a series, by a parabola through three
/// samples.
fn maxima(times_myr: &[f64], values: &[f64]) -> Vec<f64> {
    (1..values.len() - 1)
        .filter(|&i| values[i] > values[i - 1] && values[i] >= values[i + 1])
        .map(|i| {
            let (a, b, c) = (values[i - 1], values[i], values[i + 1]);
            let shift = 0.5 * (a - c) / (a - 2.0 * b + c);
            times_myr[i] + shift * (times_myr[i + 1] - times_myr[i])
        })
        .collect()
}
fn last_offset(ours: &[f64], published: &[f64]) -> f64 {
    let common = ours.len().min(published.len());
    assert!(common > 0);
    ours[common - 1] - published[common - 1]
}
/// Our own orbit against the published one, row for row.
pub fn compare_orbit(
    orbit: &Orbit,
    time_unit_myr: f64,
    agama_g: f64,
    published: &PublishedSeries,
) -> OrbitComparison {
    let rows = published.times_gyr.len();
    assert!(orbit.times_myr.len() >= rows);
    for (ours, theirs) in orbit.times_myr.iter().zip(&published.times_gyr) {
        assert!(
            (ours - theirs * 1000.0).abs() < 1e-6,
            "rows must share times"
        );
    }
    let times = &orbit.times_myr[..rows];
    let (radius, azimuth) = cylindrical(&orbit.positions_kpc[..rows]);
    let (their_radius, their_azimuth) = cylindrical(&published.positions_kpc);
    let height: Vec<f64> = orbit.positions_kpc[..rows].iter().map(|p| p[2]).collect();
    let their_height: Vec<f64> = published.positions_kpc.iter().map(|p| p[2]).collect();
    let spread = |ours: &[f64], theirs: &[f64]| {
        let (mut max, mut sum) = (0.0_f64, 0.0);
        for (a, b) in ours.iter().zip(theirs) {
            max = max.max((a - b).abs());
            sum += (a - b) * (a - b);
        }
        (max, (sum / ours.len() as f64).sqrt())
    };
    let (radius_max, radius_rms) = spread(&radius, &their_radius);
    let (height_max, height_rms) = spread(&height, &their_height);
    let (azimuth_max, _) = spread(&azimuth, &their_azimuth);
    let crossings = zero_crossings(times, &height);
    let their_crossings = zero_crossings(times, &their_height);
    let factor = per_gyr2(time_unit_myr);
    let density: Vec<f64> = orbit.hessian[..rows]
        .iter()
        .map(|&h| density_msun_pc3(h, agama_g))
        .collect();
    let tides: Vec<[f64; 6]> = orbit.positions_kpc[..rows]
        .iter()
        .zip(&orbit.hessian)
        .map(|(&position, &h)| tide_parameters(position, h).map(|g| g * factor))
        .collect();
    OrbitComparison {
        trajectory: TrajectoryComparison {
            radius_max_pc: radius_max * 1e3,
            radius_rms_pc: radius_rms * 1e3,
            height_max_pc: height_max * 1e3,
            height_rms_pc: height_rms * 1e3,
            azimuth_max_deg: azimuth_max.to_degrees(),
            azimuth_end_deg: (azimuth[rows - 1] - their_azimuth[rows - 1]).to_degrees(),
            plane_crossings: [crossings.len(), their_crossings.len()],
            vertical_drift_myr: last_offset(&crossings, &their_crossings),
            radial_drift_myr: last_offset(&maxima(times, &radius), &maxima(times, &their_radius)),
        },
        field: compare_columns(&density, &tides, published, 0..rows),
    }
}
