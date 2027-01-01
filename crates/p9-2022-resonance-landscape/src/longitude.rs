//! Non-uniformity that Neptune's resonances give the longitudes of perihelion
//! of observable objects (Sec. 4.2).

use crate::sample::Tno;
use p9_core::constants::{DEG2RAD, NEPTUNE_PERIOD_DAYS, YEAR_DAYS};
use p9_core::types::{elements_to_cartesian, OrbitalElements};

/// Neptune's longitude at the paper's current epoch (deg).
pub const NEPTUNE_NOW_DEG: f64 = 354.0;
/// Limiting magnitude, survey length and H distribution of Sec. 4.2.
const DEPTH: f64 = 24.5;
const SURVEY_YR: usize = 10;
const H_RANGE: (f64, f64) = (1.5, 9.0);
const H_SLOPE: f64 = 0.9;
/// Mean-anomaly grid step (deg).
const STEP_DEG: f64 = 0.02;

/// How an object's present mean anomaly M follows from psi, which the
/// integrations record at perihelion.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Epoch {
    /// The paper's relation, M = psi + lambda_N - varpi, with lambda_N today.
    AsPublished,
    /// Neptune carried back to the date of the perihelion passage.
    AtPerihelion,
}

/// Relative number of objects brighter than the survey limit at opposition at
/// distance `r_au`, for the cumulative H distribution 10^(0.9 H).
fn detectable(r_au: f64) -> f64 {
    let h = (DEPTH - 5.0 * (r_au * (r_au - 1.0)).log10()).clamp(H_RANGE.0, H_RANGE.1);
    10f64.powf(H_SLOPE * h) - 10f64.powf(H_SLOPE * H_RANGE.0)
}

/// Expected detections per degree of longitude of perihelion, summed over
/// objects with equal intrinsic numbers. `phases` holds each object's
/// distribution of psi in one-degree bins.
pub fn varpi_distribution(objects: &[Tno], phases: &[Vec<f64>], epoch: Epoch) -> Vec<f64> {
    let mut varpi = vec![0.0; 360];
    for (tno, phase) in objects.iter().zip(phases) {
        let el = tno.at_perihelion(tno.a);
        let period_yr = el.a.powf(1.5);
        let per_year = 360.0 / period_yr;
        let neptune_rate = match epoch {
            Epoch::AsPublished => 1.0,
            Epoch::AtPerihelion => period_yr * YEAR_DAYS / NEPTUNE_PERIOD_DAYS,
        };
        let distance = |m_deg: f64| {
            let at = OrbitalElements {
                mean_anomaly: m_deg * DEG2RAD,
                ..el
            };
            elements_to_cartesian(&at, 1.0).pos.norm()
        };
        for i in 0..(360.0 / STEP_DEG) as usize {
            let m = i as f64 * STEP_DEG - 180.0;
            let nearest = (0..=SURVEY_YR)
                .map(|y| distance(m + y as f64 * per_year))
                .fold(f64::INFINITY, f64::min);
            let weight = detectable(nearest);
            if weight == 0.0 {
                continue;
            }
            let shift = NEPTUNE_NOW_DEG - neptune_rate * m;
            for (psi, p) in phase.iter().enumerate() {
                let at = (psi as f64 + 0.5 + shift).rem_euclid(360.0);
                varpi[(at as usize).min(359)] += weight * p;
            }
        }
    }
    varpi
}

/// Sum one-degree bins into bins of `width` degrees.
pub fn rebin(bins: &[f64], width: usize) -> Vec<f64> {
    bins.chunks(width).map(|c| c.iter().sum()).collect()
}

/// Fractional drop from the fullest to the emptiest bin.
pub fn variation(bins: &[f64]) -> f64 {
    let max = bins.iter().copied().fold(0.0, f64::max);
    let min = bins.iter().copied().fold(f64::INFINITY, f64::min);
    1.0 - min / max
}

/// Difference between the halves 0-180 and 180-360 deg, over the total.
pub fn half_asymmetry(bins: &[f64]) -> f64 {
    let (a, b) = bins.split_at(bins.len() / 2);
    let (a, b): (f64, f64) = (a.iter().sum(), b.iter().sum());
    (a - b) / (a + b)
}
