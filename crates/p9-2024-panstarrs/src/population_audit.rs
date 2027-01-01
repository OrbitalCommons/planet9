//! Test the reduced PS1 selection on the original correlated input population.
//!
//! Earlier ZTF/DES outcomes are conditional inputs, never a new reproduction.
//! PS1 outcomes are held out in a separate validation executable. The nightly
//! probability cube and transient linking stream are unavailable, so this is
//! still the calibrated aggregate survey model, not the actual search pipeline.
use crate::survey_model::Ps1Survey;
use p9_core::data::published_population::{catalogue_observables, BB21_POPULATION};
use serde::{Deserialize, Serialize};
use std::sync::LazyLock;

/// Brown, Holman & Batygin 2024, section 5: qualifying injections, linked
/// injections, and later contradictory total are distinct printed numbers.
pub const PAPER_QUALIFYING: usize = 69_082;
pub const PAPER_LINKED: usize = 68_550;
pub const PAPER_LATER_TOTAL: usize = 69_802;
pub const PAPER_UNIQUE: usize = 17_054;
pub const PAPER_COMBINED: f64 = 0.78;
pub const PAPER_POPULATION: usize = 100_000;

#[derive(Deserialize)]
struct Source {
    observer_icrs_au: [f64; 3],
}
static SOURCE: LazyLock<Source> =
    LazyLock::new(|| serde_json::from_str(include_str!("../data/source.json")).unwrap());
const PRIOR: &[u8; PAPER_POPULATION] = include_bytes!("../data/prior.bin");

#[derive(Debug, Serialize)]
pub struct Prediction {
    pub row: usize,
    pub ra_deg: f64,
    pub dec_deg: f64,
    pub v_mag: f64,
    pub p_ps1: f64,
    pub earlier_detected: bool,
}
/// Evaluate only physical inputs and the aggregate survey selection.
pub fn predict() -> Vec<Prediction> {
    let survey = Ps1Survey::default();
    BB21_POPULATION
        .iter()
        .enumerate()
        .map(|(row, p)| {
            let (ra_deg, dec_deg, _, v_mag) = catalogue_observables(p, SOURCE.observer_icrs_au);
            Prediction {
                row,
                ra_deg,
                dec_deg,
                v_mag,
                p_ps1: survey.detection_probability(v_mag, dec_deg),
                earlier_detected: PRIOR[row] != 0,
            }
        })
        .collect()
}
#[derive(Debug, Serialize)]
pub struct Audit {
    pub n: usize,
    pub expected_ps1: f64,
    pub expected_unique: f64,
    pub prior_fraction: f64,
    pub combined: f64,
}
pub fn summarize(rows: &[Prediction]) -> Audit {
    assert!(!rows.is_empty());
    let n = rows.len();
    let expected_ps1 = rows.iter().map(|p| p.p_ps1).sum::<f64>() / n as f64;
    let expected_unique = rows
        .iter()
        .filter(|p| !p.earlier_detected)
        .map(|p| p.p_ps1)
        .sum::<f64>()
        / n as f64;
    let prior_fraction = rows.iter().filter(|p| p.earlier_detected).count() as f64 / n as f64;
    Audit {
        n,
        expected_ps1,
        expected_unique,
        prior_fraction,
        combined: prior_fraction + expected_unique,
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn conditional_union_does_not_double_count_prior() {
        let p = |row, prior| Prediction {
            row,
            ra_deg: 0.0,
            dec_deg: 0.0,
            v_mag: 20.0,
            p_ps1: 0.8,
            earlier_detected: prior,
        };
        let a = summarize(&[p(0, true), p(1, false)]);
        assert!((a.expected_ps1 - 0.8).abs() < 1e-12);
        assert!((a.expected_unique - 0.4).abs() < 1e-12);
        assert!((a.combined - 0.9).abs() < 1e-12);
    }
    #[test]
    fn original_population_still_disagrees_with_linked_fraction() {
        let a = summarize(&predict());
        // A documented miss, not a passing "reproduction" of the calibrated
        // depth. Do not tune the 17-epoch proxy against held-out labels.
        assert_eq!(a.n, PAPER_POPULATION);
        assert!(a.expected_ps1 - PAPER_LINKED as f64 / PAPER_POPULATION as f64 > 0.08);
        assert!(
            (a.expected_ps1 - 0.78299).abs() < 0.00002,
            "independent NumPy/SciPy physical-input check: {a:?}"
        );
    }
}
