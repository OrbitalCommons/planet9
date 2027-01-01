//! Original-population brightness screen; this does not infer search exclusions.
//! No Brown 2024 recovery flag is used as a Holman 2025 outcome.
use crate::survey_model::Ps1CatalogueSurvey;
use p9_core::data::published_population::{catalogue_observables, BB21_POPULATION};
use serde::Serialize;
#[derive(Serialize, Debug)]
pub struct BrightnessPrediction {
    pub ra_deg: f64,
    pub dec_deg: f64,
    pub v_mag: f64,
    pub efficiency: f64,
}
#[derive(Serialize, Debug)]
pub struct BrightnessSummary {
    pub n: usize,
    pub mean_efficiency: f64,
    pub above_half_fraction: f64,
    pub above_half_count: usize,
}
pub fn summarize(rows: &[BrightnessPrediction]) -> BrightnessSummary {
    assert!(!rows.is_empty());
    let n = rows.len();
    BrightnessSummary {
        n,
        mean_efficiency: rows.iter().map(|r| r.efficiency).sum::<f64>() / n as f64,
        above_half_count: rows.iter().filter(|r| r.efficiency >= 0.5).count(),
        above_half_fraction: rows.iter().filter(|r| r.efficiency >= 0.5).count() as f64 / n as f64,
    }
}
/// Fixed-epoch snapshot using the independently generated ERFA Earth-Sun
/// observer vector recorded in data/source.json, not a survey-date propagation.
pub fn predict(survey: &Ps1CatalogueSurvey) -> Vec<BrightnessPrediction> {
    let source: serde_json::Value =
        serde_json::from_str(include_str!("../data/source.json")).unwrap();
    let observer = std::array::from_fn(|i| source["observer_icrs_au"][i].as_f64().unwrap());
    BB21_POPULATION
        .iter()
        .map(|p| {
            let (ra_deg, dec_deg, _, v_mag) = catalogue_observables(p, observer);
            BrightnessPrediction {
                ra_deg,
                dec_deg,
                v_mag,
                efficiency: survey.color_averaged_efficiency(v_mag, dec_deg),
            }
        })
        .collect()
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn threshold_count_is_not_the_mean_probability() {
        let row = |p| BrightnessPrediction {
            ra_deg: 0.,
            dec_deg: 0.,
            v_mag: 22.,
            efficiency: p,
        };
        let result = summarize(&[row(0.9), row(0.4)]);
        assert!((result.mean_efficiency - 0.65).abs() < 1e-12);
        assert_eq!(result.above_half_fraction, 0.5);
    }
    #[test]
    fn original_inputs_have_full_population_and_finite_predictions() {
        let rows = predict(&Ps1CatalogueSurvey::default());
        assert_eq!(rows.len(), 100000);
        assert!(rows
            .iter()
            .all(|r| r.v_mag.is_finite() && (0.0..=1.0).contains(&r.efficiency)));
    }
}
