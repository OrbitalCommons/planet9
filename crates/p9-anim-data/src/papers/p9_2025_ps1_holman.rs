//! Correctly distinguish a catalogue-linking search from a brightness diagnostic.
use crate::comparison::Comparison;
use p9_2025_ps1_holman::exclusion::{predict, summarize};
use p9_2025_ps1_holman::published::{
    EARLIER_PS1, EXPOSURES, NEW_OBJECTS, OBJECTS, POPULATION, RECOVERED,
};
use p9_2025_ps1_holman::survey_model::Ps1CatalogueSurvey;
use serde_json::{Value, json};

pub fn export() -> Value {
    let model = Ps1CatalogueSurvey::default();
    let rows = predict(&model);
    let summary = summarize(&rows);
    let lo = rows
        .iter()
        .map(|r| r.v_mag)
        .fold(f64::INFINITY, f64::min)
        .floor();
    let hi = rows
        .iter()
        .map(|r| r.v_mag)
        .fold(f64::NEG_INFINITY, f64::max)
        .ceil();
    let width = 0.5;
    let n = ((hi - lo) / width).ceil() as usize;
    let mut counts = vec![0usize; n];
    let mut eligible = vec![0usize; n];
    for r in &rows {
        let k = (((r.v_mag - lo) / width).floor() as usize).min(n - 1);
        counts[k] += 1;
        if r.efficiency >= 0.5 {
            eligible[k] += 1;
        }
    }
    let old: Value = serde_json::from_str(include_str!(
        "../../../p9-2025-ps1-holman/data/superseded.json"
    ))
    .unwrap();
    json!({"model":model,"summary":summary,"brightness_above_half":summary.above_half_fraction,
        "published_fraction":RECOVERED as f64/POPULATION as f64,
        "published":{"recovered":RECOVERED,"population":POPULATION,"earlier_ps1":EARLIER_PS1,
            "objects":OBJECTS,"new_objects":NEW_OBJECTS,"exposures":EXPOSURES},
        "histogram":{"v_centres":(0..n).map(|k|lo+(k as f64+0.5)*width).collect::<Vec<_>>(),
            "counts":counts,"above_half_counts":eligible,"bin_width":width,"v_min":lo,"v_max":hi},
        "superseded":old,
        "comparison":Comparison::ContextOnly.evaluate(summary.above_half_fraction,
            "brightness screen, not the unavailable linking model")})
}
