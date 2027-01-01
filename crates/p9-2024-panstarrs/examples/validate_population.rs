use p9_2024_panstarrs::population_audit::{predict, summarize};
use serde_json::json;
fn main() {
    let predictions = predict();
    let held_out = include_bytes!("../data/held_out_ps1.bin");
    let (mut tp, mut fp, mut fn_, mut tn) = (0, 0, 0, 0);
    let mut reference_total = 0;
    let mut reference_unique = 0;
    let mut reference_union = 0;
    let mut brier = 0.0;
    for p in &predictions {
        let real = held_out[p.row] != 0;
        let predicted = p.p_ps1 >= 0.5;
        match (predicted, real) {
            (true, true) => tp += 1,
            (true, false) => fp += 1,
            (false, true) => fn_ += 1,
            (false, false) => tn += 1,
        }
        reference_total += usize::from(real);
        reference_unique += usize::from(real && !p.earlier_detected);
        reference_union += usize::from(real || p.earlier_detected);
        brier += (p.p_ps1 - f64::from(real)).powi(2);
    }
    println!("{}",serde_json::to_string_pretty(&json!({
        "model":summarize(&predictions),
        "scope":"aggregate calibrated proxy, not nightly recovery",
        "classification_threshold":0.5,
        "confusion":{"tp":tp,"fp":fp,"fn":fn_,"tn":tn},
        "brier_score":brier/predictions.len() as f64,
        "author_flags":{"ps1":reference_total,"ps1_unique":reference_unique,"combined":reference_union},
    })).unwrap());
}
