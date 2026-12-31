//! Held-out labels are used only after computing the static map classification.
use p9_2021_ztf::depth_map::{coverage, evaluate_population, DepthClass};
use serde_json::json;
fn main() {
    let objects = evaluate_population();
    let flags = include_bytes!("../../p9-core/data/bb21/validation_flags.bin");
    let (mut tp, mut fp, mut fn_, mut tn, mut unknown_positive, mut unknown_negative) =
        (0, 0, 0, 0, 0, 0);
    for o in &objects {
        let positive = flags[o.row] & 1 != 0;
        match (o.class, positive) {
            (DepthClass::BrighterThanLimit, true) => tp += 1,
            (DepthClass::BrighterThanLimit, false) => fp += 1,
            (DepthClass::FainterThanLimit, true) => fn_ += 1,
            (DepthClass::FainterThanLimit, false) => tn += 1,
            (_, true) => unknown_positive += 1,
            (_, false) => unknown_negative += 1,
        }
    }
    println!("{}", serde_json::to_string_pretty(&json!({
        "scope": "static threshold diagnostic, not nightly recovery or exclusion",
        "coverage": coverage(&objects),
        "mapped_confusion": {"tp":tp,"fp":fp,"fn":fn_,"tn":tn},
        "unclassified": {"author_recovered":unknown_positive,"author_not_recovered":unknown_negative},
    })).unwrap());
}
