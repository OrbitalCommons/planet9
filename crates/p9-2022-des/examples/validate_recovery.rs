//! Held-out object-by-object comparison, deliberately outside the model library.
//! simulate() completes before this executable reads any DES reference labels.
use p9_2022_des::observed::{simulate, Outcome};
use serde::Serialize;

#[derive(Default, Debug, Serialize)]
struct Confusion {
    true_positive: usize,
    false_positive: usize,
    false_negative: usize,
    true_negative: usize,
}
impl Confusion {
    fn add(&mut self, predicted: bool, published: bool) {
        match (predicted, published) {
            (true, true) => self.true_positive += 1,
            (true, false) => self.false_positive += 1,
            (false, true) => self.false_negative += 1,
            (false, false) => self.true_negative += 1,
        }
    }
}
#[derive(Serialize)]
struct Validation {
    seed: u64,
    next_model_seed: u64,
    n_objects: usize,
    des: Confusion,
    additional_beyond_ztf: Confusion,
    model_seed_comparison: Confusion,
    published_des: usize,
    published_des_only: usize,
    published_detected_but_outside_our_fields: usize,
    published_detected_but_misses_our_ccds: usize,
    false_positive_examples: Vec<usize>,
    false_negative_examples: Vec<usize>,
}
fn compare(outcomes: &[Outcome], flags: &[u8], seed: u64) -> Validation {
    let mut v = Validation {
        seed,
        next_model_seed: seed + 1,
        model_seed_comparison: Confusion::default(),
        n_objects: outcomes.len(),
        des: Confusion::default(),
        additional_beyond_ztf: Confusion::default(),
        published_des: 0,
        published_des_only: 0,
        published_detected_but_outside_our_fields: 0,
        published_detected_but_misses_our_ccds: 0,
        false_positive_examples: Vec::new(),
        false_negative_examples: Vec::new(),
    };
    for o in outcomes {
        let label = flags[o.index];
        let target = label & 2 != 0;
        let prior = label & 1 != 0;
        assert_eq!(
            prior, o.published_ztf,
            "earlier ZTF prior must refer to the same input row"
        );
        v.des.add(o.recovered, target);
        v.additional_beyond_ztf
            .add(o.recovered && !prior, target && !prior);
        if target {
            v.published_des += 1;
            if !prior {
                v.published_des_only += 1;
            }
            if !o.crosses_field {
                v.published_detected_but_outside_our_fields += 1;
            }
            if !o.crosses_ccd {
                v.published_detected_but_misses_our_ccds += 1;
            }
        }
        if o.recovered && !target && v.false_positive_examples.len() < 20 {
            v.false_positive_examples.push(o.index);
        }
        if !o.recovered && target && v.false_negative_examples.len() < 20 {
            v.false_negative_examples.push(o.index);
        }
    }
    v
}
fn main() {
    let seed = std::env::args()
        .nth(1)
        .map(|s| s.parse().unwrap())
        .unwrap_or(2022);
    let outcomes = simulate(100000, seed);
    let alternate = simulate(100000, seed + 1);
    let flags = include_bytes!("../../p9-core/data/bb21/validation_flags.bin");
    assert_eq!(flags.len(), 100000);
    let mut result = compare(&outcomes, flags, seed);
    for (a, b) in outcomes.iter().zip(&alternate) {
        assert_eq!(a.index, b.index);
        result.model_seed_comparison.add(a.recovered, b.recovered);
    }
    println!("{}", serde_json::to_string_pretty(&result).unwrap());
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn confusion_cells_distinguish_equal_totals_from_equal_objects() {
        let mut c = Confusion::default();
        for (predicted, published) in [(true, true), (true, false), (false, true), (false, false)] {
            c.add(predicted, published);
        }
        assert_eq!(
            (
                c.true_positive,
                c.false_positive,
                c.false_negative,
                c.true_negative
            ),
            (1, 1, 1, 1)
        );
        // Both totals are two, but only one detected object is shared.
        assert_eq!(
            c.true_positive + c.false_positive,
            c.true_positive + c.false_negative
        );
        assert_ne!(c.false_positive + c.false_negative, 0);
    }
}
