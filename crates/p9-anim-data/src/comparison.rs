//! Ledger comparison semantics. Limits are inclusive; a different experiment
//! is context, not a failed reproduction. Bounds stay in the paper export;
//! the renderer receives only a verdict and a short explanation.

use serde_json::{Value, json};

pub enum Comparison {
    UpperLimit(f64),
    #[allow(
        dead_code,
        reason = "the ledger's comparison kinds include lower_limit; no paper uses one yet"
    )]
    LowerLimit(f64),
    #[allow(
        dead_code,
        reason = "the ledger's comparison kinds include range; no paper uses one yet"
    )]
    Range {
        lower: f64,
        upper: f64,
    },
    ContextOnly,
}

impl Comparison {
    pub fn evaluate(&self, reproduced: f64, note: &str) -> Value {
        assert!(reproduced.is_finite(), "comparison needs a finite result");
        let (kind, within) = match *self {
            Self::UpperLimit(upper) => {
                assert!(upper.is_finite());
                ("upper_limit", Some(reproduced <= upper))
            }
            Self::LowerLimit(lower) => {
                assert!(lower.is_finite());
                ("lower_limit", Some(reproduced >= lower))
            }
            Self::Range { lower, upper } => {
                assert!(lower.is_finite() && upper.is_finite() && lower <= upper);
                ("range", Some((lower..=upper).contains(&reproduced)))
            }
            Self::ContextOnly => ("context_only", None),
        };
        json!({"kind": kind, "within": within, "note": note})
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn limits_and_ranges_do_not_require_matching_a_point() {
        assert_eq!(
            Comparison::UpperLimit(0.05).evaluate(0.01, "")["within"],
            true
        );
        assert_eq!(
            Comparison::UpperLimit(0.05).evaluate(0.05, "")["within"],
            true
        );
        assert_eq!(
            Comparison::UpperLimit(0.05).evaluate(0.06, "")["within"],
            false
        );
        assert_eq!(
            Comparison::LowerLimit(10.0).evaluate(15.0, "")["within"],
            true
        );
        let range = Comparison::Range {
            lower: 10.0,
            upper: 20.0,
        };
        for value in [10.0, 15.0, 20.0] {
            assert_eq!(range.evaluate(value, "")["within"], true);
        }
        assert_eq!(range.evaluate(21.0, "")["within"], false);
        assert!(Comparison::ContextOnly.evaluate(0.01, "different run length")["within"].is_null());
    }
}
