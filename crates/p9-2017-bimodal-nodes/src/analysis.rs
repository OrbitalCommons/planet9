//! Sample selection, histogram rules and the resonance reading of the gap.

use p9_core::analysis::resonance::resonance_semi_major_axis;

use crate::tables::{CentaurRow, EtnoRow, TABLE1, TABLE2};

/// Section 4: objects "with relative errors in the value of the semimajor
/// axis greater than 50 per cent" are removed.
pub const MAX_RELATIVE_A_ERROR: f64 = 0.5;

/// Section 4: the objects the paper names as removed by that rule.
pub const PAPER_EXCLUDED: [&str; 5] = [
    "2003 SS422",
    "2014 FE72",
    "2006 UL321",
    "2012 KA51",
    "2016 FL59",
];

/// Sections 3 and 5: "nodal distances in the range (200, 250) au seem to be
/// avoided".
pub const AVOIDED_RANGE_AU: (f64, f64) = (200.0, 250.0);

/// True when the rule σ_a/a > 50 % (or a missing σ_a) removes the object.
pub fn fails_a_error_cut(a: f64, sigma_a: Option<f64>) -> bool {
    match sigma_a {
        Some(s) => s / a > MAX_RELATIVE_A_ERROR,
        None => true,
    }
}

/// ETNOs kept by the σ_a/a rule applied literally to Table 1.
pub fn etnos_passing_cut() -> Vec<&'static EtnoRow> {
    TABLE1
        .iter()
        .filter(|r| !fails_a_error_cut(r.a, Some(r.sigma_a)))
        .collect()
}

/// Extreme Centaurs kept by the σ_a/a rule applied literally to Table 2.
pub fn centaurs_passing_cut() -> Vec<&'static CentaurRow> {
    TABLE2
        .iter()
        .filter(|r| !fails_a_error_cut(r.a, r.sigma_a))
        .collect()
}

/// True for an object that is not on the paper's named list of removals.
pub fn kept_by_named_exclusions(name: &str) -> bool {
    !PAPER_EXCLUDED.contains(&name)
}

/// ETNOs and Centaurs kept when only the paper's named list is removed.
pub fn counts_after_named_exclusions() -> (usize, usize) {
    (
        TABLE1
            .iter()
            .filter(|r| kept_by_named_exclusions(r.name))
            .count(),
        TABLE2
            .iter()
            .filter(|r| kept_by_named_exclusions(r.name))
            .count(),
    )
}

/// Freedman–Diaconis bin width 2 IQR n^(−1/3) (Section 2).
pub fn freedman_diaconis_width(iqr: f64, n: usize) -> f64 {
    2.0 * iqr * (n as f64).powf(-1.0 / 3.0)
}

/// Semimajor axis of a planet whose interior j:k resonance (j > k: the small
/// body makes j orbits per k of the planet) sits at `a_node`. Inverts
/// `resonance_semi_major_axis(k, j, a_planet) = a_planet (k/j)^{2/3}`.
pub fn planet_for_interior_resonance(a_node: f64, j: u32, k: u32) -> f64 {
    a_node / resonance_semi_major_axis(k, j, 1.0)
}
