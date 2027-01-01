//! Labelled reference constants from Beust (2016), arXiv:1605.02473.
//!
//! These are the paper's stated values, kept as named constants so the
//! computed quantities can be compared against them in tests without any of
//! them being used as an input or hard-coded answer.

use p9_core::constants::DEG2RAD;
use p9_core::types::P9Params;

/// Nominal Planet Nine used in Beust's secular study, following Batygin &
/// Brown (2016): m₉ = 10 M⊕, a₉ = 700 AU, e₉ = 0.6. (Beust scans a range of
/// configurations; this is the fiducial.)
pub fn nominal_p9() -> P9Params {
    P9Params::nominal_2016()
}

/// The libration islands the paper reports are **apsidally anti-aligned**:
/// the center of the libration of Δϖ = ϖ − ϖ₉ sits at π (180°).
pub const ANTI_ALIGNED_CENTER_RAD: f64 = std::f64::consts::PI;
pub const ANTI_ALIGNED_CENTER_DEG: f64 = 180.0;

/// The islands occur at **high eccentricity** (the abstract's phrase). Beust's
/// portraits place the anti-aligned libration zone above e ≈ 0.6 for the
/// distant (a ≳ 200 AU) test particles relevant to the ETNO sample.
pub const HIGH_ECCENTRICITY_THRESHOLD: f64 = 0.6;

/// Representative distant-ETNO semi-major axis the paper's portraits target
/// (the clustered objects have a from ~250 to ~500 AU). Used only as a
/// portrait location, not as an answer.
pub const REPRESENTATIVE_ETNO_A_AU: f64 = 250.0;

/// Orders k printed in Table 1.
pub const TABLE1_ORDERS: [usize; 7] = [2, 3, 4, 5, 10, 20, 50];

/// Planet Nine of Table 1: a' = 700 AU, e' = 0.6, with Δϖ = 0.
pub const TABLE1_PLANET_A_AU: f64 = 700.0;
pub const TABLE1_PLANET_E: f64 = 0.6;

/// Table 1 as printed: (a in AU, e, [h_k for k in `TABLE1_ORDERS`]).
/// The first column's h_2 is printed as −0.046, the same as the h_3 beside
/// it; the paper's own closed form (A.9) gives +0.205 there.
pub const TABLE1: [(f64, f64, [f64; 7]); 4] = [
    (
        450.0,
        0.1,
        [-0.046, -0.046, 0.189, -0.105, 1.15, 110.6, 7.35e8],
    ),
    (
        450.0,
        0.6,
        [0.311, -0.348, 0.690, -1.28, 55.0, 2.55e5, 1.33e17],
    ),
    (
        150.0,
        0.1,
        [
            2.27e-2, -1.70e-3, 2.33e-3, -4.32e-4, 1.94e-5, 3.17e-8, 1.02e-15,
        ],
    ),
    (
        150.0,
        0.6,
        [
            3.45e-2, -1.29e-2, 8.52e-3, -5.26e-3, 9.32e-4, 7.32e-5, 1.86e-7,
        ],
    ),
];

/// Convenience: anti-aligned center in radians from a degree literal, so the
/// 180° figure and the π constant are pinned to be consistent.
pub fn anti_aligned_center_rad_from_deg() -> f64 {
    ANTI_ALIGNED_CENTER_DEG * DEG2RAD
}
