//! Reproduction of C. de la Fuente Marcos & R. de la Fuente Marcos (2021),
//! "Memories of past close encounters in extreme trans-Neptunian space:
//! Finding unseen planets using pure random searches", A&A 646, L14
//! (arXiv:2102.02220).
//!
//! # What the paper does
//!
//! A purely geometric search for planets that could recently have had close
//! encounters with several known extreme TNOs (ETNOs). For 2×10¹⁰ random
//! planetary orbits per experiment (Eq. A.4: `q_p` uniform in `(x, 1000)` AU,
//! `e_p < 0.9`, `i_p < 80°`, Ω_p and ω_p uniform), the authors compute the
//! mutual nodal distances (Eqs. A.1–A.3) to a synthetic set of the 39 ETNOs of
//! Table B.1, each drawn from its barycentric elements and 1σ errors
//! (Eq. B.1). A planetary orbit is kept when at least 5 synthetic ETNOs have a
//! nodal distance under 5 AU (`x = 300` AU), 7.5 AU (`x = 400`) or 10 AU
//! (`x = 500, 600`); Appendix E repeats it for `x = 200` AU with 2 AU.
//!
//! # Headline numbers and where they are
//!
//! - Recorded orbits out of 2×10¹⁰ (Sect. 3 and Fig. 1 caption; Appendix E):
//!   20304 (`q_p > 300`), 5671 (`> 400`), 2635 (`> 500`), 56 (`> 600`),
//!   8234 (`> 200`). Sect. 4: the `> 300` count is 3.6 times the `> 400` one.
//! - Medians of the recorded orbits (Table 1; Appendix E for `> 200`).
//! - Aphelion census (Sect. 3): of the 39 ETNOs, 9 have `Q < 300` AU, 18 have
//!   `Q < 400` AU and 23 have `Q < 500` AU.
//! - Eccentricities span 0.69–0.97 (abstract, Sect. 1); orbital periods span
//!   1867–50116 yr (Sect. 2); 5 objects are "at least 13% of the sample"
//!   (Sect. 4).
//! - Hill radii motivating the thresholds (Sect. 2.1): 4.5 AU for 2 M⊕ at
//!   `a_p = 400` AU, `e_p = 0.1`; 9.2 AU for 5 M⊕ at `a_p = 542` AU,
//!   `e_p = 0.01`; Appendix E: 2.2 AU for 1 M⊕ at `a_p = 200` AU, `e_p = 0.1`.
//!
//! # Model and simplifications
//!
//! [`nodal`] implements Eqs. (A.1)–(A.3) exactly (checked against an
//! independent vector construction); [`search`] implements Eqs. (A.4) and
//! (B.1) and the ≥ 5 count. [`data::TABLE_B1`] is Table B.1 as printed.
//! Differences from the paper:
//!
//! - Synthetic ETNO sets come from a pre-drawn pool of
//!   [`search::SYNTHETIC_POOL`] sets rather than a fresh draw per trial, and
//!   draws with `a ≤ 0` or `e ∉ [0, 1)` are re-drawn (the paper is silent).
//! - The default tests run 10⁸ trials and rescale; the paper-scale 2×10¹⁰ per
//!   experiment (~25 min each on 20 cores) is not run. The `#[ignore]` test
//!   runs 2×10⁹ per experiment (~11 min).
//! - Hill radii use the pericentre distance, `r_H = a(1 − e)(m/3M☉)^{1/3}`,
//!   which reproduces the Sect. 2.1 values; the Appendix E value (2.2 AU)
//!   matches the aphelion distance instead, and is reported as not reproduced.
//!
//! # Results (seed 1, 2×10⁹ trials, rescaled to 2×10¹⁰)
//!
//! Counts 20070 / 5440 / 2630 / 40 / 7340 against 20304 / 5671 / 2635 / 56 /
//! 8234; ratio 3.69 against 3.6; Table 1 and Appendix E medians within a few
//! AU and degrees. Not reproduced: the `q_p > 200` count (0.89, 3.3σ), the
//! aphelion census at 300 and 500 AU (7 and 22 against 9 and 23), the period
//! range (1840–60946 yr from Table B.1 against 1867–50116 yr) and the
//! Appendix E Hill radius. See `tests/headline.rs` for each.

pub mod data;
pub mod nodal;
pub mod search;

use p9_core::constants::{EARTH_MASS_SOLAR, GM_SUN, YEAR_DAYS};
use std::f64::consts::TAU;

use search::Experiment;

/// Trials per experiment in the paper (Sect. 2.1, Appendix A).
pub const PUBLISHED_TRIALS: f64 = 2.0e10;

/// One experiment with its published count of recorded orbits.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PublishedExperiment {
    pub experiment: Experiment,
    /// Recorded orbits (≥ 5 encounters) out of [`PUBLISHED_TRIALS`].
    pub recorded: u32,
}

const fn published(q_min_au: f64, threshold_au: f64, recorded: u32) -> PublishedExperiment {
    PublishedExperiment {
        experiment: Experiment {
            q_min_au,
            threshold_au,
        },
        recorded,
    }
}

/// Sect. 3 / Fig. 1 caption: `q_p > 300` AU, 5 AU, 20304 orbits.
pub const Q300: PublishedExperiment = published(300.0, 5.0, 20304);
/// `q_p > 400` AU, 7.5 AU, 5671 orbits.
pub const Q400: PublishedExperiment = published(400.0, 7.5, 5671);
/// `q_p > 500` AU, 10 AU, 2635 orbits.
pub const Q500: PublishedExperiment = published(500.0, 10.0, 2635);
/// `q_p > 600` AU, 10 AU, 56 orbits.
pub const Q600: PublishedExperiment = published(600.0, 10.0, 56);
/// Appendix E: `q_p > 200` AU, 2 AU, 8234 orbits.
pub const Q200: PublishedExperiment = published(200.0, 2.0, 8234);

/// Sect. 4: the `q_p > 300` count is 3.6 times the `q_p > 400` count.
pub const PUBLISHED_RATIO_300_400: f64 = 3.6;

/// Medians (a AU, e, i°, Ω°, ω°) of the recorded orbits: Table 1 for
/// `q_p > 300` and `q_p > 400`.
pub const PUBLISHED_MEDIANS_300: [f64; 5] = [375.0, 0.10, 20.0, 167.0, 135.0];
pub const PUBLISHED_MEDIANS_400: [f64; 5] = [489.0, 0.10, 24.0, 157.0, 124.0];
/// Appendix E medians for `q_p > 200`.
pub const PUBLISHED_MEDIANS_200: [f64; 5] = [272.0, 0.12, 28.0, 194.0, 179.0];

/// Sect. 3: ETNOs with aphelion below 300, 400 and 500 AU.
pub const PUBLISHED_APHELION_COUNTS: [(f64, usize); 3] = [(300.0, 9), (400.0, 18), (500.0, 23)];

/// Abstract / Sect. 1: eccentricity range of the known ETNOs.
pub const PUBLISHED_E_RANGE: (f64, f64) = (0.69, 0.97);
/// Sect. 2: orbital period range of the known ETNOs (yr).
pub const PUBLISHED_PERIOD_RANGE_YR: (f64, f64) = (1867.0, 50116.0);
/// Sect. 4: groups of ≥ 5 ETNOs are "at least 13% of the sample".
pub const PUBLISHED_FRACTION_OF_FIVE: f64 = 0.13;

/// Sect. 2.1 and Appendix E Hill radii: (mass M⊕, a_p AU, e_p, r_H AU).
pub const PUBLISHED_HILL: [(f64, f64, f64, f64); 3] = [
    (2.0, 400.0, 0.1, 4.5),
    (5.0, 542.0, 0.01, 9.2),
    (1.0, 200.0, 0.1, 2.2),
];

/// Hill radius at pericentre, `a(1 − e)(m / 3M☉)^{1/3}`, for a planet of
/// `mass_earth` Earth masses.
pub fn pericentre_hill_radius(mass_earth: f64, a: f64, e: f64) -> f64 {
    a * (1.0 - e) * (mass_earth * EARTH_MASS_SOLAR / 3.0).cbrt()
}

/// Keplerian period in years about one solar mass.
pub fn period_years(a: f64) -> f64 {
    TAU * (a.powi(3) / GM_SUN).sqrt() / YEAR_DAYS
}
