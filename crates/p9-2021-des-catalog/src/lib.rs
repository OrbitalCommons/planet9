//! Reproduction of Bernardinelli et al. (2021),
//! "A search for trans-Neptunian objects with the six-year Dark Energy Survey"
//! (arXiv:2109.03758).
//!
//! The journal release has 812 TNOs (458 new), plus a Centaur and comet;
//! the 2021 preprint had 815 TNOs (461 new). This crate now selects all 16
//! extreme TNOs directly from the journal FITS table (a>150 AU, q>30 AU).
//! The former eight-row hand table even included RF98, absent from that Y6
//! release. Source checksums and the small derivation are in data/.
//!
//! `replay` randomizes all three orbital angles, reuses p9-2022-des's actual
//! exposure/CCD/efficiency/linking replay, and measures Kuiper statistics.
//! It is exploratory: journal H_r is combined with later public colours,
//! whose equality to the original isotropy inputs is unverified. Propagation
//! is Keplerian and camera polygons are averaged. Do not grade these p-values
//! as like-for-like paper results. `clustering` retains the explicitly legacy
//! box-footprint/Rayleigh calculation for diagnostics, not as the paper test.
//! See data/README.md for run size, residuals and limitations.

pub mod catalog;
pub mod clustering;
pub mod completeness;
pub mod replay;

/// Published reference numbers from Bernardinelli et al. (2021), carried as
/// labelled constants (not used to back-fill any computed quantity).
pub mod reference {
    /// Years of DES wide-survey data searched (title: "the six-year Dark
    /// Energy Survey").
    pub const SURVEY_YEARS: usize = 6;
    /// Total TNOs in the six-year DES catalog (Table / abstract).
    pub const N_TNOS: usize = 812;
    /// Newly reported TNOs.
    pub const N_NEW_TNOS: usize = 458;
    /// Extreme TNOs (a > 150 AU, q > 30 AU) in the catalog.
    pub const N_EXTREME_TNOS: usize = 16;
    /// Effective wide-survey footprint area (deg²).
    pub const FOOTPRINT_DEG2: f64 = 5000.0;
    /// Catalog completeness depth in r (mag).
    pub const DEPTH_R: f64 = 23.8;
    /// One-line conclusion.
    pub const PAPER_CONCLUSION: &str =
        "The 812-object six-year DES TNO catalog (complete to r ~ 23.8 over \
         ~5000 deg^2) contains 16 extreme TNOs whose orbital angles are \
         consistent with azimuthal isotropy under the DES selection function; \
         no Planet Nine is detected.";
}
