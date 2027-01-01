//! Reproduction of Sheppard & Trujillo (2016)
//! "New Extreme Trans-Neptunian Objects: Toward a Super-Earth in the Outer
//! Solar System" (arXiv:1608.08772).
//!
//! Circular statistics of the new discoveries and the paper's Table 3
//! sample with the Section 4.3.1 q>35 AU cut. The old combined statistic
//! appended discoveries to a later Brown-labelled mixture and double-counted
//! objects. It is superseded: the 14 unique Table 3 objects give omega mean
//! 345.194 degrees, R=0.78354, but unimodal varpi Rayleigh p=0.31288 (formerly
//! 0.0477 for the duplicated 16). This is not a reproduction of the paper's
//! bimodal/correlated-angle significance or its survey selection analysis.
//! [`correlation`] evaluates the Section 4.1 ϖ-ω Pearson coefficient on
//! every reading of the paper's unlisted 15-object sample.
//!
//! All circular statistics use p9-core. See sample for exact provenance.

pub mod clustering;
pub mod correlation;
pub mod discoveries;
pub mod sample;

pub use clustering::{headline, ClusterStats, Headline};
pub use discoveries::SHEPPARD_2016_DISCOVERIES;
