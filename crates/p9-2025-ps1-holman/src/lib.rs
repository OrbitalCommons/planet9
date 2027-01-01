//! Holman et al. (2025), "A Pan-STARRS Search for Distant Planets: Part 1".
//!
//! This is a catalogue-injection and tracklet-linking search, not image
//! shift-and-stack. The former +1 magnitude stacking gain and independent
//! combination with Brown 2024 were incorrect and have been removed.
//!
//! The trained linking model, injection catalogue and exposure-level
//! completeness are unavailable. [`exclusion`] now computes only a labelled
//! fixed-epoch brightness diagnostic on the original 100,000 physical inputs.
//! Its uniform w-band depth and assumed roll-off cannot reproduce the search.
//! In particular the paper's 75,769 objects above 50% linking probability are
//! not the mean of our per-object brightness efficiencies. Both statistics
//! are exported separately, with context-only ledger semantics.
//!
//! No published recovery flag is used as a Holman outcome. The paper explicitly
//! defers combining the two correlated PS1 searches; this crate supplies no
//! cumulative exclusion or claimed independent increment. See data/README.md.
pub mod exclusion;
pub mod photometry;
pub mod survey_model;

/// Source facts from arXiv:2506.02144, sections II, III and VIII.
pub mod published {
    pub const PS1_DEPTH_W: f64 = 22.5;
    pub const PS1_DEC_LIMIT_DEG: f64 = -30.0;
    pub const RECOVERED: usize = 75_769;
    pub const EARLIER_PS1: usize = 68_745;
    pub const POPULATION: usize = 100_000;
    pub const OBJECTS: usize = 692;
    pub const NEW_OBJECTS: usize = 109;
    pub const EXPOSURES: usize = 708_554;
}
