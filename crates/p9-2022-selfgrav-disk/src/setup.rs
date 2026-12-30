//! Bookkeeping of the §2 disk setup: equal-mass massive planetesimals.

use crate::published::{DISK_MASSES_EARTH, N_MASSIVE};

/// Mass of one massive planetesimal (Earth masses) for disk mass `md_earth`:
/// the 170 massive bodies share the whole disk mass equally (§2: "170
/// planetesimals are massive and have the same mass, and the rest have zero
/// mass").
pub fn massive_planetesimal_mass(md_earth: f64) -> f64 {
    md_earth / N_MASSIVE as f64
}

/// (smallest, largest) massive-planetesimal mass over the explored M_d.
pub fn massive_planetesimal_range() -> (f64, f64) {
    DISK_MASSES_EARTH
        .iter()
        .map(|&md| massive_planetesimal_mass(md))
        .fold((f64::MAX, f64::MIN), |(lo, hi), m| (lo.min(m), hi.max(m)))
}
