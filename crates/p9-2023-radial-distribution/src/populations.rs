//! Present-day population estimates from the Table 1 implantation
//! probabilities (paper Sect. 3), and the Cold Classical mean inclination
//! (Sect. 4).

use std::f64::consts::PI;

/// Implantation probabilities in percent, outer-disk (20–30 au) source column
/// of Table 1, for one simulation.
#[derive(Debug, Clone, Copy)]
pub struct OuterDiskImplantation {
    pub scattered_disk_pct: f64,
    pub fernandez_cloud_pct: f64,
    pub inner_oort_pct: f64,
    pub outer_oort_pct: f64,
}

impl OuterDiskImplantation {
    /// Oort cloud (inner + outer, `a > 5000 au`) implantation, percent.
    pub fn oort_pct(&self) -> f64 {
        self.inner_oort_pct + self.outer_oort_pct
    }
}

/// Table 1, Galaxy, 20–30 au column.
pub const GALAXY_OUTER: OuterDiskImplantation = OuterDiskImplantation {
    scattered_disk_pct: 0.31,
    fernandez_cloud_pct: 0.66,
    inner_oort_pct: 1.4,
    outer_oort_pct: 2.7,
};

/// Table 1, Cluster1, 20–30 au column.
pub const CLUSTER1_OUTER: OuterDiskImplantation = OuterDiskImplantation {
    scattered_disk_pct: 0.33,
    fernandez_cloud_pct: 6.8,
    inner_oort_pct: 1.9,
    outer_oort_pct: 2.5,
};

/// Table 1, Cluster2, 20–30 au column.
pub const CLUSTER2_OUTER: OuterDiskImplantation = OuterDiskImplantation {
    scattered_disk_pct: 0.5,
    fernandez_cloud_pct: 6.3,
    inner_oort_pct: 2.1,
    outer_oort_pct: 2.6,
};

/// Table 1, Galaxy, whole 4–30 au source: inner and outer Oort, percent.
pub const GALAXY_WHOLE_OORT_PCT: [f64; 2] = [0.93, 2.0];

/// Table 1, Fernández cloud from the whole 4–30 au source, Cluster1 and
/// Cluster2, percent.
pub const CLUSTER_WHOLE_FERNANDEZ_PCT: [f64; 2] = [7.4, 6.9];

/// Planetesimal mass between 20 and 30 au, Earth masses (Sect. 3, citing
/// Nesvorný 2018).
pub const OUTER_DISK_MASS_MEARTH: f64 = 20.0;

/// Outer-disk planetesimals with `D > 10 km` (Sect. 3, citing Nesvorný et al.
/// 2019): `(8 ± 3) × 10^9`, central value.
pub const OUTER_DISK_N_D10: f64 = 8.0e9;

/// Mass delivered to a target zone, Earth masses.
pub fn mass_mearth(pct: f64) -> f64 {
    OUTER_DISK_MASS_MEARTH * pct / 100.0
}

/// Number of `D > 10 km` bodies delivered to a target zone.
pub fn count_d10(pct: f64) -> f64 {
    OUTER_DISK_N_D10 * pct / 100.0
}

/// Rayleigh scale of Cold Classical inclinations, degrees (Sect. 4).
pub const CC_SIGMA_I_DEG: f64 = 1.7;

/// Mean of a Rayleigh distribution, `sqrt(pi/2) sigma`.
pub fn rayleigh_mean(sigma: f64) -> f64 {
    (PI / 2.0).sqrt() * sigma
}
