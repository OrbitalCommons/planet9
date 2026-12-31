//! Reproduction of Li, Hadden, Payne & Holman (2018), "The secular dynamics of
//! TNOs and Planet Nine interactions" (AJ 156, 263; arXiv:1806.06867).
//!
//! The paper averages the TNO–Planet Nine interaction over both orbits without
//! expanding in a/a₉ (their Eq. 1), adds the four giant planets as an
//! orbit-averaged J2 term (Eq. 3) and Planet Nine's own giant-driven
//! precession (Eqs. 4, 5, 7), and follows TNOs in three dimensions: their
//! eccentricity, inclination, node and pericentre all evolve. Its results:
//! the anti-aligned apsidal libration island appears above a critical
//! semi-major axis that depends on Planet Nine's orbit (Fig. 17); a
//! near-coplanar Planet Nine flips TNO orbits (105 of 500 anti-aligned
//! particles go retrograde in 4 Gyr, §2.2.1); the giants' precession
//! suppresses the flips while keeping the pericentre librating for
//! 30 ≲ r_p ≲ 80 AU and a ≳ 250 AU (abstract, Figs. 13–16).
//!
//! Modules, all computing from the paper's Hamiltonian with no fitted inputs:
//!
//! - [`inclined`]: the three-dimensional secular model. Gauss's method on
//!   Milankovitch vectors (j, e) with the ring-averaged P9 force, the
//!   four-giant J2 term and P9's precession in the paper's Eq. 7 convention
//!   (or the apsidal frame, for comparison), integrated with an adaptive
//!   Dormand–Prince step.
//! - [`population`]: the §2.2.1 run of anti-aligned particles at i = 10°.
//! - [`secular_model`]: the coplanar slice and the Fig. 17 search for the
//!   anti-aligned energy maximum and the critical semi-major axis.
//!
//! What is still left out: the paper's N-body sections (§3, §4.2: Neptune as
//! a point mass, mean-motion resonances, scattering) and Figs. 13 and 19 at
//! full resolution. The secular P9 average uses a 0.01 a₉ softening, needed
//! because the anti-aligned orbits cross P9's; halving it moves the Fig. 17
//! numbers by under 1 AU. The paper does not state how it draws a and r_p in
//! its 500-particle run (we draw both uniformly) and does not state P9's mass
//! for the secular figures (we use the ~10 M⊕ of its abstract and §4.2).

pub mod inclined;
pub mod population;
pub mod secular_model;

/// Published values from Li, Hadden, Payne & Holman (2018). Figure values are
/// read from the arXiv v2 PDF; the method is stated where they are defined.
pub mod published {
    /// Abstract: the giants' precession suppresses flips "while keeping the
    /// longitude of pericenter librating when 30 ≲ r_p ≲ 80 AU & a ≳ 250 AU".
    pub const LIBRATION_A_THRESHOLD_AU: f64 = 250.0;

    /// §2.2.1, for the 500-particle population (30 < r_p < 50 AU, i = 10°):
    /// "∆ϖ circulates when TNO semi-major axes are low: a ≲ 200 AU" and
    /// "when a increases to ∼ 210 − 300 AU, ∆ϖ stops circulating and starts
    /// to librate around 180°". A band, not a single threshold.
    pub const CIRCULATION_BELOW_AU: f64 = 200.0;
    pub const LIBRATION_BAND_AU: (f64, f64) = (210.0, 300.0);

    /// Fig. 17 black circles, "the critical minimum semi-major axis when the
    /// libration regions appear": (a₉, e₉, a, r_p) in AU. Read from the
    /// figure by locating the circle centroids against the axis ticks; the
    /// eight a values fall 1.2 ± 0.1 AU below multiples of 10 AU (a shared
    /// reading offset), so the paper evidently scanned a on a 10 AU grid and
    /// the values below are those grid points. The transition then lies in
    /// (a − 10, a]. r_p is good to about ±0.5 AU.
    pub const FIG17_CIRCLES: [(f64, f64, f64, f64); 8] = [
        (500.0, 0.6, 180.0, 80.0),
        (500.0, 0.4, 250.0, 69.5),
        (500.0, 0.2, 320.0, 62.3),
        (500.0, 0.05, 360.0, 58.2),
        (800.0, 0.6, 280.0, 89.7),
        (800.0, 0.4, 390.0, 77.7),
        (800.0, 0.2, 490.0, 69.8),
        (800.0, 0.05, 560.0, 65.4),
    ];

    /// Spacing of the semi-major-axis scan behind Fig. 17 (inferred above).
    pub const FIG17_A_GRID_AU: f64 = 10.0;

    /// Fig. 17, fixed-point pericentre at the right edge (a = 950 AU) for
    /// a₉ = 500 AU: e₉ = 0.6 and 0.8 (read from the figure, ±0.5 AU).
    pub const FIG17_RP_AT_950_E06: f64 = 51.3;
    pub const FIG17_RP_AT_950_E08: f64 = 43.0;

    /// §2.2.1: of 500 particles started anti-aligned at i = 10°, "105 out of
    /// the 500 particles have their inclination excited to retrograde
    /// configurations during the 4 Gyr simulation".
    pub const RETROGRADE_OF_500: usize = 105;
    pub const POPULATION_SIZE: usize = 500;

    /// §2.2.1: J2 precession "roughly ϖ̇ = 4200°/Gyr, calculated following
    /// equation 4", and P9's own "ϖ̇ = −360°/Gyr, following the averaged
    /// Hamiltonian eqn (1) without the J2 term in a coplanar configuration",
    /// for the a ≲ 200 AU panel of Fig. 3. The particle is not given; Eq. 4
    /// returns 4200°/Gyr at a = 200 AU, r_p = 40 AU (e = 0.8), the middle of
    /// the population's r_p range at the panel's edge, and we use that orbit.
    pub const J2_RATE_DEG_PER_GYR: f64 = 4200.0;
    pub const P9_RATE_DEG_PER_GYR: f64 = -360.0;

    /// §2.1: "the J2-precession timescale due to the inner giants in Ω for
    /// Planet Nine is 13 Gyr, and for the TNO is 276 Myr" (the TNO of Fig. 2:
    /// a = 368.75 AU, e = 0.867, i = 10°).
    pub const P9_NODE_PERIOD_GYR: f64 = 13.0;
    pub const TNO_NODE_PERIOD_MYR: f64 = 276.0;

    /// Nominal Planet Nine of the secular runs (§2.2.1): a₉ = 500 AU,
    /// e₉ = 0.6, i₉ = 0; ~10 M⊕ (abstract, §4.2).
    pub const P9_MASS_EARTH: f64 = 10.0;
    pub const P9_A_AU: f64 = 500.0;
    pub const P9_E: f64 = 0.6;
}
