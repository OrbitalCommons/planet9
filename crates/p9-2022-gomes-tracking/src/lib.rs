//! Reproduction of Gomes, Murray, Gomes, Holman & Bernstein (2023), "Can the
//! gravitational effect of Planet X be detected in current-era tracking of
//! the known major and minor planets?" (arXiv:2212.09594; PSJ 4, 66).
//!
//! # What the paper does
//!
//! A Fisher-matrix forecast of how well ranging and astrometry of the planets
//! (and, later, LSST astrometry of Jovian Trojans) can measure the tidal
//! field of a distant mass. All results are quoted as `sigma_M`, the 1-sigma
//! uncertainty on the mass of a Planet X at 400 AU, which rescales to any
//! distance as `(d_X / 400 AU)^3`.
//!
//! # Headline numbers
//!
//! | quantity | published | where |
//! |---|---|---|
//! | tidal / solar acceleration, 5 M_earth at 400 AU on a body at 5.2 AU | 3e-11 | eq. 2 |
//! | constant-acceleration shift in 12 yr | 500 m, 130 uas | eqs 3-4 |
//! | radial shift at fixed period | 9 m | eq. 5 |
//! | period lag in 12 yr | 20 uas | eq. 6 |
//! | nodal, apsidal precession in 12 yr | 43 uas x sin i, 86 uas x e | eq. 7 |
//! | apsidal range signal in 12 yr | 160 m x e | eq. 8 |
//! | quadrupole oscillation | 6 m, 1.7 uas | eqs 9-10 |
//! | sigma_M for "5 sigma, 5 M_earth at 800 AU" | 0.125 M_earth | Section 2.1 |
//! | Earth-mass, Mars-mass detectable over 90% of sky to | 260 AU, 120 AU | abstract, Section 8 |
//! | sigma_M, nominal data: min / median / max | 0.12 / 0.22 / 1.07 M_earth | abstract, Table 4 |
//! | sky fraction with a 5-sigma detection of 5 M_earth at 400, 800 AU | 99.2%, 4.8% | Table 4 |
//! | sigma_M, old + Juno/Cassini data: min / median / max | 0.16 / 0.35 / 2.87 M_earth | Table 4 |
//!
//! # What reproduces
//!
//! * **Section 2, eqs (2)-(10)**: all ten back-of-the-envelope numbers, to
//!   10% or better ([`envelope`]). They are printed to one or two figures.
//! * **The `M_X / d_X^3` arithmetic**: the 0.125 M_earth threshold, the 260
//!   and 120 AU reach for an Earth and a Mars mass given `sigma_M < 0.7` over
//!   90% of the sky, the 0.5 M_earth reading of Fienga et al. (2020), the
//!   1e-2 M_earth estimate of the large-KBO floor, and the consistency of
//!   every row of Table 4 with its own thresholds.
//!
//! # What does not reproduce
//!
//! **Table 4 itself.** The paper's forecast marginalises over about 400
//! parameters (states and masses of eight planets, the Sun's mass and J2,
//! 343 asteroids, asteroid and Kuiper-belt rings) and adds a stochastic
//! Kuiper-belt covariance built from the CFEPS L7 model. [`fisher`] is a
//! reduced forecast: Earth, Mars, Jupiter and Saturn on two-body orbits,
//! their 24 initial state components, the Sun's mass and the two Kuiper-belt
//! rings as nuisance parameters, and the spacecraft ranges of Table 3 as the
//! only data. For the Juno/Cassini ranging it gives
//!
//! | | min | median | max | f(400 AU) | f(800 AU) |
//! |---|---|---|---|---|---|
//! | ours, states only | 0.010 | 0.022 | 0.82 | 100% | 94% |
//! | ours, + Sun's mass and Kuiper rings | 0.026 | 0.048 | 3.5 | 98% | 85% |
//! | paper, "Old + Juno/Cassini" | 0.16 | 0.35 | 2.87 | 87.3% | 0.0% |
//!
//! so the minimum and median are 6-7 times too optimistic (ratios 0.16 and
//! 0.14), while the maximum, which sits at the ecliptic pole in both, agrees
//! to 22%. The pole is where a Planet X's tide is degenerate with the mass
//! of an ecliptic ring, and that degeneracy is in the reduced model; the
//! rest of the sky is limited in the paper by parameters and by the
//! stochastic Kuiper-belt term (0.053-0.071 M_earth on its own) that the
//! reduced model lacks. With Mars ranging added the reduced model gives a
//! median of 0.015 against the paper's nominal 0.22 (ratio 0.07): without
//! asteroid masses to marginalise over, millimetre-level Mars ranging is far
//! too informative, and the paper's finding that Juno/Cassini outweigh Mars
//! is not reproduced either.
//!
//! The Trojan forecasts (Sections 6-7) are not attempted.

pub mod envelope;
pub mod fisher;

/// Numbers from arXiv:2212.09594v2, with where each is.
pub mod published {
    /// Eq. (2): tidal over solar acceleration for the nominal case.
    pub const EPSILON: f64 = 3.0e-11;
    /// The time the envelope numbers are scaled to, years.
    pub const T_YEARS: f64 = 12.0;
    /// Eq. (3): displacement under constant tidal acceleration, metres.
    pub const CONSTANT_SHIFT_M: f64 = 500.0;
    /// Eq. (4): the same as an angle, microarcseconds.
    pub const CONSTANT_SHIFT_UAS: f64 = 130.0;
    /// Eq. (5): radial shift at fixed period, metres.
    pub const RADIAL_SHIFT_M: f64 = 9.0;
    /// Eq. (6): period lag, microarcseconds.
    pub const PERIOD_LAG_UAS: f64 = 20.0;
    /// Eq. (7): nodal precession per unit sin i, microarcseconds.
    pub const NODAL_PRECESSION_UAS: f64 = 43.0;
    /// Eq. (7): apsidal precession per unit eccentricity, microarcseconds.
    pub const APSIDAL_PRECESSION_UAS: f64 = 86.0;
    /// Eq. (8): apsidal range signal per unit eccentricity, metres.
    pub const APSIDAL_RANGE_M: f64 = 160.0;
    /// Eq. (9): quadrupole oscillation amplitude, metres.
    pub const QUADRUPOLE_M: f64 = 6.0;
    /// Eq. (10): the same as an angle, microarcseconds.
    pub const QUADRUPOLE_UAS: f64 = 1.7;

    /// Section 2.1: sigma_M at 400 AU equivalent to a 5-sigma detection of
    /// 5 M_earth at 800 AU, Earth masses.
    pub const SIGMA_CONCLUSIVE: f64 = 0.125;
    /// Section 8: "sigma_M < 0.7 M_earth for a single mass at 400 AU over
    /// 90% of the sky" (nominal case, Fig. 2).
    pub const SIGMA_90_PERCENT: f64 = 0.7;
    /// Abstract and Section 8: distance to which an Earth-mass and a
    /// Mars-mass body are 5-sigma detections over 90% of the sky, AU.
    pub const EARTH_MASS_REACH_AU: f64 = 260.0;
    pub const MARS_MASS_REACH_AU: f64 = 120.0;
    /// Section 8: Fienga et al. (2020) have 5 M_earth at 600 AU near a
    /// 3-sigma detection, "equivalent to sigma_M ~ 0.5 M_earth".
    pub const FIENGA_2020_SIGMA: f64 = 0.5;
    /// Section 7.1: 1e-5 M_earth mass uncertainties of moonless KBOs at
    /// 40 AU or more give a floor of about 1e-2 M_earth.
    pub const KBO_MASS_UNCERTAINTY_EARTH: f64 = 1.0e-5;
    pub const KBO_DISTANCE_AU: f64 = 40.0;
    pub const KBO_MASS_FLOOR_EARTH: f64 = 1.0e-2;

    /// One row of Table 4: scenario, sigma_M (min, median, max) in Earth
    /// masses, and the sky fractions (per cent) where 5 M_earth is a
    /// 5-sigma detection at 400 and at 800 AU.
    pub type Table4Row = (&'static str, [f64; 3], [f64; 2]);

    /// Table 4, "Limits on Planet X mass in multiple scenarios".
    pub const TABLE_4: [Table4Row; 14] = [
        ("Nominal", [0.12, 0.22, 1.07], [99.2, 4.8]),
        ("...published ranging", [0.12, 0.24, 1.27], [94.0, 1.3]),
        ("...ranging through 2034", [0.11, 0.20, 0.80], [100.0, 8.1]),
        ("Old only", [9.11, 12.38, 43.41], [0.0, 0.0]),
        ("...+Juno/Cassini", [0.16, 0.35, 2.87], [87.3, 0.0]),
        ("...+Mars", [1.16, 1.54, 4.23], [0.0, 0.0]),
        ("Nominal+Trojans", [0.12, 0.22, 0.98], [100.0, 5.0]),
        ("...Trojan errors/5", [0.11, 0.20, 0.58], [100.0, 7.3]),
        ("...Trojan errors/20", [0.11, 0.14, 0.27], [100.0, 29.2]),
        ("Old+Trojans, no sys", [1.66, 1.90, 3.40], [0.0, 0.0]),
        ("Old+Trojans", [1.84, 2.15, 3.88], [0.0, 0.0]),
        ("...+Juno/Cassini", [0.15, 0.33, 2.07], [89.2, 0.0]),
        ("...+Mars", [1.02, 1.22, 2.39], [0.0, 0.0]),
        ("KBO floor", [0.053, 0.066, 0.071], [100.0, 100.0]),
    ];
    /// Index in [`TABLE_4`] of the nominal case and of old + Juno/Cassini.
    pub const ROW_NOMINAL: usize = 0;
    pub const ROW_OLD_JUNO_CASSINI: usize = 4;
}
