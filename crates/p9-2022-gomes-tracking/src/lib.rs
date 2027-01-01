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
//! | the other rows of Table 4 | see below | Table 4 |
//! | Juno/Cassini ranging outweighs Mars ranging | | Sections 5.2.2, 5.3 |
//!
//! # The model
//!
//! The forecast is the paper's, not a reduced one:
//!
//! * [`bodies`]: the Sun, eight planets, Pluto and the 343 asteroids of
//!   DE430 at MJD 60000 (JPL Horizons states, archived), with the mass
//!   priors of Table 2 and Section 3.2;
//! * [`nbody`]: a Newtonian N-body integration from 1971 to 2035 with the
//!   variational equations for 411 parameters: planet states and masses,
//!   the Sun's mass and J2, Pluto, the asteroid masses, two main-belt and
//!   two Kuiper-belt rings, and the five canonical Planet X's of Table 1;
//! * [`observations`]: every row of Table 3, at the epochs of the JPL
//!   observation files the paper used (archived as bin counts) and with the
//!   table's uncertainties, plus the presumed Juno and Mars ranging;
//!   Cassini ranging at Saturn uses the JPL file and the 623 INPOP19a
//!   normal points of Di Ruscio et al. (2020) from `p9_core::data::cassini`,
//!   the paper's footnote 4;
//! * [`fisher`]: the Fisher matrix in square-root form, marginalised to the
//!   five tidal parameters (eq. 17) and contracted for any direction
//!   (eq. A10), for each data subset of Table 4;
//! * [`kuiper`]: the "KBO floor" of Sections 3.3-3.4 from the CFEPS L7
//!   synthetic model (archived) and the mass uncertainties of the fourteen
//!   large trans-Neptunian objects of Table 2.
//!
//! # What reproduces
//!
//! * **Section 2, eqs (2)-(10)**: all ten back-of-the-envelope numbers, to
//!   10% or better ([`envelope`]).
//! * **The `M_X / d_X^3` arithmetic**: the 0.125 M_earth threshold and the
//!   260 and 120 AU reach for an Earth and a Mars mass.
//! * **Table 4, minimum and median of every row without Trojans**, within
//!   40% (min / median / max of `sigma_M` in M_earth, then the sky
//!   fractions for 5 M_earth at 400 and 800 AU):
//!
//! | row | published | ours | ratios |
//! |---|---|---|---|
//! | Nominal | 0.12 / 0.22 / 1.07, 99.2% / 4.8% | 0.129 / 0.175 / 3.70, 93.5% / 0.0% | 1.07 / 0.80 / 3.46 |
//! | ...published ranging | 0.12 / 0.24 / 1.27, 94.0% / 1.3% | 0.141 / 0.193 / 3.95, 92.7% / 0.0% | 1.17 / 0.80 / 3.11 |
//! | ...ranging through 2034 | 0.11 / 0.20 / 0.80, 100% / 8.1% | 0.119 / 0.164 / 3.56, 94.2% / 10.7% | 1.09 / 0.82 / 4.45 |
//! | Old only | 9.11 / 12.38 / 43.41, 0% / 0% | 5.94 / 8.48 / 130.6, 0% / 0% | 0.65 / 0.68 / 3.01 |
//! | ...+Juno/Cassini | 0.16 / 0.35 / 2.87, 87.3% / 0% | 0.157 / 0.227 / 4.01, 91.3% / 0% | 0.98 / 0.65 / 1.40 |
//! | ...+Mars | 1.16 / 1.54 / 4.23, 0% / 0% | 0.910 / 1.237 / 40.3, 18.4% / 0% | 0.78 / 0.80 / 9.52 |
//! | KBO floor | 0.053 / 0.066 / 0.071, 100% / 100% | 0.036 / 0.069 / 0.103, 100% / 100% | 0.68 / 1.05 / 1.45 |
//!
//! * **`sigma_M < 0.7 M_earth` over 90% of the sky** (Section 8): 0.677.
//! * **Juno/Cassini outweigh Mars** (Section 5.3), and the nominal case is
//!   far more sensitive to the Juno/Cassini uncertainties than to the Mars
//!   ones (Section 5.2.2): multiplying them by 100 raises the nominal
//!   median 5.0 times for Juno/Cassini and 1.17 times for Mars. Mars
//!   ranging is held back by the asteroid masses: fixing them improves
//!   Old + Mars eightfold.
//!
//! # What does not reproduce
//!
//! * **The maxima of Table 4**, which sit at the ecliptic poles, and the
//!   sky fractions that depend on that tail. Ours are 3 to 10 times too
//!   large (1.40 times for Old + Juno/Cassini). Well inside it, a ring of
//!   mass m and radius R acts as a polar Planet X with `M / d^3 = -m / (2
//!   R^3)`, so the stated 0.5e-2 M_earth priors on the Kuiper-belt rings at
//!   39.5 and 43 AU are worth 3.3 M_earth at 400 AU; our nominal maximum,
//!   3.70, is that limit, and the paper's Trojan-only rows (3.40 and 3.88)
//!   sit at it too. Its nominal 1.07 is below it, which needs the data to
//!   tell ring from planet through the ring's `(r/R)^4` term (7% of the
//!   signal at Saturn); in our forecast they cannot. With the ring masses
//!   fixed our polar value is 1.02. For Old + Mars the main-belt rings and
//!   the common asteroid rescaling play the same part (their priors are
//!   worth 30 to 120 M_earth at the pole) and our maximum is 40 against
//!   4.23. The real Cassini sampling does not change this: with the 623
//!   INPOP normal points in place of the earlier fill, in any of the
//!   readings of [`observations::CassiniRanging`], the nominal maximum is
//!   3.70 to 3.72. What would settle it is not in the paper: the per-point
//!   weights it used (Table 3 gives one collective number per set; the
//!   INPOP files give none), and the nominal masses "based on their H values" of the 323 unmeasured
//!   asteroids, for which the DE430 masses stand in here.
//! * **f800 of the nominal case**: 0.0% against 4.8%, because our minimum,
//!   0.129, is just above the 0.125 threshold that the paper's 0.12 is just
//!   below.
//! * **The stated size of the Kuiper-belt variations**, "of the order of
//!   1e-3 M_CFEPS / (40 AU)^3": 1.0e-2 with the reading adopted in
//!   [`kuiper`]. The reading matters: the nominal median is 0.175 as
//!   adopted, 0.122 with equal masses, 0.199 with Keplerian mean motions
//!   and 0.377 if the covariance is taken in fixed axes.
//!
//! # Not attempted
//!
//! The six Trojan rows of Table 4 (Sections 6-7). They need the LSST
//! "Baseline 2.0" survey simulation (the pointing, seeing and sky
//! brightness of 1.2e6 exposures) and the 7664 Trojans of the 2021 MPC
//! catalogue, with eleven parameters per Trojan.
//!
//! # Conventions settled from the paper's sources
//!
//! * Table 3's range uncertainties are those of the round-trip light time
//!   (they equal `c` times the two-way sigma of the JPL files), so a
//!   one-way distance is known to half the tabulated value.
//! * `sigma_J2 = 0.05` is read as 0.05e-7 (the exponent is not printed);
//!   fixing J2 altogether changes the nominal median by 2%.

pub mod bodies;
pub mod envelope;
pub mod fisher;
pub mod kuiper;
pub mod nbody;
pub mod observations;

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
