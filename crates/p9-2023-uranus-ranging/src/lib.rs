//! Reproduction of Bucko, Soyuer & Zwick (2023), "Prospects for localising
//! Planet 9 with a future Uranus mission", MNRAS Letters 524, L32
//! (arXiv:2303.16830, doi:10.1093/mnrasl/slad067).
//!
//! # The claim
//!
//! The Uranus Orbiter and Probe would cruise for nine years from a Jupiter
//! gravity assist (20 Dec 2035, Fig. 1) to Uranus (12 Dec 2044). A planet of
//! 6.3 Earth masses at 460 AU pulls on it with 5.3e-13 m/s² (Eq. 2), about
//! 20 km over ten years. Fitting the Doppler series of thousands of
//! simulated cruises with an MCMC over nine parameters (GM of the Sun and of
//! the four giant planets, and GM, distance, right ascension and declination
//! of Planet 9), the authors find that daily tracking at the Cassini-era
//! Allan deviation σ_A = 3e-15 localises the planet to Δα ≈ 0.15°,
//! Δδ ≈ 0.36° (Eq. 5), a box of about 0.2 deg², shrinking as σ_A^2.5
//! (Eq. 6) to about 0.01 deg² for a three-fold better link.
//!
//! # What this crate computes
//!
//! * [`estimates`]: the order-of-magnitude numbers of Section 2.2.
//! * [`cruise`]: the paper's simplified solar system (Sun fixed, giant
//!   planets on rails, Planet 9 a fixed point mass, spacecraft integrated
//!   with a symplectic leapfrog) and the daily range-rate series seen from
//!   the Earth.
//! * [`forecast`]: a Fisher-matrix forecast over the same nine parameters,
//!   with the paper's flat priors entered as Gaussians of equal variance.
//!
//! # How this differs from the paper
//!
//! * **Fisher matrix, not MCMC.** A Fisher forecast is the Gaussian limit of
//!   the posterior the MCMC samples. It is linear in the noise by
//!   construction, so it cannot return the paper's steeper-than-linear
//!   Δδ ∝ σ_A^1.5 except through the priors.
//! * **Our own cruise arc.** The paper takes the trajectory from the mission
//!   document and planet positions from JPL HORIZONS. Here the planets are
//!   p9-core's DE440 J2000 states propagated as Kepler orbits, and the arc
//!   is the ballistic one that leaves Jupiter's sphere of influence on
//!   20 Dec 2035 and reaches Uranus's on 12 Dec 2044.
//! * **Noise.** The likelihood (Eq. 4) uses Σ = diag(σ_A²) on the frequency
//!   fluctuation y₂, and Section 2.1 gives Δv_r = c Δy₂, so each daily point
//!   has a range-rate error c σ_A = 0.9 µm/s. That is what is used here.
//!   (Eq. 1 of the paper would give 6e-13 for the same link, 200 times
//!   more; the paper's results are stated for Σ = diag(σ_A²).)
//!
//! # Result
//!
//! Averaged over the paper's five sky positions the forecast gives
//! Δα = 0.50° and Δδ = 1.00°: the same order as the published 0.15° and
//! 0.36°, and wider by factors of 3.3 and 2.8 (a box of 2.0 deg² against
//! 0.2 deg²). The qualitative results of Section 3.1 are
//! recovered: GM of Uranus and Jupiter are pinned far below the prior, the
//! Sun and Saturn a few times below, Neptune not at all, and GM₉ and d₉ are
//! almost degenerate. The σ_A^2.5 law of Eq. (6) is not: ours is σ_A^1.85,
//! so a three-fold better link gives 0.28 deg², not 0.01 deg².
//!
//! # A caveat the forecast makes visible
//!
//! The paper's model, like Eq. (2), lets Planet 9 pull on the spacecraft
//! only. In reality it pulls on the Sun, the Earth and the tracking station
//! almost equally, and only the difference (the tide, smaller by about
//! 2 r/d₉ ≈ 5%) is observable. [`cruise::Model::Tidal`] subtracts the
//! planet's pull on the Sun; the forecast then degrades by more than an
//! order of magnitude. This is our own number, not one from the paper.

pub mod cruise;
pub mod estimates;
pub mod forecast;

/// Published values, each with where it is printed.
pub mod reference {
    /// Abstract and Section 2.2: fiducial Planet 9 (Brown & Batygin 2022).
    pub const M9_EARTH: f64 = 6.3;
    pub const D9_AU: f64 = 460.0;
    /// Eq. (2): acceleration on the spacecraft (m/s²).
    pub const A9_M_S2: f64 = 5.3e-13;
    /// Section 2.2: "displaced by roughly ~20 km ... within ~10 yr".
    pub const DISPLACEMENT_KM: f64 = 20.0;
    pub const DISPLACEMENT_YEARS: f64 = 10.0;
    /// Eq. (3): 220 m at 19.8 AU is printed as about 14 µas (the sentence
    /// before it says 200 m).
    pub const URANUS_SHIFT_M: f64 = 220.0;
    pub const URANUS_SHIFT_TEXT_M: f64 = 200.0;
    pub const URANUS_DISTANCE_AU: f64 = 19.8;
    pub const URANUS_SHIFT_MUAS: f64 = 14.0;
    /// Section 2.1: Cassini-era Allan deviation.
    pub const SIGMA_A_CASSINI: f64 = 3.0e-15;
    /// Section 2.3: standard deviation of GM used for every body (m³/s²),
    /// and the flat prior "eight times wider".
    pub const SIGMA_0_M3_S2: f64 = 9.0e9;
    pub const PRIOR_WIDTH_SIGMA_0: f64 = 8.0;
    /// Section 2.3: flat priors on GM₉ (Earth masses) and d₉ (AU).
    pub const PRIOR_M9_EARTH: (f64, f64) = (1.0, 10.0);
    pub const PRIOR_D9_AU: (f64, f64) = (200.0, 1000.0);
    /// Fig. 1: start and end of the cruise.
    pub const CRUISE_START: &str = "2035-12-20";
    pub const CRUISE_END: &str = "2044-12-12";
    /// Fig. 3 and Section 3.2: the five sky positions (α, δ) in degrees,
    /// the Holman & Payne (2016) region and ±20° around it.
    pub const SKY_POSITIONS_DEG: [(f64, f64); 5] = [
        (40.0, -15.0),
        (20.0, -15.0),
        (60.0, -15.0),
        (40.0, -35.0),
        (40.0, 5.0),
    ];
    /// Eq. (5): Δ ≈ k (σ_A/σ_A^Cass)^b1 (T_res/1 day)^b2, for Δα and Δδ.
    pub const K_ALPHA_DEG: f64 = 0.15;
    pub const B1_ALPHA: f64 = 1.04;
    pub const B2_ALPHA: f64 = 0.40;
    pub const K_DELTA_DEG: f64 = 0.36;
    pub const B1_DELTA: f64 = 1.51;
    pub const B2_DELTA: f64 = 0.71;
    /// Eq. (6) and abstract: localisation area at the baseline (deg²), its
    /// exponents, and the area for a three-fold better σ_A.
    pub const AREA_DEG2: f64 = 0.2;
    pub const AREA_EXPONENT_SIGMA: f64 = 2.5;
    pub const AREA_EXPONENT_CADENCE: f64 = 1.1;
    pub const AREA_3X_DEG2: f64 = 0.01;
    /// Section 3.2: bounds in "the vast majority of parameter space" for
    /// daily, weekly and monthly data (Δα, Δδ in degrees).
    pub const BOUNDS_DEG: [(f64, f64, f64); 3] =
        [(1.0, 0.1, 0.3), (7.0, 0.3, 1.5), (30.0, 0.5, 3.0)];
    /// Section 3.1: GM of Uranus is constrained "by a factor of more than
    /// 100" better than Park et al. (2021).
    pub const URANUS_GM_IMPROVEMENT: f64 = 100.0;
}
