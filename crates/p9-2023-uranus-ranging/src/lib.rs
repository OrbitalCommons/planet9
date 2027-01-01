//! Reproduction of Bucko, Soyuer & Zwick (2023), "Prospects for localising
//! Planet 9 with a future Uranus mission", MNRAS Letters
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
//! * [`ephemeris`]: heliocentric states of the giant planets and the Earth
//!   over the cruise, fetched once from JPL HORIZONS and archived in
//!   `data/cruise_states.csv` with the query that produced them.
//! * [`cruise`]: the paper's simplified solar system (Sun fixed, giant
//!   planets at their HORIZONS positions, Planet 9 a fixed point mass,
//!   spacecraft integrated with a symplectic leapfrog) and the daily
//!   range-rate series seen from the Earth.
//! * [`posterior`]: the likelihood of Eq. (4), the flat priors of
//!   Section 2.3 and a stretch-move ensemble sampler over the nine
//!   parameters, run until the Gelman-Rubin statistic is below 1.1.
//! * [`study`]: the thirty MCMC runs behind Eq. (5) and Fig. 4.
//! * [`forecast`]: a Fisher-matrix forecast over the same nine parameters,
//!   the Gaussian limit of the posterior, kept as a fast check.
//!
//! # What the paper leaves open, and how each point is settled
//!
//! * **The cruise arc.** The paper gives two timestamps (Fig. 1) and says
//!   tracking runs from the exit of Jupiter's sphere of influence to
//!   Uranus. It does not give the spacecraft's state. The companion paper
//!   whose pipeline it reuses (Zwick, Soyuer & Bucko 2022, A&A 664, A188,
//!   Section 2.1) starts its spacecraft "just outside Jupiter's sphere of
//!   influence opposite to the Sun" with the velocity that makes them
//!   "arrive at the ice giants at the given timestamps". That recipe is
//!   followed: the arc leaves at 17.1 km/s and ends on Uranus's sphere of
//!   influence 3280 days later. The mission study itself (Exhibit 3-44 of
//!   the Uranus Orbiter and Probe report) lists the Uranus arrival as
//!   5 Dec 2044; the paper's 12 Dec 2044 is used.
//! * **Noise.** Section 2.1 gives Δv_r = c Δy₂ and Section 2.3
//!   Σ = diag(σ_A²); the companion paper has both statements and adds that
//!   the signal is polluted with "a standard deviation given by the Allan
//!   deviation of the link". So each daily point has a range-rate error
//!   c σ_A = 0.9 µm/s, with no factor of two for the two-way link. (Eq. 1
//!   would give 6e-13 for the same link, 200 times more; it is not what
//!   enters the likelihood.)
//! * **Ground truth.** Eq. (4) compares with the noise-free fiducial
//!   signal, and so do we. Adding one noise realisation, as the companion
//!   paper does, moves the centre of the posterior and leaves its width
//!   alone (an ignored test).
//! * **Whose radial velocity.** "The Earth-spacecraft radio link": the
//!   range rate from the Earth's HORIZONS position. A radial velocity from
//!   the Sun would localise Planet 9 some thirty times worse, so the
//!   Earth's motion is what makes the measurement.
//! * **Sampler.** The walkers start in a ball much narrower than the
//!   paper's ([`posterior::TIGHT_START`]) and move in GM₉/d₉² in place of
//!   GM₉. Both change how fast the chains converge, not what they converge
//!   to.
//!
//! # Result
//!
//! The order-of-magnitude numbers of Section 2.2 reproduce. The
//! qualitative results of Section 3.1 are recovered: GM of Uranus and
//! Jupiter are pinned more than a hundred times below σ₀, the Sun and
//! Saturn a few times below, Neptune not at all, the Sun and Jupiter are
//! anti-correlated, and GM₉ and d₉ are almost degenerate (correlation
//! 0.997).
//!
//! The localisation does not reproduce. Thirty MCMC runs
//! (`cargo test --release -- --ignored`), averaged over the paper's five
//! sky positions:
//!
//! | quantity | published | ours |
//! |---|---|---|
//! | Δα, daily, Cassini noise (k of Eq. 5) | 0.15° | 0.50° |
//! | Δδ, daily, Cassini noise (k of Eq. 5) | 0.36° | 0.98° |
//! | box 2Δα × 2Δδ (Eq. 6) | 0.2 deg² | 1.96 deg² |
//! | box, σ_A three times better | 0.01 deg² | 0.28 deg² |
//! | b₁ for Δα | 1.04 | 0.86 |
//! | b₁ for Δδ | 1.51 | 0.97 |
//! | b₂ for Δα | 0.40 | 0.45 |
//! | b₂ for Δδ | 0.71 | 0.50 |
//!
//! The sampler returns what the Fisher forecast returned before it
//! (0.50°, 1.00°, 0.87, 0.98): the posterior is close enough to Gaussian in
//! the angles that the method of sampling is not what separates us from
//! the paper, and the steeper-than-linear Δδ ∝ σ_A^1.51 does not appear.
//! Replacing Kepler orbits by HORIZONS positions changed the widths by
//! less than 2%.
//!
//! What is left is something the paper does not print. The spacecraft's
//! initial state is one candidate, how the width of a posterior is
//! measured another; the code is not public. The size of the gap is that
//! of a factor of three in the noise: our widths at σ_A = 1e-15 are 0.21°
//! and 0.34°, close to the published baseline at 3e-15. We have found
//! nothing in the paper that accounts for such a factor.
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
pub mod ephemeris;
pub mod estimates;
pub mod forecast;
pub mod posterior;
pub mod study;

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
