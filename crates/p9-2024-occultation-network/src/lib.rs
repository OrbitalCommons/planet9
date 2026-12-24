//! Reproduction of Gomes & Bernstein (2025), "An automated occultation
//! network for gravitational mapping of the trans-neptunian solar system",
//! Planet. Sci. J. 6, 19 (arXiv:2410.16348, doi:10.3847/PSJ/ad9f5b).
//!
//! # The claim
//!
//! A line of about 200 automated 40 cm telescopes, 5 km apart, timing
//! occultations of Gaia stars by main-belt asteroids and Jovian Trojans for
//! ten years, would track the centres of mass of millions of bodies well
//! enough to see the tidal field of a 5 Earth-mass planet at 800 AU at 5σ
//! over more than 90% of the sky, for a capital cost of about $15M. The
//! tide moves a main-belt asteroid by about 5 e metres through apsidal
//! precession over the decade and by about ±10 cm each orbit (Section 3.4).
//!
//! # What this crate computes
//!
//! The paper has two layers. The first is a set of parametric relations and
//! estimates, which are reproduced here:
//!
//! * [`array`]: the cost equation (Eq. 1), the Fresnel scale and crossing
//!   time, the expected number of occultations per target (Eqs. 3-4) for
//!   the three populations, and the scheduling and timing arithmetic of
//!   Sections 2, 4.2.3 and 5.
//! * [`tides`]: the displacements a distant point mass produces, in closed
//!   form and checked by direct integration: apsidal precession, the forced
//!   twice-per-orbit oscillation, their scalings with semi-major axis, and
//!   the quadratic drift of a slow trans-Neptunian object.
//!
//! The second layer is **not** reproduced: the total positional information
//! σ_tot of each survey (4.4 cm, 23 cm and 1.3 km for main-belt, Trojan and
//! trans-Neptunian targets, Section 3) and the Fisher-matrix mass
//! uncertainty σ_M over the sky (Section 5, Figs. 6-9), from which the 5σ
//! headline follows. Those need the size distributions of each population,
//! the Gaia DR5 astrometric error model, the photon-noise model of
//! Appendix B with its zero points, a pixelised Gaia star map and a survey
//! simulation with REBOUND variational equations. None of that is in
//! p9-core, and several inputs are not given in the paper. Only the
//! definition of the headline threshold (σ_M = 0.125 Earth masses at
//! 400 AU) is checked.
//!
//! # What does not reproduce
//!
//! Section 3.6 says that a Planet X at 800 AU deflects a trans-Neptunian
//! object by "≈ 180 km over 10 years". The tidal acceleration of 5 Earth
//! masses at 800 AU on a body 42 AU from the Sun is 1.5e-14 m/s², which
//! gives 0.73 km in ten years, 250 times less; even the planet's full pull
//! (not observable, because the Sun falls too) gives 6.9 km. With the
//! published σ_tot = 1.3 km for the trans-Neptunian array, 180 km would be
//! a 140σ signal and 0.73 km is below 1σ, so the difference matters for
//! the paper's remark that such an array could give "much stronger
//! constraints". The main-belt numbers, on which the paper's conclusions
//! rest, do reproduce.

pub mod array;
pub mod tides;

/// Published values, each with where it is printed.
pub mod reference {
    /// Section 2.1 and Table 1: fixed cost per station and cost of a 0.5 m
    /// telescope (USD).
    pub const C_STATION_USD: f64 = 40_000.0;
    pub const C_TELESCOPE_USD: f64 = 60_000.0;
    /// Section 2.1: "a $10M cost for a 100-station array" (0.5 m).
    pub const COST_100_STATIONS_USD: f64 = 10.0e6;
    /// Abstract and Fig. 3: 200 telescopes of 0.4 m, "≈ $15 million".
    pub const COST_HEADLINE_USD: f64 = 15.0e6;
    /// Section 3.6: 100 telescopes of 0.4 m, "an $8M array".
    pub const COST_TNO_ARRAY_USD: f64 = 8.0e6;
    /// Table 1: passband centre (m), survey duration (yr), duty cycle,
    /// transverse speed (m/s).
    pub const LAMBDA_0_M: f64 = 600.0e-9;
    pub const SURVEY_YEARS: f64 = 10.0;
    pub const DUTY_CYCLE: f64 = 0.21;
    pub const V_PERP_M_S: f64 = 3.0e4;
    /// Section 2: the duty cycle is the visible fraction 0.32 times 0.65
    /// for weather and downtime.
    pub const VISIBLE_FRACTION: f64 = 0.32;
    pub const WEATHER_FACTOR: f64 = 0.65;
    /// Section 3.1: semi-major axes of the three populations (AU).
    pub const A_MBA_AU: f64 = 2.6;
    pub const A_TROJAN_AU: f64 = 5.2;
    pub const A_TNO_AU: f64 = 42.0;
    /// Section 3.2: Fresnel scale (m) and crossing time (s) for main-belt
    /// asteroids.
    pub const FRESNEL_MBA_M: f64 = 340.0;
    pub const FRESNEL_TIME_MBA_S: f64 = 11.0e-3;
    /// Section 3.3: density of useful Gaia stars brighter than G = 18 near
    /// the ecliptic (deg⁻²) and its slope in dex per magnitude.
    pub const GAIA_DENSITY_G18_DEG2: f64 = 3500.0;
    pub const GAIA_SLOPE: f64 = 0.3;
    /// Eq. (4): expected occultations per asteroid for the reference case
    /// (10 yr, f_duty 0.21, G < 18, 200 km of array, a = 2.6 AU).
    pub const EVENTS_REFERENCE: f64 = 10.0;
    pub const EVENTS_REFERENCE_WIDTH_KM: f64 = 200.0;
    /// Section 3.3: an asteroid needs this many occultations to contribute.
    pub const EVENTS_NEEDED: f64 = 4.0;
    /// Section 3.5: a Trojan's annual track covers "4× lower" sky area.
    pub const TROJAN_AREA_FACTOR: f64 = 4.0;
    /// Section 3.5: a Trojan is "3 mag fainter" than a main-belt asteroid
    /// of the same size.
    pub const TROJAN_FAINTER_MAG: f64 = 3.0;
    /// Section 3.6: 100 telescopes 100 km apart reach four events per
    /// trans-Neptunian object "for m_G ≈ 19".
    pub const TNO_ARRAY: (f64, f64) = (100.0, 100.0);
    pub const TNO_FOUR_EVENTS_MAG: f64 = 19.0;
    /// Section 3.4: a 5 Earth-mass Planet X at 800 AU shifts a main-belt
    /// asteroid by "≈ 5 e_T meters from apsidal precession over 10 years"
    /// and by "≈ ±10 cm on each orbit".
    pub const PLANET_X_EARTH: f64 = 5.0;
    pub const PLANET_X_AU: f64 = 800.0;
    pub const PRECESSION_SHIFT_M_PER_E: f64 = 5.0;
    pub const QUADRUPOLE_AMPLITUDE_M: f64 = 0.10;
    /// Section 3.5: Trojan over main-belt factors for the two, "5.6 and 16".
    pub const TROJAN_PRECESSION_FACTOR: f64 = 5.6;
    pub const TROJAN_QUADRUPOLE_FACTOR: f64 = 16.0;
    /// Section 3.6: deflection of a trans-Neptunian object in 10 yr (m).
    pub const TNO_DEFLECTION_M: f64 = 180.0e3;
    /// Sections 3.4-3.6: total positional information of the three surveys
    /// (m). Not reproduced; used only to express signals in σ.
    pub const SIGMA_TOT_MBA_M: f64 = 0.044;
    pub const SIGMA_TOT_TROJAN_M: f64 = 0.23;
    pub const SIGMA_TOT_TNO_M: f64 = 1.3e3;
    /// Section 5: 5σ on 5 Earth masses at 800 AU needs this σ_M at 400 AU
    /// (Earth masses).
    pub const SIGMA_M_THRESHOLD_EARTH: f64 = 0.125;
    pub const FISHER_DISTANCE_AU: f64 = 400.0;
    /// Section 4.2.3: a 1 ms clock error is "≈ 30 m"; systematic timing
    /// must stay below 1 µs for σ_tot ~ 4 cm.
    pub const TIMING_ERROR_1MS_M: f64 = 30.0;
    /// Section 5: two minutes per event; "~6000 events × telescopes per
    /// hour"; lost fractions "≈ 0.1" at subscription f = 0.5 and "≈ 40%" at
    /// f = 1.
    pub const MINUTES_PER_EVENT: f64 = 2.0;
    pub const EVENTS_PER_HOUR: f64 = 6000.0;
    pub const LOSS_AT_HALF: f64 = 0.1;
    pub const LOSS_AT_ONE: f64 = 0.4;
    /// Section 5: 6% of 30,000 trans-Neptunian objects give 1800 shapes.
    pub const TNO_FRACTION: f64 = 0.06;
    pub const TNO_KNOWN: f64 = 30_000.0;
    pub const TNO_SHAPES: f64 = 1800.0;
    /// Section 6: 200 telescopes of 0.4 m collect as much as "a ≈ 6 m
    /// telescope".
    pub const EQUIVALENT_APERTURE_M: f64 = 6.0;
    /// Section 1: 300 mas at 40 AU is "~9000 km".
    pub const TNO_PATH_UNCERTAINTY_KM: f64 = 9000.0;
}
