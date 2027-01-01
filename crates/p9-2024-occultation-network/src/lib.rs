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
//! The second layer is the survey itself:
//!
//! * [`noise`]: the photon noise of one occultation (Appendix B, Eqs.
//!   B8-B13), the Gaia DR5 position error from the ESA performance formula
//!   the paper cites, and shape noise.
//! * [`albedo`]: Murray (2023) catalogue-based conditional visible-albedo
//!   mixtures, including intrinsic scatter, in place of a fixed 0.10;
//! * [`population`]: how many bodies LSST will know, by size: the LSST
//!   Science Book law for the main belt, a reading of Fig. 1 for the
//!   Trojans, the Bernardinelli et al. (2025) law for trans-Neptunian
//!   objects.
//! * [`parametric`]: the figure of merit σ_tot of Eq. (2) for the three
//!   surveys of Section 3 (Figs. 3-5).
//! * [`stars`]: the density of Gaia DR3 stars near the ecliptic, by
//!   position and magnitude (`data/gaia_dr3_ecliptic_counts.csv`).
//! * [`dynamics`]: orbits under the Sun and the giant planets with
//!   variational equations for the state, a Yarkovsky term, the solar GM,
//!   two Kuiper-belt rings and five tidal masses at 400 AU.
//! * [`survey`]: the simulation of Section 4, night by night, which says
//!   which occultations are observed and how well.
//! * [`fisher`]: the Fisher forecast of Section 5: each body's own seven
//!   parameters marginalised, then the shared nuisances, leaving the five
//!   tidal masses; the sky map of σ_M, the Kuiper-belt floor, and the
//!   fraction of the sky with a 5σ detection.
//!
//! # What reproduces
//!
//! The parametric relations (cost, Fresnel scale, Eq. 4 event counts,
//! scalings between populations) to a few percent. Fig. 2 (single-event
//! noise) to 10%. The number of usable main-belt asteroids, 3.6 million.
//! σ_tot of the main-belt survey: 3.7 to 3.8 cm against 4.4 cm. The shape
//! of the σ_M map (poles weakest), the 2-3× advantage of the main belt
//! over the Trojans, and the steep fall of σ_M with the number of
//! telescopes.
//!
//! # What does not reproduce
//!
//! **The headline.** The paper finds σ_M ≤ 0.125 Earth masses over 90% of
//! the sky for 200 telescopes of 40 cm, i.e. 5σ on 5 Earth masses at
//! 800 AU over more than 90% of the sky. The catalogue-albedo model gives
//! 0.20517, and 5σ over 9.93% of the sky (before: 0.20622 and 9.0%).
//! Its sum of population median rates is 883 events per clear hour versus
//! the paper's 2000–3000 (before: 906). Two extra seeds give 890 and 938,
//! with mass uncertainty 0.2040 and 0.1975: all remain misses.
//! Murray's public catalogue replaces fixed albedo 0.10 with conditional
//! log-albedo distributions, including intrinsic diversity. This changes
//! the default rate by only -2.6%, ruling it out as the dominant missing
//! rate contribution in this model. See `data/albedo-source.md` for the
//! source, recipe, raw comparisons, approximations and invalid-row exclusion.
//!
//! The observable fraction of the synthetic main-belt arc is about 6%,
//! versus Eq. (4)'s parametric duty assumption 0.21. Doubling telescopes
//! in the old model gives a similar map to the paper, but that sensitivity
//! experiment does not prove duty cycle is the cause of the discrepancy.
//! Giant planets remain on fixed orbits; the ~400 dynamical parameters and
//! historical ranging data are replaced by Earth's state, solar GM,
//! radiation pressure and two Kuiper-belt rings. Orbits are synthetic,
//! stellar colours are unavailable, albedo is conditional on coarse proper-
//! element cells selected by synthetic osculating elements, and the KBO
//! floor is rebuilt from three numbers in Gomes et al. (2023), Table 4.
//! The paper's event-producing code and exact selected inputs are not public.
//!
//! **σ_tot of the Trojan survey**: 31 cm against 23 cm. The Trojan size
//! distribution is not printed in this paper or its predecessor and is
//! read off Fig. 1.
//!
//! **σ_tot of the trans-Neptunian array**: 19 m against 1.34 km. The
//! published value is the information of about 13 events at the
//! shape-noise floor; the stated array, populations and Eq. (4) give
//! 3e5. The published number is not Eq. (2) on the published inputs.
//!
//! **"≈ ±10 cm on each orbit" and "≈ 180 km over 10 years"**: both are
//! order-of-magnitude estimates of Gomes et al. (2023) rescaled, the second
//! with the wrong power of distance. See [`tides`] for the working. From
//! the paper's stated assumptions the numbers are 20-28 cm and 0.35-0.73
//! km. Against the 19 m that Eq. (2) gives for the trans-Neptunian array,
//! 0.73 km is still a 38σ signal, so the paper's remark that such an array
//! would constrain Planet X strongly survives.

pub mod albedo;
pub mod array;
pub mod dynamics;
pub mod fisher;
pub mod noise;
pub mod parametric;
pub mod population;
pub mod stars;
pub mod survey;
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
    /// Sections 3.4-3.6 and the labels of Figs. 3-5: total positional
    /// information of the three surveys (m).
    pub const SIGMA_TOT_MBA_M: f64 = 0.044;
    pub const SIGMA_TOT_TROJAN_M: f64 = 0.23;
    pub const SIGMA_TOT_TNO_M: f64 = 1.34e3;
    /// Section 3.5: the Trojan survey is "≈ 5× less sensitive to
    /// displacements than the MBA survey".
    pub const TROJAN_OVER_MBA_SIGMA_TOT: f64 = 5.0;
    /// Fig. 1: the star ending the main-belt curve, usable asteroids.
    pub const MBA_USABLE: f64 = 3.5e6;
    /// Section 3.6: the smallest LSST trans-Neptunian objects are "near
    /// d_T = 100 km".
    pub const TNO_SMALLEST_KM: f64 = 100.0;
    /// Fig. 2, left panel (d_T = 3 km at 2.6 AU, d = 0.5 m, new Moon), read
    /// off the plot to about 5%: photon noise σ_γ (m) at four star
    /// magnitudes, the last three on the steep branch past the kink.
    pub const FIG2_PHOTON_NOISE_M: [(f64, f64); 4] =
        [(13.0, 11.3), (17.6, 105.0), (18.55, 340.0), (19.0, 700.0)];
    /// Fig. 2: the Gaia DR5 curve σ_G (m) at 2.6 AU, read off the plot.
    pub const FIG2_GAIA_M: [(f64, f64); 2] = [(15.0, 23.0), (18.0, 110.0)];
    /// Fig. 3, the σ_γ = d_T / 4 curve (d = 0.4 m): star magnitude at
    /// which occulters of 0.683, 1 and 3 km stop being detected, read off
    /// the plot to 0.1 mag.
    pub const FIG3_DETECTION_LIMIT: [(f64, f64); 3] = [(0.683, 17.3), (1.0, 17.45), (3.0, 17.85)];
    /// Fig. 3: where the information density peaks (km, G mag).
    pub const FIG3_PEAK: (f64, f64) = (1.3, 16.8);
    /// Figs. 6-9, joint survey with 200 telescopes of 40 cm: σ_M at 400 AU
    /// (Earth masses) reached over 90% of the sky with the Kuiper-belt
    /// floor (the white 0.125 contour of Fig. 6 passes through this array)
    /// and without it (dotted red line of Fig. 8), and the smallest σ_M on
    /// the sky with and without (where the curves of Fig. 9 start).
    pub const SIGMA_M_P90_FLOOR: f64 = 0.125;
    pub const SIGMA_M_P90_NO_FLOOR: f64 = 0.088;
    pub const SIGMA_M_MIN_FLOOR: f64 = 0.085;
    pub const SIGMA_M_MIN_NO_FLOOR: f64 = 0.04;
    /// Abstract: 5σ on 5 Earth masses at 800 AU "for > 90% of potential
    /// sky locations" (Fig. 9 reads 0.91 at 0.125).
    pub const SKY_FRACTION_DETECTED: f64 = 0.9;
    /// Section 6: "MBA surveys achieve 2 − 3× lower uncertainties than the
    /// Trojan ones".
    pub const TROJAN_OVER_MBA_SIGMA_M: (f64, f64) = (2.0, 3.0);
    /// Section 5: σ_M ∝ 1/N "approximately" without the floor.
    pub const SIGMA_M_EXPONENT_IN_N: f64 = -1.0;
    /// Section 5: successful observations per hour on clear nights "in the
    /// 2000–3000 range".
    pub const HOURLY_RATE: (f64, f64) = (2000.0, 3000.0);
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
