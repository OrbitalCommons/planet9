//! Reproduction of Koprucu & Tekin (2024), "A search for Planet Nine with
//! small spacecraft: Three-body, post-Newtonian, non-gravitational,
//! planetary and Kuiper Belt effects", Acta Astronautica 225, 444
//! (arXiv:2309.11863, doi:10.1016/j.actaastro.2024.09.020).
//!
//! # The claim
//!
//! A spacecraft passing Planet Nine (6.2 Earth masses, 380 AU) at 30 AU and
//! 0.001 c is deflected by 2μ/(ρv²) ≈ 1e-8 rad (Eq. 15), above the 1e-9 rad
//! that VLBI could measure. The paper asks what else deflects it. Its
//! answers: the Sun matters only by moving Planet Nine (the three-body
//! deflection is a little smaller or larger than the two-body one depending
//! on the geometry); the giant planets give about a tenth of the signal; the
//! Kuiper Belt 1e-5 of it; the interstellar magnetic field less than the
//! threshold; general relativity between 1e-3 and 1e-16 of it; and solar
//! radiation pressure (at low speed) and interstellar drag (at high speed)
//! give more than the signal.
//!
//! # What this crate computes
//!
//! * [`orders`]: every number the paper states in the text, from the
//!   formula printed with it: Eqs. (15)-(17), (22), (32), (34), (36), (38),
//!   (39), (41).
//! * [`flyby`]: the two initial configurations of Figs. 3-4 and the
//!   deflection produced by any perturbing acceleration on the Sun-bound
//!   nominal trajectory, integrated as a linearised deviation (Encke's
//!   method) so that a 1e-13 rad deflection is not lost in round-off.
//! * [`perturbations`]: Planet Nine in the circular restricted three-body
//!   problem, the four giant planets, drag, the Lorentz force and solar
//!   radiation pressure, with the paper's spacecraft (120 m², 5.45 kg,
//!   1.42 g/cm³).
//!
//! # What can and cannot be compared
//!
//! The results of Sections 3-7 are published only as curves (Figs. 5-10),
//! so the tests compare the statements the text makes about them. Three
//! things the paper leaves open had to be chosen here, and are stated in
//! [`flyby`]: on which side of Planet Nine the spacecraft passes, where the
//! stationary planets sit, and what "angular displacement" means for a
//! force that is not transverse. With the deflection defined as the change
//! of the velocity direction over the measurement window, the three-body
//! orderings of Figs. 5-6 mostly hold, but case B at 50 AU is slightly below
//! the two-body value at the two higher sampled speeds. The planets reach
//! about a tenth of the signal at some stationary phases; their longitudes
//! are unspecified. The magnetic force is below threshold. Solar
//! radiation pressure and drag exceed the signal, and swap places as the
//! leading term between 30 and 45 AU/yr, only when the along-track velocity
//! change is counted as well. One statement does not reproduce under either
//! definition: that the drag displacement grows with speed and is slightly
//! below the Planet Nine signal at low speed. Here it is independent of
//! speed (the force goes as v², the time in the window as 1/v) and ten
//! times the signal at 15 AU/yr.
//!
//! [`integrated`] exports all of these ratios, including every tested giant
//! longitude and separate transverse/full-vector observables. All film values
//! remain context-only: the magnetic maximum 1.21924e-13 rad is nearly four
//! orders below the printed 1e-9 rad bound, too loose to validate the model.
//! The paper prints only that bound; its plotted value cannot be compared
//! without digitising. Other trend misses and unspecified giant phases remain
//! explicit; the Eq. 15 formula value is not an independent comparison.

pub mod flyby;
pub mod orders;
pub mod perturbations;

/// Published values, each with where it is printed.
pub mod reference {
    /// Section 2: μ_P9 ≈ 6.2 μ_E and a_P9 ≈ 380 AU.
    pub const MU_P9_EARTH: f64 = 6.2;
    pub const A_P9_AU: f64 = 380.0;
    /// Section 2: smallest impact parameter for 1000 spacecraft (AU).
    pub const IMPACT_AU: f64 = 30.0;
    /// Section 2: "v = 0.001c ≈ 63 AU/year".
    pub const BETA: f64 = 0.001;
    pub const SPEED_AU_YR: f64 = 63.0;
    /// Section 2: kinetic energy "eight orders of magnitude larger" than the
    /// potential energy in the field of Planet Nine.
    pub const KINETIC_OVER_POTENTIAL: f64 = 1.0e8;
    /// Eq. (15): deflection angle (rad).
    pub const DEFLECTION_RAD: f64 = 1.0e-8;
    /// Section 2: VLBI detection threshold (rad).
    pub const THRESHOLD_RAD: f64 = 1.0e-9;
    /// Eq. (16): solar over Planet Nine acceleration.
    pub const SUN_OVER_P9_ACCELERATION: f64 = 335.0;
    /// Eq. (17): solar over Planet Nine tidal acceleration.
    pub const SUN_OVER_P9_TIDE: f64 = 26.0;
    /// Section 3: measurement starts this far before Planet Nine (AU) and
    /// lasts twice the time to reach it.
    pub const WINDOW_AU: f64 = 150.0;
    /// Section 3: spacecraft released at 5 AU; initial position (AU).
    pub const START_AU: (f64, f64) = (5.0, -5.0);
    /// Figs. 5-6: impact parameters (AU); slowest speed considered (AU/yr).
    pub const IMPACTS_AU: [f64; 4] = [30.0, 50.0, 100.0, 150.0];
    pub const SLOWEST_AU_YR: f64 = 15.0;
    /// Section 4: Kuiper Belt ring radius (AU) and mass (Earth masses).
    pub const KUIPER_RADIUS_AU: f64 = 43.6;
    pub const KUIPER_MASS_EARTH: f64 = 1.97e-2;
    /// Eq. (22): Planet Nine over Kuiper Belt force.
    pub const P9_OVER_KUIPER: f64 = 1.0e5;
    /// Sections 5-7: spacecraft of the solar-sail demonstration mission.
    pub const AREA_M2: f64 = 120.0;
    pub const MASS_KG: f64 = 5.45;
    pub const DENSITY_G_CM3: f64 = 1.42;
    /// Section 5: interstellar proton density (cm⁻³).
    pub const N_H_CM3: f64 = 1.0;
    /// Section 6: perpendicular magnetic field (gauss).
    pub const B_PERP_GAUSS: f64 = 5.0e-6;
    /// Section 7: reflectivity coefficient, photospheric intensity (W/m²)
    /// and photospheric radius (km).
    pub const C_R: f64 = 1.5;
    pub const S0_W_M2: f64 = 63.15e6;
    pub const R0_KM: f64 = 696_000.0;
    /// Eq. (32): Newtonian pull of Planet Nine over the frame-dragging of
    /// the solar system (Jupiter's orbital angular momentum).
    pub const P9_OVER_FRAME_DRAGGING_SOLAR_SYSTEM: f64 = 1.0e6;
    /// Eq. (34): ... over that of Planet Nine's orbital angular momentum,
    /// with e = 0.2.
    pub const P9_OVER_FRAME_DRAGGING_P9_ORBIT: f64 = 1.0e9;
    pub const E_P9: f64 = 0.2;
    /// Eq. (36): ... over that of an extremal black hole of the same mass.
    pub const P9_OVER_FRAME_DRAGGING_BLACK_HOLE: f64 = 1.0e16;
    /// Eq. (38): ... over the Schwarzschild correction of the Sun.
    pub const P9_OVER_SCHWARZSCHILD_SUN: f64 = 1.0e3;
    /// Eq. (39): ... over the Schwarzschild correction of Planet Nine.
    pub const P9_OVER_SCHWARZSCHILD_P9: f64 = 1.0e5;
    /// Eq. (41): ... over the geodetic precession term.
    pub const P9_OVER_GEODETIC: f64 = 1.0e5;
}

pub mod integrated;
