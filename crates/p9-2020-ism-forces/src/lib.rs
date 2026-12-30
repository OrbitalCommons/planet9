//! Reproduction of Hoang & Loeb (2020), "Can Planet Nine Be Detected
//! Gravitationally by a Sub-Relativistic Spacecraft?", accepted to ApJL
//! (arXiv:2005.01120, doi:10.3847/2041-8213/ab92a7).
//!
//! # The claim
//!
//! Witten (2020) and Lawrence & Rogoszinski (2020) proposed finding Planet
//! Nine from the time delay or the angular deflection it imprints on a fleet
//! of gram-scale spacecraft flying past at 0.001-0.01 c. Hoang & Loeb point
//! out that such a probe is not on a geodesic: the interstellar medium drags
//! it, and it charges up and feels the interstellar magnetic field. For a 1 g
//! cube passing a 5 Earth-mass planet at 100 AU, drag exceeds the planet's
//! pull above about 0.001 c and the Lorentz force above about 0.005 c, and
//! the turbulent *fluctuations* of both are noise that only a heavier or
//! slower spacecraft overcomes.
//!
//! # What this crate computes
//!
//! The paper is a chain of closed-form scalings; every numerical prefactor in
//! Eqs. (1)-(17) is recomputed here from the formula written next to it and
//! from physical constants. [`Scenario`] holds the paper's parameters,
//! [`reference`] the published prefactors with their equation numbers.
//!
//! Units are CGS-Gaussian throughout, as in the paper (the charging and
//! Lorentz-force formulas are written in Gaussian units there).
//!
//! # What does not reproduce
//!
//! Two prefactors disagree with the formulas they are attached to, each by a
//! power of the signal-to-noise threshold of 3:
//!
//! * Eq. (6), the mass at which gravity equals the magnetic force, is
//!   printed as 5.7 g; the formula of Eq. (5) gives 17.1 g, three times more.
//!   The paper's own Eq. (4) (ratio 6.6 at 1 g, so 6.6^1.5 = 17 g) and
//!   Eq. (17) (89.4 g = 3^1.5 x 17.2 g) agree with 17 g.
//! * Eq. (15), the mass for a drag signal-to-noise of 3, is printed as
//!   4.8e3 g; the formula gives 4.0e4 g. The printed value equals 3 x (the
//!   Eq. 2 prefactor scaled to 0.01 c and dn/n = 0.1) where the formula needs
//!   3^3; the paper's own Eq. (14) (SNR 0.085 at 1 g, so (3/0.085)^3 =
//!   4.4e4 g) agrees with the formula.
//!
//! The remaining prefactors agree to within 8%, the residual being the
//! rounding of constants (the paper does not list the values it used).

use p9_core::analysis::thermal::C_LIGHT;
use p9_core::constants::{AU_M, DAY_S, EARTH_MASS_SOLAR, GM_SUN};

/// Speed of light (cm/s).
pub const C_CGS: f64 = C_LIGHT * 100.0;
/// Astronomical unit (cm).
pub const AU_CM: f64 = AU_M * 100.0;
/// GM of the Earth (cm^3/s^2), from p9-core's solar GM and mass ratio.
pub const GM_EARTH_CGS: f64 = GM_SUN * EARTH_MASS_SOLAR * (AU_CM * AU_CM * AU_CM) / (DAY_S * DAY_S);
/// Mass of a hydrogen nucleus (g), CODATA 2018 proton mass.
pub const M_H_G: f64 = 1.672_621_923_69e-24;
/// Electron mass (g), CODATA 2018.
pub const M_E_G: f64 = 9.109_383_701_5e-28;
/// Elementary charge (esu), CODATA 2018.
pub const E_ESU: f64 = 4.803_204_712_6e-10;
/// Mean mass per hydrogen nucleus of the gas, in units of m_H: the paper's
/// factor 1.4 for 10% helium by number.
pub const MU_GAS: f64 = 1.4;

/// One flyby: planet, geometry, spacecraft and interstellar medium.
#[derive(Debug, Clone, Copy)]
pub struct Scenario {
    /// Planet mass (Earth masses).
    pub planet_mass_earth: f64,
    /// Impact parameter at closest approach (AU).
    pub impact_au: f64,
    /// Spacecraft speed in units of c.
    pub beta: f64,
    /// Spacecraft mass (g).
    pub mass_g: f64,
    /// Spacecraft bulk density (g/cm^3).
    pub density_g_cm3: f64,
    /// Interstellar hydrogen number density (cm^-3).
    pub n_h_cm3: f64,
    /// Magnetic field component perpendicular to the motion (gauss).
    pub b_perp_gauss: f64,
    /// Fractional rms density fluctuation, dn_H / n_H.
    pub density_fluctuation: f64,
    /// Fractional rms magnetic fluctuation, dB / B_perp.
    pub magnetic_fluctuation: f64,
}

impl Scenario {
    /// The normalisation of the paper's equations: 5 Earth masses, 100 AU,
    /// 0.01 c, a 1 g cube of 3 g/cm^3, n_H = 1 cm^-3, B = 5 microgauss,
    /// dn/n = 0.1 and dB/B = 1 (Eqs. 14 and 16).
    pub fn fiducial() -> Self {
        Self {
            planet_mass_earth: 5.0,
            impact_au: 100.0,
            beta: 0.01,
            mass_g: 1.0,
            density_g_cm3: 3.0,
            n_h_cm3: 1.0,
            b_perp_gauss: 5.0e-6,
            density_fluctuation: 0.1,
            magnetic_fluctuation: 1.0,
        }
    }

    pub fn with_beta(self, beta: f64) -> Self {
        Self { beta, ..self }
    }

    pub fn with_impact_au(self, impact_au: f64) -> Self {
        Self { impact_au, ..self }
    }

    pub fn with_mass_g(self, mass_g: f64) -> Self {
        Self { mass_g, ..self }
    }

    fn speed(&self) -> f64 {
        self.beta * C_CGS
    }

    fn gm_planet(&self) -> f64 {
        self.planet_mass_earth * GM_EARTH_CGS
    }

    /// GM_pl / b^2: the planet's pull per unit mass at closest approach
    /// (cm/s^2).
    pub fn gravity_per_mass(&self) -> f64 {
        let b = self.impact_au * AU_CM;
        self.gm_planet() / (b * b)
    }

    /// Edge of the cube, W = (M/rho)^(1/3) (cm). Section 2.
    pub fn width_cm(&self) -> f64 {
        (self.mass_g / self.density_g_cm3).cbrt()
    }

    /// Frontal area A = W^2 (cm^2). Section 2.
    pub fn area_cm2(&self) -> f64 {
        self.width_cm().powi(2)
    }

    /// Drag force 1.4 n_H m_H v^2 A (dyn), with `n` the density to use.
    fn drag_force(&self, n: f64) -> f64 {
        MU_GAS * n * M_H_G * self.speed().powi(2) * self.area_cm2()
    }

    /// F_drag / F_grav, Eq. (1).
    pub fn drag_to_gravity(&self) -> f64 {
        self.drag_force(self.n_h_cm3) / (self.mass_g * self.gravity_per_mass())
    }

    /// Spacecraft mass at which F_drag = F_grav (g), Eq. (2).
    pub fn critical_mass_drag(&self) -> f64 {
        self.mass_for_drag_ratio(self.n_h_cm3, 1.0)
    }

    /// Mass at which gravity is `ratio` times the drag from a gas of density
    /// `n`. F_drag/F_grav scales as M^(-1/3), so the mass is the cube.
    fn mass_for_drag_ratio(&self, n: f64, ratio: f64) -> f64 {
        let per_area = MU_GAS * n * M_H_G * self.speed().powi(2);
        (ratio * per_area / (self.gravity_per_mass() * self.density_g_cm3.powf(2.0 / 3.0))).powi(3)
    }

    /// Saturation charge number, Eq. (3): the surface potential stops rising
    /// at e U = 2 m_e v^2 (impinging protons), and Z = U (W/2) / e.
    pub fn max_charge(&self) -> f64 {
        M_E_G * self.speed().powi(2) * self.width_cm() / (E_ESU * E_ESU)
    }

    /// Lorentz force e Z v B / c (dyn) on the saturated spacecraft in a field
    /// `b_gauss`.
    fn magnetic_force(&self, b_gauss: f64) -> f64 {
        E_ESU * self.max_charge() * self.speed() * b_gauss / C_CGS
    }

    /// F_mag / F_grav, Eq. (4).
    pub fn magnetic_to_gravity(&self) -> f64 {
        self.magnetic_force(self.b_perp_gauss) / (self.mass_g * self.gravity_per_mass())
    }

    /// Spacecraft mass at which F_mag = F_grav (g), Eqs. (5)-(6).
    pub fn critical_mass_magnetic(&self) -> f64 {
        self.mass_for_magnetic_ratio(self.b_perp_gauss, 1.0)
    }

    /// Mass at which gravity is `ratio` times the Lorentz force in a field
    /// `b_gauss`. F_mag/F_grav scales as M^(-2/3), so the mass is the 3/2
    /// power.
    fn mass_for_magnetic_ratio(&self, b_gauss: f64, ratio: f64) -> f64 {
        let x = M_E_G * self.speed().powi(3) * b_gauss
            / (E_ESU * C_CGS * self.density_g_cm3.cbrt() * self.gravity_per_mass());
        (ratio * x).powf(1.5)
    }

    /// Gyroradius M v c / (e Z B) for a given charge number (AU), Eq. (7).
    pub fn gyroradius_au(&self, charge_number: f64) -> f64 {
        self.mass_g * self.speed() * C_CGS / (E_ESU * charge_number * self.b_perp_gauss) / AU_CM
    }

    /// Shift of the impact parameter after a path `distance_au` through the
    /// field, D^2 / R_gyro (AU), Eq. (8).
    pub fn magnetic_impact_shift_au(&self, charge_number: f64, distance_au: f64) -> f64 {
        distance_au * distance_au / self.gyroradius_au(charge_number)
    }

    /// Gravitational time-delay amplitude G M / (v^2 c) (s): the prefactor of
    /// Eq. (11), which multiplies asinh(v t / b).
    pub fn gravitational_delay_s(&self) -> f64 {
        self.gm_planet() / (self.speed().powi(2) * C_CGS)
    }

    /// Gravitational deflection angle 2 G M / (b v^2) (rad), Eq. (12).
    pub fn gravitational_deflection_rad(&self) -> f64 {
        2.0 * self.gm_planet() / (self.impact_au * AU_CM * self.speed().powi(2))
    }

    /// F_grav over the rms drag fluctuation, Eq. (14).
    pub fn snr_drag(&self) -> f64 {
        self.mass_g * self.gravity_per_mass()
            / self.drag_force(self.density_fluctuation * self.n_h_cm3)
    }

    /// Spacecraft mass for which the drag signal-to-noise equals `snr` (g),
    /// Eq. (15).
    pub fn mass_for_snr_drag(&self, snr: f64) -> f64 {
        self.mass_for_drag_ratio(self.density_fluctuation * self.n_h_cm3, snr)
    }

    /// F_grav over the rms Lorentz-force fluctuation, Eq. (16).
    pub fn snr_magnetic(&self) -> f64 {
        self.mass_g * self.gravity_per_mass()
            / self.magnetic_force(self.magnetic_fluctuation * self.b_perp_gauss)
    }

    /// Spacecraft mass for which the magnetic signal-to-noise equals `snr`
    /// (g), Eq. (17).
    pub fn mass_for_snr_magnetic(&self, snr: f64) -> f64 {
        self.mass_for_magnetic_ratio(self.magnetic_fluctuation * self.b_perp_gauss, snr)
    }

    /// Speed (in c) above which drag exceeds gravity; F_drag/F_grav ~ v^2.
    pub fn beta_drag_equals_gravity(&self) -> f64 {
        self.beta / self.drag_to_gravity().sqrt()
    }

    /// Speed (in c) above which the Lorentz force exceeds gravity;
    /// F_mag/F_grav ~ v^3.
    pub fn beta_magnetic_equals_gravity(&self) -> f64 {
        self.beta / self.magnetic_to_gravity().cbrt()
    }
}

/// Time delay from a magnetic shift `impact_shift_au` of the impact parameter
/// over a path `distance_au`: (db)^2 / (D c) (s), Eq. (9).
pub fn magnetic_delay_s(impact_shift_au: f64, distance_au: f64) -> f64 {
    (impact_shift_au * AU_CM).powi(2) / (distance_au * AU_CM * C_CGS)
}

/// Angular deflection db / D (rad), Eq. (10).
pub fn magnetic_deflection_rad(impact_shift_au: f64, distance_au: f64) -> f64 {
    impact_shift_au / distance_au
}

/// rms electron-density fluctuation on a scale `scale_cm` for a Kolmogorov
/// spectrum of amplitude `cn2` (cm^-20/3), Eq. (13) (cm^-3).
pub fn density_fluctuation_cm3(cn2: f64, scale_cm: f64) -> f64 {
    6.4e-4 * (cn2 / 5.0e-17).sqrt() * (scale_cm / 1.0e14).cbrt()
}

/// Published values, each with where it is printed.
pub mod reference {
    /// Section 2: a 1 g cube of 3 g/cm^3 has W ~ 0.7 cm.
    pub const WIDTH_CM: f64 = 0.7;
    /// Section 2: and frontal area ~ 0.5 cm^2.
    pub const AREA_CM2: f64 = 0.5;
    /// Eq. (1): F_drag/F_grav at 0.01 c.
    pub const DRAG_TO_GRAVITY: f64 = 117.3;
    /// Eq. (2): critical mass against drag at 0.001 c (g).
    pub const CRITICAL_MASS_DRAG_G: f64 = 1.6;
    /// Text after Eq. (2): the same at 0.01 c, "~10^3 kg" (g).
    pub const CRITICAL_MASS_DRAG_FAST_G: f64 = 1.0e6;
    /// Eq. (3): saturation charge number at 0.01 c.
    pub const MAX_CHARGE: f64 = 2.5e8;
    /// Eq. (4): F_mag/F_grav at 0.01 c.
    pub const MAGNETIC_TO_GRAVITY: f64 = 6.6;
    /// Eq. (6): critical mass against the magnetic force at 0.01 c (g).
    pub const CRITICAL_MASS_MAGNETIC_G: f64 = 5.7;
    /// Eq. (7): gyroradius for 1 g, 0.01 c, Z = 1e9, 5 microgauss (AU).
    pub const GYRORADIUS_AU: f64 = 2.5e11;
    /// Eq. (8): impact-parameter shift over 500 AU for the same (AU).
    pub const IMPACT_SHIFT_AU: f64 = 1.0e-6;
    /// Eq. (9): magnetic time delay for a 1e-6 AU shift over 500 AU (s).
    pub const MAGNETIC_DELAY_S: f64 = 1.0e-12;
    /// Eq. (10): magnetic deflection for the same (rad).
    pub const MAGNETIC_DEFLECTION_RAD: f64 = 2.0e-9;
    /// Eq. (11): gravitational time-delay prefactor at 0.01 c (s).
    pub const GRAVITATIONAL_DELAY_S: f64 = 7.0e-7;
    /// Eq. (12): gravitational deflection at 100 AU and 0.01 c (rad).
    pub const GRAVITATIONAL_DEFLECTION_RAD: f64 = 2.8e-11;
    /// Section 4.1: C_n^2 from Voyager 1, 10^-2.79 m^-20/3 in cm^-20/3.
    pub const CN2_CM: f64 = 7.52e-17;
    /// Section 4.1: rms electron-density fluctuation on 500 AU (cm^-3).
    pub const DENSITY_FLUCTUATION_CM3: f64 = 0.0033;
    /// Section 4.1: mean local electron density (cm^-3).
    pub const MEAN_ELECTRON_DENSITY_CM3: f64 = 0.04;
    /// Section 4.1: dn_e / n_e.
    pub const FRACTIONAL_FLUCTUATION: f64 = 0.08;
    /// Eq. (14): drag signal-to-noise at 0.01 c.
    pub const SNR_DRAG: f64 = 0.085;
    /// Eq. (15): mass for a drag signal-to-noise of 3 at 0.01 c (g).
    pub const MASS_SNR3_DRAG_G: f64 = 4.8e3;
    /// Eq. (16): magnetic signal-to-noise at 0.01 c.
    pub const SNR_MAGNETIC: f64 = 0.15;
    /// Eq. (17): mass for a magnetic signal-to-noise of 3 at 0.01 c (g).
    pub const MASS_SNR3_MAGNETIC_G: f64 = 89.4;
    /// Abstract and Section 5: drag dominates above this speed (c).
    pub const BETA_DRAG_DOMINATES: f64 = 0.001;
    /// Text after Eq. (4): the magnetic force dominates above this speed (c).
    pub const BETA_MAGNETIC_DOMINATES: f64 = 0.0055;
    /// Section 3 (Fig. 1 right): mass that overcomes drag at 0.001 c for
    /// b = 30 AU and b = 150 AU (g), read by the authors off their figure.
    pub const FIG1_MASS_DRAG_G: [(f64, f64); 2] = [(30.0, 1.0e-3), (150.0, 10.0)];
    /// Section 4.1 (Fig. 2 blue): mass for SNR_drag = 3 at 0.001 c for
    /// b = 50 AU and b = 200 AU (g).
    pub const FIG2_MASS_DRAG_G: [(f64, f64); 2] = [(50.0, 1.0e-3), (200.0, 20.0)];
    /// Section 4.1 (Fig. 2 red): mass for SNR_mag = 3 at 0.001 c for
    /// b = 50 AU and b = 200 AU (g).
    pub const FIG2_MASS_MAGNETIC_G: [(f64, f64); 2] = [(50.0, 1.0e-3), (200.0, 0.01)];
}
