//! Reproduction of Heller, Anglada-Escudé, Hippke & Kervella (2020),
//! "Low-cost precursor of an interstellar mission", A&A 641, A45
//! (arXiv:2007.12814, doi:10.1051/0004-6361/202038687).
//!
//! # The claim
//!
//! Sunlight pushes outward as 1/r², exactly as solar gravity pulls inward, so
//! a sail whose mass per cross-section σ is below a fixed critical value
//! σ☉ = L☉ / (4π c G M☉) = 7.69e-4 kg/m² (Eq. 7) is unbound at any distance.
//! Aerographite, a carbon foam of 0.18 kg/m³, gets there as a hollow sphere
//! with a shell thinner than about 1 mm. Released at 1 AU a 0.5 mm shell
//! passes Mars in 60 d and Pluto in 4.3 yr; a 1 µm shell released at 0.04 AU
//! leaves at nearly 6900 km/s. A 1 m sphere with a 100 µm shell weighs
//! 230 mg and can carry 2.2 g and still escape. The authors name a search
//! for Planet Nine, at 380-980 AU, as one use of such a probe (Section 4).
//!
//! # What this crate computes
//!
//! Everything in Sections 2, 3.1, 4.1 and 4.2 that is a number:
//!
//! * [`critical_surface_density`] and the Table 1 lengths ([`MATERIALS`]).
//! * [`Sail`]: radial motion under the net 1/r² force, both by the paper's
//!   one-minute Euler scheme (Eqs. 15-16, [`Sail::euler_travel_time_days`])
//!   and in closed form ([`Sail::travel_time_days`]); the terminal speed of
//!   Eq. (19).
//! * [`critical_surface_density_near_earth`], Eq. (22).
//! * [`HollowSphere`]: mass and payload margin, Eq. (28).
//! * [`equilibrium_temperature`], Eq. (25), and the Wien peak.
//!
//! Not reproduced: the two-dimensional escape simulations from the ISS and
//! geostationary orbit (Section 3.2, Fig. 6; thresholds 3.5e-6 and
//! 1.7e-4 kg/m²) and the JWST exposure-time-calculator limits of Section 4.1.
//!
//! # Two things worth knowing about the published numbers
//!
//! * The paper does not state its solar luminosity. With the IAU 2015
//!   nominal 3.828e26 W held in p9-core, σ☉ comes out 0.5% below the
//!   published 7.6946e-4 kg/m² (the older 3.846e26 W gives 7.692e-4), and
//!   everything proportional to it inherits that 0.5%.
//! * Section 2.2.4 rounds the critical shell thickness from 1.07 mm to
//!   "1 mm ... in the following". The terminal speeds and Proxima travel
//!   times quoted in Section 2.5 (42, 1331, 211, 6657 km/s; 956 to
//!   30,204 yr) are reproduced to four figures with that rounded value
//!   ([`Sail::hollow_sphere_rounded`]) and are 3-6% below what Eq. (19)
//!   gives with the unrounded σ☉. The abstract's "nearly 6900 km/s" and
//!   "185 yr" for the same sail are the unrounded values, and so are the
//!   Fig. 1 travel times. Both are tested.

use p9_core::analysis::thermal::{C_LIGHT, L_SUN_W};
use p9_core::constants::{AU_M, DAY_S, EARTH_MASS_SOLAR, EARTH_RADIUS_KM, GM_SUN, YEAR_DAYS};
use std::f64::consts::PI;

/// Solar GM (m³/s²) from p9-core's AU³/day² value.
pub const GM_SUN_SI: f64 = GM_SUN * (AU_M * AU_M * AU_M) / (DAY_S * DAY_S);
/// Earth GM (m³/s²).
pub const GM_EARTH_SI: f64 = GM_SUN_SI * EARTH_MASS_SOLAR;
/// Earth equatorial radius (m).
pub const R_EARTH_M: f64 = EARTH_RADIUS_KM * 1.0e3;
/// Stefan-Boltzmann constant (W m⁻² K⁻⁴), CODATA 2018.
pub const SIGMA_SB: f64 = 5.670_374_419e-8;
/// Standard gravity (m/s²).
pub const G0: f64 = 9.806_65;
/// Light-year (m).
pub const LIGHT_YEAR_M: f64 = C_LIGHT * YEAR_DAYS * DAY_S;
/// Bulk density of aerographite (kg/m³), Mecklenburg et al. (2012) as
/// quoted in Section 2.2.4.
pub const RHO_AEROGRAPHITE: f64 = 0.18;
/// The paper's rounded critical shell thickness for aerographite (m),
/// Section 2.2.4.
pub const ROUNDED_CRITICAL_SHELL_M: f64 = 1.0e-3;
/// Semi-major axis of Mars (AU).
pub const A_MARS_AU: f64 = 1.523_7;
/// Semi-major axis of Pluto (AU).
pub const A_PLUTO_AU: f64 = 39.48;

/// Critical mass per cross-section for escape from interplanetary space,
/// σ☉ = L☉ / (4π c G M☉) (kg/m²), Eq. (7).
pub fn critical_surface_density() -> f64 {
    L_SUN_W / (4.0 * PI * C_LIGHT * GM_SUN_SI)
}

/// Critical σ at distance `d_m` from the Earth's centre on the Sun-Earth
/// line, on the far side from the Sun (kg/m²), Eq. (22).
pub fn critical_surface_density_near_earth(d_m: f64) -> f64 {
    let r = AU_M + d_m;
    L_SUN_W / (4.0 * PI * C_LIGHT * (GM_SUN_SI + r * r / (d_m * d_m) * GM_EARTH_SI))
}

/// How the sail's shape enters the critical length of Eq. (14).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Geometry {
    /// Slab of thickness l: σ = ρ l (Eq. 8).
    Cuboid,
    /// Solid sphere of radius l: σ = 4ρl/3 (Eq. 10).
    Sphere,
    /// Thin shell of thickness ε: σ ≈ 4ρε (Eq. 12).
    Shell,
}

impl Geometry {
    /// κ_geo of Eq. (14).
    pub fn coupling(self) -> f64 {
        match self {
            Geometry::Cuboid => 1.0,
            Geometry::Sphere => 0.75,
            Geometry::Shell => 0.25,
        }
    }
}

/// A sail material of Table 1.
#[derive(Debug, Clone, Copy)]
pub struct Material {
    pub name: &'static str,
    /// Bulk density (kg/m³).
    pub density: f64,
    /// Radiation coupling κ_rad = A + 2R.
    pub kappa_rad: f64,
    /// Published characteristic length κ_rad σ☉ / ρ (m), Table 1.
    pub published_length_m: f64,
}

impl Material {
    /// Largest dimension that still escapes, κ_geo κ_rad σ☉ / ρ (m),
    /// Eq. (14).
    pub fn critical_length_m(&self, geometry: Geometry) -> f64 {
        geometry.coupling() * self.kappa_rad * critical_surface_density() / self.density
    }
}

/// Table 1.
pub const MATERIALS: [Material; 5] = [
    Material {
        name: "Aerographite",
        density: RHO_AEROGRAPHITE,
        kappa_rad: 1.0,
        published_length_m: 4.27e-3,
    },
    Material {
        name: "Carbon nanofoam",
        density: 2.0,
        kappa_rad: 1.0,
        published_length_m: 3.85e-4,
    },
    Material {
        name: "Mylar film",
        density: 1390.0,
        kappa_rad: 1.9,
        published_length_m: 1.05e-6,
    },
    Material {
        name: "Aluminum foil",
        density: 2700.0,
        kappa_rad: 1.8,
        published_length_m: 5.13e-7,
    },
    Material {
        name: "Sand (SiO2)",
        density: 2600.0,
        kappa_rad: 1.0,
        published_length_m: 2.96e-7,
    },
];

/// A sail on a radial trajectory. Radiation and gravity both go as 1/r², so
/// one number fixes the motion: the ratio of the two forces.
#[derive(Debug, Clone, Copy)]
pub struct Sail {
    /// F_rad / |F_grav| = κ_rad σ☉ / σ. Above 1 the sail is unbound.
    pub lightness: f64,
}

impl Sail {
    /// From mass per cross-section σ (kg/m²) and κ_rad.
    pub fn from_surface_density(sigma: f64, kappa_rad: f64) -> Self {
        Self {
            lightness: kappa_rad * critical_surface_density() / sigma,
        }
    }

    /// Aerographite shell of thickness `shell_m`, κ_rad = 1, σ = 4ρε.
    pub fn hollow_sphere(shell_m: f64) -> Self {
        Self::from_surface_density(4.0 * RHO_AEROGRAPHITE * shell_m, 1.0)
    }

    /// The same with the paper's rounded critical thickness of 1 mm, as used
    /// for the numbers of Section 2.5.
    pub fn hollow_sphere_rounded(shell_m: f64) -> Self {
        Self {
            lightness: ROUNDED_CRITICAL_SHELL_M / shell_m,
        }
    }

    /// Net outward GM: acceleration is this over r² (m³/s²).
    fn net_gm(&self) -> f64 {
        GM_SUN_SI * (self.lightness - 1.0)
    }

    /// Outward acceleration at `r_au` (m/s²), Eq. (3) over the mass.
    pub fn acceleration(&self, r_au: f64) -> f64 {
        let r = r_au * AU_M;
        self.net_gm() / (r * r)
    }

    /// Speed at infinity after release at rest at `r_au` (m/s), Eq. (19).
    pub fn terminal_speed(&self, r_au: f64) -> f64 {
        (2.0 * self.net_gm() / (r_au * AU_M)).sqrt()
    }

    /// Time to coast `distance_m` at the terminal speed (yr): the paper's
    /// travel time to Proxima, Fig. 2(b).
    pub fn cruise_time_yr(&self, r_au: f64, distance_m: f64) -> f64 {
        distance_m / self.terminal_speed(r_au) / (YEAR_DAYS * DAY_S)
    }

    /// Time from release at rest at `r0_au` to reaching `r_au` (days), in
    /// closed form: with k the net GM,
    /// t = sqrt(r0 / 2k) [ sqrt(r (r - r0)) + r0 acosh(sqrt(r / r0)) ].
    pub fn travel_time_days(&self, r0_au: f64, r_au: f64) -> f64 {
        let (r0, r) = (r0_au * AU_M, r_au * AU_M);
        let t = (r0 / (2.0 * self.net_gm())).sqrt()
            * ((r * (r - r0)).sqrt() + r0 * (r / r0).sqrt().acosh());
        t / DAY_S
    }

    /// The same by the paper's scheme, Eqs. (15)-(16): explicit Euler with a
    /// constant step `dt_s` (the paper uses one minute). Also returns the
    /// speed on arrival (m/s).
    pub fn euler_travel_time_days(&self, r0_au: f64, r_au: f64, dt_s: f64) -> (f64, f64) {
        let k = self.net_gm();
        let target = r_au * AU_M;
        let (mut r, mut v, mut t) = (r0_au * AU_M, 0.0_f64, 0.0_f64);
        while r < target {
            let a = k / (r * r);
            r += dt_s * v;
            v += dt_s * a;
            t += dt_s;
        }
        (t / DAY_S, v)
    }
}

/// A hollow aerographite sphere with a payload.
#[derive(Debug, Clone, Copy)]
pub struct HollowSphere {
    /// Outer radius (m).
    pub radius_m: f64,
    /// Shell thickness (m).
    pub shell_m: f64,
}

impl HollowSphere {
    /// Cross-section πl² (m²).
    pub fn cross_section_m2(&self) -> f64 {
        PI * self.radius_m * self.radius_m
    }

    /// Shell mass in the thin-shell limit, 4ρε S (kg), Eq. (12).
    pub fn shell_mass_kg(&self) -> f64 {
        4.0 * RHO_AEROGRAPHITE * self.shell_m * self.cross_section_m2()
    }

    /// Extra mass that still leaves the sphere unbound, S (σ☉ - 4ρε) (kg),
    /// Eq. (28).
    pub fn mass_margin_kg(&self) -> f64 {
        self.cross_section_m2()
            * (critical_surface_density() - 4.0 * RHO_AEROGRAPHITE * self.shell_m)
    }

    /// σ with a payload of `payload_kg` on board (kg/m²).
    pub fn surface_density(&self, payload_kg: f64) -> f64 {
        (self.shell_mass_kg() + payload_kg) / self.cross_section_m2()
    }

    /// The loaded sphere as a [`Sail`] with κ_rad = 1.
    pub fn sail(&self, payload_kg: f64) -> Sail {
        Sail::from_surface_density(self.surface_density(payload_kg), 1.0)
    }
}

/// Radius of the sphere of shell thickness `shell_m` whose shell alone has
/// mass `mass_kg` (m): the 1 g, 500 µm example of Fig. 4.
pub fn radius_for_shell_mass(mass_kg: f64, shell_m: f64) -> f64 {
    (mass_kg / (4.0 * RHO_AEROGRAPHITE * shell_m) / PI).sqrt()
}

/// Equilibrium temperature of a black sail at `r_au` (K), Eq. (25), with
/// redistribution factor `f` (the paper uses f = 2 and zero albedo).
pub fn equilibrium_temperature(r_au: f64, f: f64) -> f64 {
    let r = r_au * AU_M;
    (L_SUN_W / (4.0 * PI * r * r * f * SIGMA_SB)).powf(0.25)
}

/// Published values, each with where it is printed.
pub mod reference {
    /// Eq. (7): σ☉ (kg/m²).
    pub const SIGMA_SUN: f64 = 7.6946e-4;
    /// Section 2.2.4: critical thickness for solid carbon, 2260 kg/m³ (m).
    pub const L_MAX_SOLID_CARBON_M: f64 = 340.0e-9;
    /// Section 2.2.4: critical radius of a filled aerographite sphere (m).
    pub const L_SPHERE_AEROGRAPHITE_M: f64 = 3.21e-3;
    /// Section 2.2.4: critical shell thickness of aerographite (m).
    pub const L_SHELL_AEROGRAPHITE_M: f64 = 1.07e-3;
    /// Section 2.4 (Fig. 1): (release AU, shell m, days to Mars, days to
    /// Pluto). The 4.2 yr of the text is 4.3 yr in the abstract.
    pub const FIG1_TRAVEL: [(f64, f64, f64, f64); 4] = [
        (0.04, 1.0e-6, 0.4, 9.9),
        (1.0, 1.0e-6, 2.0, 52.0),
        (0.04, 500.0e-6, 12.0, 304.0),
        (1.0, 500.0e-6, 60.0, 4.2 * 365.25),
    ];
    /// Abstract: Pluto from 1 AU with a 0.5 mm shell (yr).
    pub const ABSTRACT_PLUTO_YR: f64 = 4.3;
    /// Section 2.4: launch acceleration, 1 µm shell at 0.04 AU (g).
    pub const MAX_ACCELERATION_THIN_G: f64 = 400.0;
    /// Section 2.4: launch acceleration, 500 µm shell at 1 AU (g).
    pub const MAX_ACCELERATION_THICK_G: f64 = 6.9e-4;
    /// Section 2.4: terminal speed, 1 µm shell from 0.04 AU (fraction of c).
    pub const TERMINAL_THIN_C: f64 = 0.023;
    /// Section 2.5: escape speed from the solar surface and from 1 AU (km/s).
    pub const ESCAPE_SURFACE_KMS: f64 = 617.5;
    pub const ESCAPE_1AU_KMS: f64 = 42.1;
    /// Section 2.5: (release AU, shell m, terminal speed km/s, years to
    /// Proxima).
    pub const SEC25_TERMINAL: [(f64, f64, f64, f64); 4] = [
        (1.0, 500.0e-6, 42.0, 30_204.0),
        (1.0, 1.0e-6, 1331.0, 956.0),
        (0.04, 500.0e-6, 211.0, 6041.0),
        (0.04, 1.0e-6, 6657.0, 191.0),
    ];
    /// Abstract: 1 µm shell from 0.04 AU, "nearly 6900 km/s" and 185 yr.
    pub const ABSTRACT_TERMINAL_KMS: f64 = 6900.0;
    pub const ABSTRACT_PROXIMA_YR: f64 = 185.0;
    /// Section 1: distance of Proxima Centauri (light-years).
    pub const PROXIMA_LY: f64 = 4.2439;
    /// Section 3.1: σ⊕ at the Earth's surface, at 400 km altitude and at the
    /// Moon's distance of about 60 Earth radii (kg/m²).
    pub const SIGMA_EARTH_SURFACE: f64 = 4.65e-7;
    pub const SIGMA_EARTH_ISS: f64 = 5.26e-7;
    pub const SIGMA_EARTH_MOON: f64 = 5.28e-4;
    /// Fig. 4 caption: a 1 g, 500 µm shell has σ = 3.6e-4 kg/m², a
    /// cross-section of 2.78 m² and a radius of 94 cm.
    pub const FIG4_SIGMA: f64 = 3.6e-4;
    pub const FIG4_AREA_M2: f64 = 2.78;
    pub const FIG4_RADIUS_M: f64 = 0.94;
    /// Section 4.1: temperature and Wien peak at 2 AU and at 3 AU (K, µm).
    pub const THERMAL: [(f64, f64, f64); 2] = [(2.0, 234.0, 12.4), (3.0, 191.0, 15.1)];
    /// Section 4.2: (shell m, radius m, shell mass g, margin g).
    pub const MASS_MARGINS: [(f64, f64, f64, f64); 4] = [
        (1.0e-6, 1.0, 2.3e-3, 2.4),
        (1.0e-6, 5.0, 57.0e-3, 60.0),
        (100.0e-6, 1.0, 0.23, 2.2),
        (100.0e-6, 5.0, 5.7, 55.0),
    ];
    /// Section 4.2: radius whose margin is 1 g with a 1 µm shell (m), and
    /// that sphere's own mass (g).
    pub const RADIUS_FOR_1G_MARGIN_M: f64 = 0.65;
    pub const MASS_AT_THAT_RADIUS_G: f64 = 1.0e-3;
    /// Section 4.2: (shell m, radius m, payload g, σ kg/m², years to Pluto
    /// from 1 AU).
    pub const LOADED: [(f64, f64, f64, f64, f64); 3] = [
        (1.0e-6, 1.0, 1.0, 3.2e-4, 3.9),
        (100.0e-6, 1.0, 1.0, 3.9e-4, 4.7),
        (100.0e-6, 5.0, 10.0, 2.0e-4, 2.8),
    ];
    /// Section 4.2: σ of the 5 m, 1 µm sphere with 10 g (kg/m²).
    pub const LOADED_SIGMA_5M_THIN: f64 = 1.3e-4;
    /// Section 5: terminal speed from 1 AU with a 1 g payload on a 1 m
    /// sphere, 1 µm and 100 µm shells (km/s).
    pub const LOADED_TERMINAL_KMS: [(f64, f64); 2] = [(1.0e-6, 51.0), (100.0e-6, 41.0)];
    /// Section 4: expected semi-major axis of Planet Nine (AU), from
    /// Batygin & Brown (2016) and Brown & Batygin (2016). No travel time is
    /// given in the paper.
    pub const PLANET_NINE_AU: (f64, f64) = (380.0, 980.0);
}
