//! The three field-star populations of Section 3.3 (G01, H87, R02) and the
//! paper's sampler for random flybys.
//!
//! # The sampler
//!
//! The paper follows Zeebe & Hernandez (2025, arXiv:2506.10158, Section 3),
//! which spells the method out:
//!
//! * a stellar type i is drawn with probability n_i σ_i / Σ n σ (their
//!   Eqs. 3–4), and carries its own mass, dispersion and solar apex speed;
//! * the star enters the r_max = 1 pc sphere with inward radial speed
//!   v₃ = σ √(−2 ln(1−q)) and two Gaussian tangential components of
//!   dispersion σ (Eqs. 6–11). The speed is then σ √(2 Γ₂) with Γ₂ a
//!   Gamma(2) variate, and the impact parameter b = r_max v⊥/v has b²
//!   uniform on [0, r_max²], independent of the speed;
//! * the speed is rescaled to |v − v⊙| for a random orientation of the Sun's
//!   peculiar velocity (Section 3.1.4): v_f = √(v² + v⊙² − 2 v v⊙ ζ), ζ
//!   uniform on [−1, 1].
//!
//! Stars are injected one at a time, at 18.5 Myr⁻¹ (G01) or 20.6 Myr⁻¹
//! (H87, R02) within 1 pc on average (Section 3.3). That rate is set by the
//! injection cadence (about one star per 50 kyr), not by Σ n σ.
//!
//! # Where the tables come from
//!
//! * **G01**: García-Sánchez et al. (2001, A&A 379, 634) Table 8 — 13 types
//!   with dispersion v*, solar apex speed v⊙ and number density n*. The
//!   table has no masses; they are those of Rickman et al. (2008,
//!   arXiv:0804.2560) Table I, which Zeebe & Hernandez cite alongside it.
//!   The Table 8 dispersions are three-dimensional (Rickman: σ*² = σ_u² +
//!   σ_v² + σ_w²); the sampler takes a one-dimensional σ, so σ = σ*/√3.
//!   That reading gives a mean encounter speed near 50 km/s, as in Fig. 2 of
//!   Zeebe & Hernandez; using σ* itself would give about 80 km/s.
//! * **H87** and **R02**: the 19 mass bins and number densities of Heisler
//!   et al. (1987) Table 1, and the Reid et al. (2002) mass function on the
//!   same bins plus two below 0.11 M☉, are read off the paper's Fig. E.9,
//!   which is vector art: the marker coordinates give (m, n) to four digits,
//!   and both curves integrate to the stated 0.036 M☉ pc⁻³. White dwarfs
//!   (0.65 M☉, Table 1 row R046) add 0.005 M☉ pc⁻³ (Section 3.3).
//!
//! # What is not published
//!
//! * The H87 per-type dispersions (Heisler et al. 1987, Table 1; Icarus,
//!   not openly readable) and the apex speed assigned to each H87 bin. Each
//!   H87/R02 bin takes σ*/√3 and v⊙ from the G01 type of nearest mass. That
//!   stand-in returns 13.08 Myr⁻¹ from Eq. (5) of Zeebe & Hernandez, against
//!   their 13.15 Myr⁻¹ for the real H87 table.
//! * How a mass is assigned within a type. Table 1 of the paper lists G01
//!   stars of 0.26, 0.63 and 0.46 M☉ and an H87 star of 0.47 M☉, none of
//!   which is a type mass (G01: 0.21, 0.47, 0.69, …; H87: 0.41, 0.51, …), so
//!   the paper's sampler spreads masses by a rule it does not state. The
//!   mass histograms in Fig. 2 of Zeebe & Hernandez (1,800 stars per option,
//!   vector art, [`ZH25_FIG2_G01_MASS`] and [`ZH25_FIG2_H87_MASS`]) show the
//!   rule's main feature: the 0.20–0.30 M☉ bar of the G01 panel holds 378
//!   stars, where the M5 type alone (61% of the flux, 0.21 M☉) would put
//!   1,090, and 1,152 lie between 0.20 and 0.51 M☉. The M5 stars are spread
//!   evenly up to the M0 mass, and the H87 bars are filled between the bin
//!   masses in the same way. [`MassRule::SpreadToNext`], the default here,
//!   therefore draws a main-sequence star's mass uniformly between its
//!   type's mass and that of the next more massive type; white dwarfs,
//!   giants and the most massive type keep theirs (the white dwarfs stand
//!   out as spikes in both panels). The rule reproduces the low-mass bars
//!   (85% of the stars); above 0.8 M☉ the G01 panel has more stars at
//!   0.82–0.93 M☉ and fewer G and F stars than it predicts, and no star at
//!   the giants' 4 M☉, so the paper's rule for those rows is still unknown.
//!   [`MassRule::TypeMass`] gives every star its type's mass, for comparison.
//! * Whether the R02 option keeps the white dwarfs. Here it does.

use p9_core::constants::{KMS_TO_AUDAY, PC_AU};
use rand::Rng;
use std::f64::consts::PI;

/// Main-sequence mass density (M☉ pc⁻³), Section 3.3 and Appendix E.
pub const RHO_MS_MSUN_PC3: f64 = 0.036;
/// White-dwarf mass density (M☉ pc⁻³), Section 3.3.
pub const RHO_WD_MSUN_PC3: f64 = 0.005;
/// White-dwarf mass in the H87 option (M☉), Table 1 row R046 and Zeebe &
/// Hernandez (2025) Section 3.3.
pub const M_WD_H87_SOLAR: f64 = 0.65;

/// Mean simulated encounter rate within 1 pc (Myr⁻¹), Section 3.3.
pub const GAMMA_1PC_G01_PER_MYR: f64 = 18.5;
pub const GAMMA_1PC_H87_PER_MYR: f64 = 20.6;

/// Eq. (E2): slopes α of dn/dm = β m^-α and the masses where they change.
pub const R02_SLOPES: [f64; 3] = [1.3, 2.8, 4.8];
pub const R02_BREAKS_SOLAR: [f64; 2] = [0.7, 1.1];

/// García-Sánchez et al. (2001) Table 8: type, 3-D dispersion v* (km/s),
/// solar apex speed v⊙ (km/s), number density n* (10⁻³ pc⁻³), and the
/// encounter frequency f within 1 pc (Myr⁻¹) the table prints. The last
/// column is the mass (M☉) of Rickman et al. (2008) Table I.
pub const G01_TABLE8: [(&str, f64, f64, f64, f64, f64); 13] = [
    ("B0", 14.7, 18.6, 0.06, 0.005, 9.0),
    ("A0", 19.7, 17.1, 0.27, 0.03, 3.2),
    ("A5", 23.7, 13.7, 0.44, 0.04, 2.1),
    ("F0", 29.1, 17.1, 1.42, 0.15, 1.7),
    ("F5", 36.2, 17.1, 0.64, 0.08, 1.3),
    ("G0", 37.4, 26.4, 1.52, 0.22, 1.1),
    ("G5", 39.2, 23.9, 2.34, 0.35, 0.93),
    ("K0", 34.1, 19.8, 2.68, 0.34, 0.78),
    ("K5", 43.4, 25.0, 5.26, 0.85, 0.69),
    ("M0", 42.7, 17.3, 8.72, 1.29, 0.47),
    ("M5", 41.8, 23.3, 41.55, 6.39, 0.21),
    ("WD", 63.4, 38.3, 3.00, 0.72, 0.9),
    ("giants", 41.0, 21.0, 0.43, 0.06, 4.0),
];
/// Index of the white-dwarf row and number of main-sequence rows above it.
const G01_WD: usize = 11;

/// Heisler et al. (1987) main-sequence bins as plotted in Fig. E.9:
/// (mass [M☉], number density [pc⁻³ per bin]).
pub const H87_FIG_E9: [(f64, f64); 19] = [
    (0.1140, 1.210e-2),
    (0.1410, 1.180e-2),
    (0.1740, 1.120e-2),
    (0.2160, 1.030e-2),
    (0.2670, 9.390e-3),
    (0.3310, 8.450e-3),
    (0.4100, 7.490e-3),
    (0.5080, 6.500e-3),
    (0.6290, 5.480e-3),
    (0.7780, 4.410e-3),
    (0.9640, 3.310e-3),
    (1.1930, 2.260e-3),
    (1.4780, 1.360e-3),
    (1.8300, 6.940e-4),
    (2.2660, 2.950e-4),
    (2.8050, 1.040e-4),
    (5.2360, 3.070e-5),
    (9.7720, 7.860e-6),
    (18.2400, 1.800e-6),
];

/// Reid et al. (2002) on the H87 bins plus two below 0.11 M☉, as plotted in
/// Fig. E.9: (mass [M☉], number density [pc⁻³ per bin]).
pub const R02_FIG_E9: [(f64, f64); 21] = [
    (0.0743, 1.2213e-2),
    (0.0920, 1.1453e-2),
    (0.1140, 1.0740e-2),
    (0.1410, 1.0077e-2),
    (0.1740, 9.4607e-3),
    (0.2160, 8.8665e-3),
    (0.2670, 8.3203e-3),
    (0.3310, 7.8008e-3),
    (0.4100, 7.3157e-3),
    (0.5080, 6.8601e-3),
    (0.6290, 6.4342e-3),
    (0.7780, 5.1444e-3),
    (0.9640, 3.4975e-3),
    (1.1930, 2.0260e-3),
    (1.4780, 8.9767e-4),
    (1.8300, 3.9863e-4),
    (2.2660, 1.7697e-4),
    (2.8050, 7.8656e-5),
    (5.2360, 2.1388e-5),
    (9.7720, 5.8199e-6),
    (18.2400, 1.5829e-6),
];

/// Mass histogram of 1,800 G01 flybys, Fig. 2 (middle row) of Zeebe &
/// Hernandez (2025): bins of [`ZH25_FIG2_G01_BIN`] M☉ starting at 0.20 M☉,
/// as (bin index, count). Bins not listed are empty.
pub const ZH25_FIG2_G01_MASS: [(usize, usize); 23] = [
    (0, 378),
    (1, 450),
    (2, 324),
    (3, 102),
    (4, 116),
    (5, 95),
    (6, 228),
    (7, 21),
    (8, 13),
    (9, 8),
    (10, 12),
    (11, 15),
    (12, 12),
    (13, 11),
    (14, 3),
    (16, 3),
    (17, 2),
    (18, 1),
    (22, 2),
    (24, 1),
    (30, 1),
    (54, 1),
    (71, 1),
];
pub const ZH25_FIG2_G01_BIN: (f64, f64) = (0.2000, 0.104_00);

/// The same for 1,800 H87 flybys (top row): bins of [`ZH25_FIG2_H87_BIN`]
/// M☉ starting at 0.08 M☉.
pub const ZH25_FIG2_H87_MASS: [(usize, usize); 41] = [
    (0, 75),
    (1, 330),
    (2, 234),
    (3, 182),
    (4, 136),
    (5, 124),
    (6, 85),
    (7, 60),
    (8, 61),
    (9, 46),
    (10, 47),
    (11, 40),
    (12, 126),
    (13, 32),
    (14, 37),
    (15, 26),
    (16, 22),
    (17, 18),
    (18, 13),
    (19, 15),
    (20, 13),
    (21, 10),
    (22, 12),
    (23, 6),
    (24, 8),
    (25, 5),
    (26, 2),
    (27, 5),
    (28, 5),
    (29, 5),
    (30, 3),
    (31, 1),
    (33, 3),
    (34, 3),
    (36, 2),
    (37, 1),
    (41, 2),
    (44, 1),
    (54, 1),
    (55, 2),
    (71, 1),
];
pub const ZH25_FIG2_H87_BIN: (f64, f64) = (0.0800, 0.045_801);

/// How a star's mass follows from its type.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MassRule {
    /// Main-sequence masses uniform between the type's mass and the next
    /// more massive type's (see the module doc).
    SpreadToNext,
    /// Every star has its type's mass.
    TypeMass,
}

/// One stellar type.
#[derive(Debug, Clone, Copy)]
pub struct StellarType {
    pub name: &'static str,
    /// Mass (M☉).
    pub mass_solar: f64,
    /// Mass of the next more massive main-sequence type (M☉), the upper end
    /// of the range under [`MassRule::SpreadToNext`]; equal to `mass_solar`
    /// for white dwarfs, giants and the most massive type.
    pub mass_next_solar: f64,
    /// Number density (pc⁻³).
    pub n_per_pc3: f64,
    /// One-dimensional velocity dispersion σ (km/s).
    pub sigma_kms: f64,
    /// Sun's peculiar speed relative to this type (km/s).
    pub v_sun_kms: f64,
}

/// A star drawn by [`StellarPopulation::sample`].
#[derive(Debug, Clone, Copy)]
pub struct DrawnStar {
    pub mass_solar: f64,
    /// Encounter speed far from the Sun (km/s).
    pub speed_kms: f64,
}

/// A set of stellar types with the rate at which stars are injected.
#[derive(Debug, Clone)]
pub struct StellarPopulation {
    pub label: &'static str,
    pub types: Vec<StellarType>,
    /// Mean rate of stars entering the 1 pc sphere (Myr⁻¹).
    pub gamma_1pc_per_myr: f64,
    pub mass_rule: MassRule,
    /// Cumulative n σ / Σ n σ (Zeebe & Hernandez Eq. 4).
    cumulative: Vec<f64>,
}

/// The G01 main-sequence row whose mass is nearest `mass_solar` in the log.
fn nearest_g01_main_sequence(mass_solar: f64) -> usize {
    (0..G01_WD)
        .min_by(|&i, &j| {
            let d = |k: usize| (G01_TABLE8[k].5 / mass_solar).ln().abs();
            d(i).total_cmp(&d(j))
        })
        .unwrap_or(G01_WD - 1)
}

/// pc Myr⁻¹ per km s⁻¹.
fn pc_per_myr_per_kms() -> f64 {
    KMS_TO_AUDAY * 365.25e6 / PC_AU
}

impl StellarPopulation {
    fn new(label: &'static str, types: Vec<StellarType>, gamma_1pc_per_myr: f64) -> Self {
        let s: f64 = types.iter().map(|t| t.n_per_pc3 * t.sigma_kms).sum();
        let mut acc = 0.0;
        let cumulative = types
            .iter()
            .map(|t| {
                acc += t.n_per_pc3 * t.sigma_kms / s;
                acc
            })
            .collect();
        Self {
            label,
            types,
            gamma_1pc_per_myr,
            mass_rule: MassRule::SpreadToNext,
            cumulative,
        }
    }

    /// The same population with every star at its type's mass.
    pub fn with_type_masses(mut self) -> Self {
        self.mass_rule = MassRule::TypeMass;
        self
    }

    /// García-Sánchez et al. (2001) Table 8 with Rickman et al. (2008) masses.
    /// The main-sequence rows run from the most massive (B0) down to M5.
    pub fn g01() -> Self {
        let types = G01_TABLE8
            .iter()
            .enumerate()
            .map(|(k, &(name, v_star, v_sun, n3, _, mass))| StellarType {
                name,
                mass_solar: mass,
                mass_next_solar: if k > 0 && k < G01_WD {
                    G01_TABLE8[k - 1].5
                } else {
                    mass
                },
                n_per_pc3: n3 * 1e-3,
                sigma_kms: v_star / 3f64.sqrt(),
                v_sun_kms: v_sun,
            })
            .collect();
        Self::new("G01", types, GAMMA_1PC_G01_PER_MYR)
    }

    /// Main-sequence bins from Fig. E.9 plus white dwarfs, with σ and v⊙
    /// from the G01 type of nearest mass.
    fn from_fig_e9(label: &'static str, bins: &[(f64, f64)]) -> Self {
        let mut types: Vec<StellarType> = bins
            .iter()
            .enumerate()
            .map(|(k, &(mass, n))| {
                let (_, v_star, v_sun, ..) = G01_TABLE8[nearest_g01_main_sequence(mass)];
                StellarType {
                    name: "MS",
                    mass_solar: mass,
                    mass_next_solar: bins.get(k + 1).map_or(mass, |next| next.0),
                    n_per_pc3: n,
                    sigma_kms: v_star / 3f64.sqrt(),
                    v_sun_kms: v_sun,
                }
            })
            .collect();
        let (_, v_star, v_sun, ..) = G01_TABLE8[G01_WD];
        types.push(StellarType {
            name: "WD",
            mass_solar: M_WD_H87_SOLAR,
            mass_next_solar: M_WD_H87_SOLAR,
            n_per_pc3: RHO_WD_MSUN_PC3 / M_WD_H87_SOLAR,
            sigma_kms: v_star / 3f64.sqrt(),
            v_sun_kms: v_sun,
        });
        Self::new(label, types, GAMMA_1PC_H87_PER_MYR)
    }

    /// Heisler et al. (1987) mass function (Fig. E.9) with white dwarfs.
    pub fn h87() -> Self {
        Self::from_fig_e9("H87", &H87_FIG_E9)
    }

    /// Reid et al. (2002) mass function (Eq. E2, Fig. E.9) with white dwarfs.
    pub fn r02() -> Self {
        Self::from_fig_e9("R02", &R02_FIG_E9)
    }

    /// Total number density (pc⁻³).
    pub fn number_density(&self) -> f64 {
        self.types.iter().map(|t| t.n_per_pc3).sum()
    }

    /// Mass density of the types named `name` (M☉ pc⁻³).
    pub fn mass_density_of(&self, name: &str) -> f64 {
        self.types
            .iter()
            .filter(|t| t.name == name)
            .map(|t| t.n_per_pc3 * t.mass_solar)
            .sum()
    }

    /// Standard-model encounter rate within 1 pc (Myr⁻¹):
    /// f = √(8π) r² Σ n σ, Eq. (5) of Zeebe & Hernandez (2025) and Eq. (D1)
    /// of the paper with C = 1.
    pub fn standard_rate_1pc_per_myr(&self) -> f64 {
        let s: f64 = self.types.iter().map(|t| t.n_per_pc3 * t.sigma_kms).sum();
        (8.0 * PI).sqrt() * s * pc_per_myr_per_kms()
    }

    /// Injected rate of encounters with impact parameter below `b_au`
    /// (Myr⁻¹): b² is uniform, so the rate scales as (b / 1 pc)².
    pub fn rate_within_per_myr(&self, b_au: f64) -> f64 {
        self.gamma_1pc_per_myr * (b_au / PC_AU).powi(2)
    }

    /// Draw a star: type by flux weight, speed from the type's dispersion,
    /// rescaled for the Sun's peculiar velocity.
    pub fn sample<R: Rng>(&self, rng: &mut R) -> DrawnStar {
        let q: f64 = rng.gen();
        let k = self
            .cumulative
            .iter()
            .position(|&c| q < c)
            .unwrap_or(self.types.len() - 1);
        let t = &self.types[k];
        // v² = v₃² + v₁² + v₂² = 2σ² (E₁ + E₂), E exponential.
        let u1: f64 = rng.gen::<f64>().max(1e-300);
        let u2: f64 = rng.gen::<f64>().max(1e-300);
        let v = t.sigma_kms * (-2.0 * (u1 * u2).ln()).sqrt();
        let zeta: f64 = rng.gen_range(-1.0..1.0);
        let u = t.v_sun_kms;
        let w: f64 = rng.gen();
        let mass_solar = match self.mass_rule {
            MassRule::SpreadToNext => t.mass_solar + w * (t.mass_next_solar - t.mass_solar),
            MassRule::TypeMass => t.mass_solar,
        };
        DrawnStar {
            mass_solar,
            speed_kms: (v * v + u * u - 2.0 * v * u * zeta).sqrt(),
        }
    }
}

/// Eq. (E2) evaluated per logarithmic bin: β(m) m^(1−α), continuous at the
/// breaks, unnormalised. Fig. E.9's R02 curve is this function on the H87
/// bin masses.
pub fn r02_per_log_mass(mass_solar: f64) -> f64 {
    let [m1, m2] = R02_BREAKS_SOLAR;
    let [a0, a1, a2] = R02_SLOPES;
    let beta1 = m1.powf(a1 - a0);
    let beta2 = beta1 * m2.powf(a2 - a1);
    if mass_solar < m1 {
        mass_solar.powf(1.0 - a0)
    } else if mass_solar < m2 {
        beta1 * mass_solar.powf(1.0 - a1)
    } else {
        beta2 * mass_solar.powf(1.0 - a2)
    }
}
