//! Sect. 4, Eqs. (1)–(7): number of kilometre-sized interstellar objects
//! released by one stellar flyby, from a power-law size distribution of the
//! primordial disk and a simulated ejection fraction `f_ej`.
//!
//! `n(D) dD = k D^-q dD` between `D_min` and `D_max` with bulk density `ρ`.
//! The disk mass `M_d = (πρ/6) ∫ D³ n(D) dD` fixes `k` (Eq. 3, written there
//! for `q = 3.5`; here for general `q ≠ 4`), and the cumulative number above
//! `D_0` is `N(>D_0) ≃ k D_0^(1-q) / (q-1)` (Eq. 4, the `D_max^(1-q) ≪
//! D_0^(1-q)` approximation the paper uses).

use std::f64::consts::PI;

use p9_core::units::EARTH_MASS_KG;

/// Size-distribution parameters of Sect. 4 (SI: metres, kg m^-3).
#[derive(Debug, Clone, Copy)]
pub struct SizeDistribution {
    /// Differential power-law index `q` (Dohnanyi collisional cascade 3.5).
    pub q: f64,
    /// Bulk density `ρ` [kg m^-3].
    pub rho: f64,
    /// Smallest diameter `D_min` [m].
    pub d_min: f64,
    /// Largest diameter `D_max` [m].
    pub d_max: f64,
}

impl SizeDistribution {
    /// The values adopted before Eq. (6): `q = 3.5`, `ρ = 10³ kg m^-3`,
    /// `D_min = 0.1 km`, `D_max = 100 km`.
    pub fn torres_2025() -> Self {
        Self {
            q: 3.5,
            rho: 1.0e3,
            d_min: 100.0,
            d_max: 1.0e5,
        }
    }

    /// Normalisation `k` of Eq. (1) for a disk of mass `md_kg` (Eqs. 2–3).
    /// For `q = 3.5`, `∫ D^(3-q) dD = 2(√D_max − √D_min)` and this reduces to
    /// Eq. (3), `k = 3 M_d / (πρ (√D_max − √D_min))`.
    pub fn normalisation(&self, md_kg: f64) -> f64 {
        let p = 4.0 - self.q;
        let moment = (self.d_max.powf(p) - self.d_min.powf(p)) / p;
        6.0 * md_kg / (PI * self.rho * moment)
    }

    /// Eq. (4): `N(>D_0) ≃ k D_0^(1-q) / (q-1)` for a disk of mass `md_kg`.
    pub fn cumulative_number(&self, md_kg: f64, d0_m: f64) -> f64 {
        self.normalisation(md_kg) * d0_m.powf(1.0 - self.q) / (self.q - 1.0)
    }

    /// Eq. (6): `N(>D_0)` per Earth mass of disk.
    pub fn number_per_earth_mass(&self, d0_m: f64) -> f64 {
        self.cumulative_number(EARTH_MASS_KG, d0_m)
    }

    /// Eqs. (5) and (7): `N_ISO(>D_0) = f_ej N(>D_0)` for a disk of
    /// `md_earth` Earth masses.
    pub fn iso_yield(&self, md_earth: f64, d0_m: f64, f_ej: f64) -> f64 {
        f_ej * self.cumulative_number(md_earth * EARTH_MASS_KG, d0_m)
    }
}
