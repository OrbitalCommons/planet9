//! Adopted parameters and published results, all from the text of Chan (2023).

use crate::tides::Satellite;

/// Planet Nine's mass and heliocentric orbit.
#[derive(Debug, Clone, Copy)]
pub struct Perturber {
    pub mass_earth: f64,
    pub a_au: f64,
    pub e: f64,
}

/// Benchmark Planet Nine (end of Sec. 1).
pub const PLANET_NINE: Perturber = Perturber {
    mass_earth: 5.0,
    a_au: 450.0,
    e: 0.2,
};

/// Fiducial satellite (Sec. 3). The density is the one quoted for the Roche
/// limit; the paper gives no other.
pub const SATELLITE: Satellite = Satellite {
    radius_m: 1.0e5,
    density_kg_m3: 1000.0,
    a_m: 1.0e8,
    e: 0.5,
    response: 0.02,
};

/// Inclination difference (deg) used in eq. (4).
pub const DELTA_I_DEG: f64 = 25.0;
/// Scattered-disk slab: inner and outer radius and half thickness (AU).
pub const DISK_AU: (f64, f64, f64) = (100.0, 1000.0, 72.5);
/// Known objects with D >= 500 km and a = 100-1000 AU.
pub const LARGE_COUNT: f64 = 4.0;
pub const LARGE_DIAMETER_KM: f64 = 500.0;
pub const MIN_DIAMETER_KM: f64 = 140.0;
/// Size-distribution slope for D >= 140 km, and its quoted uncertainty.
pub const SIZE_SLOPE: f64 = 8.2;
pub const SIZE_SLOPE_ERR: f64 = 1.5;
/// Specific heat (J/kg/K) used for the warming time.
pub const SPECIFIC_HEAT: f64 = 1000.0;
/// ALMA's limit (Jy), quoted for 100-300 GHz.
pub const ALMA_LIMIT_JY: f64 = 1.0e-6;

pub const SLINGSHOT_AU: f64 = 8.2;
pub const INFLUENCE_AU: f64 = 5.3;
pub const CAPTURE_VOLUME_AU3: f64 = 2.5e5;
pub const DISK_VOLUME_AU3: f64 = 4.5e8;
pub const DENSITY_PER_AU3: f64 = 8.5e-5;
pub const CAPTURED: f64 = 20.0;
pub const ROCHE_LIMIT_M: f64 = 2.0e7;
pub const SUNLIT_K: f64 = 13.0;
pub const HEATING_W: f64 = 1.4e12;
pub const TEMPERATURE_K: f64 = 119.0;
pub const WARMING_YR: f64 = 1.0e4;
pub const FLUX_300GHZ_JY: f64 = 2.0e-6;
pub const FLUX_20GHZ_JY: f64 = 1.0e-8;
pub const DECAY_YR: f64 = 0.6e6;
/// Satellite radius (m) and temperature (K) in the legend of Fig. 3.
pub const FIGURE_3_TEMPERATURES: [(f64, f64); 3] = [(5.0e4, 70.0), (1.0e5, 119.0), (2.0e5, 199.0)];
/// Satellite radius (m) and flux (Jy) at 100 GHz read off the curves of Fig. 3,
/// good to about 5%.
pub const FIGURE_3_FLUXES_100GHZ: [(f64, f64); 3] =
    [(5.0e4, 5.7e-9), (1.0e5, 2.46e-7), (2.0e5, 4.1e-7)];
